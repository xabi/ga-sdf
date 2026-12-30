using Test, GaSdf, LinearAlgebra

@testset "3D conduction on voxels" begin
    @testset "Slab between two fluids, walls off the grid planes" begin
        g = SparseGrid((12,12,40), Float32.(0.25 .* (0:11)), Float32.(0.25 .* (0:11)), Float32.(0.25 .* (0:39)))
        z0, z1 = 2.1, 6.95
        for I in CartesianIndices(axes(g))
            g[Tuple(I)...] = max(z0 - g.zs[I[3]], g.zs[I[3]] - z1)
        end
        laws = [WallLaw(2e4, 2000), WallLaw(5e4, 300)]
        r = solve_solid_conduction(g, laws, (p, I) -> p[3] < 4 ? 1 : 2; k_W_mK=320)
        q = 1700 / (1/2e4 + 1e-3*(z1 - z0)/320 + 1/5e4)
        @test r.converged && r.energy_error < 1e-4
        area = sum(w.area_mm2 for w in r.walls if w.law == 1)
        @test area ≈ 9 rtol=1e-6
        @test r.heat_in_W ≈ 1e-6 * area * q rtol=1e-3
        @test all(w -> isapprox(w.T_K, w.law == 1 ? 2000 - q/2e4 : 300 + q/5e4; atol=1), r.walls)
        @test sparse_sample(r.T, Vec3(1.3, 1.3, 4.5)) ≈ 2000 - q*(1/2e4 + 1e-3*(4.5 - z0)/320) atol=1
        @test isnan(r.T[1,1,1])
        hot = conduction_hotspots(r, g; limit_K=1000)
        @test hot.T_max_K ≈ 2000 - q/2e4 atol=1
        @test hot.over_mm2 ≈ (hot.T_max_K > 1000 ? area : 0)
    end

    @testset "Tube: curved walls and temperature-dependent film" begin
        ri, ro, L = 3.0, 6.0, 3.0
        axis = Float32.(-7:0.2:7)
        g = SparseGrid((length(axis), length(axis), 16), axis, axis, Float32.(0.2 .* (0:15)))
        for I in CartesianIndices(axes(g))
            r = hypot(g.xs[I[1]], g.ys[I[2]])
            g[Tuple(I)...] = max(ri - r, r - ro)
        end
        film(T) = 1e4 * (1 + (T - 300)/1000)
        r = solve_solid_conduction(g, [WallLaw(film, 300), WallLaw(3e4, 1500)],
                                   (p, I) -> hypot(p[1], p[2]) < 4 ? 1 : 2; k_W_mK=50)
        # Bisection on the inner wall temperature of the 1D radial solution.
        lo, hi = 300.0, 1500.0
        flux(T) = film(T) * (T - 300) * 2π*ri                      # W/m per mm of radius
        outer(T) = T + flux(T) * (log(ro/ri)/(2π*50) * 1e-3 + 1/(3e4 * 2π*ro))
        for _ in 1:60
            mid = (lo + hi)/2
            outer(mid) < 1500 ? (lo = mid) : (hi = mid)
        end
        inner = [w for w in r.walls if w.law == 1]
        Tw = sum(w.T_K * w.area_mm2 for w in inner) / sum(w.area_mm2 for w in inner)
        @test r.converged && r.energy_error < 1e-4
        @test sum(w.area_mm2 for w in inner) ≈ 2π*ri*16*0.2 rtol=0.02
        @test Tw ≈ lo atol=10
        @test maximum(w.T_K for w in inner) - minimum(w.T_K for w in inner) < 60
    end

    @testset "Region cut, adiabatic walls and bad input" begin
        g = voxelize_on(p -> sdf_box(p, Vec3(3,3,3)), make_grid(Vec3(-4,-4,-4), Vec3(4,4,4), 0.5f0))
        only_top(p, I) = p[3] > 2.75 ? 1 : 0
        r = solve_solid_conduction(g, [WallLaw(1e4, 700)], only_top; k_W_mK=20, region=p -> p[1] > 0)
        @test r.converged && all(w -> abs(w.T_K - 700) < 0.6, r.walls)
        @test isnan(sparse_sample(r.T, Vec3(-2,0,0)))
        @test_throws ArgumentError solve_solid_conduction(g, [WallLaw(1e4, 700)], (p, I) -> 0; k_W_mK=20)
        @test_throws ArgumentError WallLaw(-1, 300)
    end

    # 4×4 columns along x, 1 mm voxels, SDF given per x plane.
    column(sdf) = (g = SparseGrid((length(sdf),4,4), Float32.(1:length(sdf)), 1:4, 1:4);
                   for I in CartesianIndices(axes(g)); g[Tuple(I)...] = sdf[I[1]]; end; g)

    @testset "Every solid part converges, or is reported" begin
        g = column([0.5,-0.5,-0.5,0.5,0.5,-0.5,-0.5,0.5])
        laws = [WallLaw(1e6, 400), WallLaw(0.1, 1200)]
        r = solve_solid_conduction(g, laws, (p, I) -> p[1] < 4.5 ? 1 : 2; k_W_mK=320)
        @test r.converged && r.balance_K < 0.5 && r.n_unanchored == 0
        @test r.T[2,2,2] ≈ 400 atol=0.5
        @test r.T[6,2,2] ≈ 1200 atol=0.5
        r = solve_solid_conduction(g, laws, (p, I) -> p[1] < 4.5 ? 1 : 0; k_W_mK=320)
        @test r.converged && r.n_unanchored == 32 && isnan(r.T[6,2,2])
        r = solve_solid_conduction(g, laws, (p, I) -> p[1] < 4.5 ? 1 : 2; k_W_mK=320, max_inner=1, max_outer=2)
        @test !r.converged
    end

    @testset "One-voxel slit keeps both walls" begin
        g = column([0.5,-0.5,0.5,-0.5,0.5])
        r = solve_solid_conduction(g, [WallLaw(1e3, 300), WallLaw(1e3, 900)],
                                   (p, I) -> I[1] == 3 ? 2 : 1; k_W_mK=1)
        @test sum(w.area_mm2 for w in r.walls) ≈ 64
        @test sum(w.area_mm2 for w in r.walls if w.law == 2) ≈ 32
        q = 600 / (2/1e3 + 1e-3/1)
        @test r.heat_in_W ≈ 32e-6 * q rtol=1e-3
    end

    @testset "Exported vertices carry the wall temperature" begin
        g = SparseGrid((4,4,4), -1.5:1:1.5, 1:4, 1:4)
        for I in CartesianIndices(axes(g)); g[Tuple(I)...] = abs(g.xs[I[1]]) - 1; end
        r = solve_solid_conduction(g, [WallLaw(1e3, 300), WallLaw(1e3, 900)],
                                   (p, I) -> p[1] < 0 ? 1 : 2; k_W_mK=1)
        verts, _ = extract_mesh(g)
        w = WallTemperature(r)
        @test !isempty(verts)
        @test all(v -> isapprox(sparse_sample(w, Vec3(v)), v[1] < 0 ? 450 : 750; atol=0.5), verts)
        mktempdir() do dir
            path = joinpath(dir, "wall.vtu")
            @test export_vtk(g, path; fields=(T_K=w,)).n_verts == length(verts)
            @test_throws DimensionMismatch export_vtk(column([0.5,-0.5,0.5]), path; fields=(T_K=w,))
        end
        # A part without any wall law must not borrow its neighbour's temperature.
        lone = solve_solid_conduction(column([0.5,-0.5,0.5,-0.5,0.5]), [WallLaw(1e3, 300)],
                                      (p, I) -> Int(I[1] == 1); k_W_mK=1)
        @test isnan(sparse_sample(WallTemperature(lone), Vec3(3.5,2,2)))
        @test sparse_sample(WallTemperature(lone), Vec3(1.5,2,2)) ≈ 300 atol=0.5
        @test_throws ArgumentError solve_solid_conduction(g, [WallLaw(1e3, 300)], (p, I) -> 1; k_W_mK=1, max_outer=0)
        # Unrelaxed wall temperature: hotspots agree with the metal.
        r = solve_solid_conduction(g, [WallLaw(1e3, 900.1)], (p, I) -> 1; k_W_mK=1, T0_K=899.7)
        @test r.converged && r.energy_error < 1e-6
        @test conduction_hotspots(r, g; limit_K=900).over_mm2 ≈ 32
    end

    @testset "Exact analytical solutions: tilted slabs, R=4 mm cylinder and sphere" begin
        k = 320.0
        h_hot, T_hot = 1e4, 3500.0
        h_cold, T_cold = 5e4, 250.0
        laws = [WallLaw(h_hot, T_hot), WallLaw(h_cold, T_cold)]

        # 1. Tilted 2D and 3D slabs: exact linear T(n·x) at any angle.
        # Use k = 20 W/(m·K) so the lateral decay length sqrt(k*L/(h_hot+h_cold)) ≈ 0.8 mm
        # keeps the adiabatic side cuts > 5 decay lengths away from the centre.
        k_slab = 20.0
        L_mm = 2.0
        q_slab = (T_hot - T_cold) / (1/h_hot + 1e-3L_mm/k_slab + 1/h_cold)
        Th_slab = T_hot - q_slab / h_hot
        Tc_slab = T_cold + q_slab / h_cold
        dx = 0.25
        for n_raw in ((2.0, 1.0, 0.0), (1.0, 1.0, 1.0))
            n = Vec3(n_raw...) ./ hypot(n_raw...)
            t1 = abs(n[3]) < 0.9 ? normalize(cross(n, Vec3(0.0, 0.0, 1.0))) : Vec3(1.0, 0.0, 0.0)
            t2 = cross(n, t1)
            box = 6.5
            ax = Float32.(-box:dx:box)
            g = SparseGrid((length(ax), length(ax), length(ax)), ax, ax, ax; bg_value=Float32(3dx))
            for kz in eachindex(ax), j in eachindex(ax), i in eachindex(ax)
                p = Vec3(Float64(ax[i]), Float64(ax[j]), Float64(ax[kz]))
                s = dot(p, n)
                d = max(-s, s - L_mm)
                (abs(d) < 3dx || d < 0) && (g[i, j, kz] = Float32(d))
            end
            reg(p) = abs(dot(Vec3(Float64.(Tuple(p))...), t1)) <= 4.5 &&
                     abs(dot(Vec3(Float64.(Tuple(p))...), t2)) <= 4.5
            law_at(p, I) = dot(Vec3(Float64.(Tuple(p))...), n) > 0.5L_mm ? 1 : 2
            r = solve_solid_conduction(g, laws, law_at; k_W_mK=k_slab, region=reg, T_tol_K=0.05)
            @test r.converged && r.energy_error < 1e-4
            hot_w = [w for w in r.walls if w.law == 1 &&
                     abs(dot(Vec3(Float64.(Tuple(GaSdf._voxel_point(g, w.solid)))...), t1)) < 0.6 &&
                     abs(dot(Vec3(Float64.(Tuple(GaSdf._voxel_point(g, w.solid)))...), t2)) < 0.6]
            cold_w = [w for w in r.walls if w.law == 2 &&
                      abs(dot(Vec3(Float64.(Tuple(GaSdf._voxel_point(g, w.solid)))...), t1)) < 0.6 &&
                      abs(dot(Vec3(Float64.(Tuple(GaSdf._voxel_point(g, w.solid)))...), t2)) < 0.6]
            @test !isempty(hot_w) && !isempty(cold_w)
            @test maximum(w -> abs(w.T_K - Th_slab), hot_w) < 2.0
            @test maximum(w -> abs(w.T_K - Tc_slab), cold_w) < 2.0
        end

        # 2. Hollow cylinder (ri=3, ro=4 mm — throat fillet curvature): exact ln(ro/ri) solution.
        ri, ro = 3.0, 4.0
        Qp_cyl = 2π * (T_hot - T_cold) / (1/(h_hot*1e-3ro) + log(ro/ri)/k + 1/(h_cold*1e-3ri))
        To_cyl = T_hot - Qp_cyl / (2π * h_hot * 1e-3ro)
        Ti_cyl = T_cold + Qp_cyl / (2π * h_cold * 1e-3ri)
        for dx_c in (0.25, 0.18)
            Rbox = ro + 3dx_c
            ax = range(Float32(-Rbox); step=Float32(dx_c), length=ceil(Int, 2Rbox/dx_c) + 1)
            zs = range(0f0; step=Float32(dx_c), length=3)
            g = SparseGrid((length(ax), length(ax), 3), ax, ax, zs; bg_value=Float32(3dx_c))
            for j in eachindex(ax), i in eachindex(ax)
                rad = hypot(Float64(ax[i]), Float64(ax[j]))
                d = Float32(max(rad - ro, ri - rad))
                for kz in 1:3; g[i, j, kz] = d; end
            end
            r = solve_solid_conduction(g, laws, (p, I) -> hypot(p[1], p[2]) > 0.5(ri + ro) ? 1 : 2;
                                       k_W_mK=k, region=p -> abs(Float64(p[3]) - dx_c) < 0.4dx_c, T_tol_K=0.05)
            @test r.converged && r.energy_error < 1e-4
            out_w = [w for w in r.walls if w.law == 1]
            in_w = [w for w in r.walls if w.law == 2]
            Ao = sum(w.area_mm2 for w in out_w); Ai = sum(w.area_mm2 for w in in_w)
            To_m = sum(w.T_K * w.area_mm2 for w in out_w) / Ao
            Ti_m = sum(w.T_K * w.area_mm2 for w in in_w) / Ai
            @test Ao ≈ 2π * ro * dx_c rtol=0.015
            @test Ai ≈ 2π * ri * dx_c rtol=0.02
            @test r.heat_in_W / (1e-3dx_c) ≈ Qp_cyl rtol=0.015
            @test To_m ≈ To_cyl atol=4.0
            @test Ti_m ≈ Ti_cyl atol=4.0
        end

        # 3. Hollow sphere (ri=3, ro=4 mm — doubly curved): exact 1/r solution.
        Q_sph = 4π * (T_hot - T_cold) / (1/(h_hot*(1e-3ro)^2) + (1/(1e-3ri) - 1/(1e-3ro))/k + 1/(h_cold*(1e-3ri)^2))
        To_sph = T_hot - Q_sph / (4π * h_hot * (1e-3ro)^2)
        dx_s = 0.25
        Rbox = ro + 3dx_s
        ax = range(Float32(-Rbox); step=Float32(dx_s), length=ceil(Int, 2Rbox/dx_s) + 1)
        g = SparseGrid((length(ax), length(ax), length(ax)), ax, ax, ax; bg_value=Float32(3dx_s))
        for kz in eachindex(ax), j in eachindex(ax), i in eachindex(ax)
            rad = hypot(Float64(ax[i]), Float64(ax[j]), Float64(ax[kz]))
            d = Float32(max(rad - ro, ri - rad))
            (d < 3dx_s) && (g[i, j, kz] = d)
        end
        r = solve_solid_conduction(g, laws, (p, I) -> hypot(p[1], p[2], p[3]) > 0.5(ri + ro) ? 1 : 2;
                                   k_W_mK=k, T_tol_K=0.05)
        @test r.converged && r.energy_error < 1e-4
        out_w = [w for w in r.walls if w.law == 1]
        Ao = sum(w.area_mm2 for w in out_w)
        To_m = sum(w.T_K * w.area_mm2 for w in out_w) / Ao
        @test Ao ≈ 4π * ro^2 rtol=0.01
        @test r.heat_in_W ≈ Q_sph rtol=0.01
        @test To_m ≈ To_sph atol=4.0
    end
end
