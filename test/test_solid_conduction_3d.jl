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
end
