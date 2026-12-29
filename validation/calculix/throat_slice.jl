# Elastic slice of the spike throat wall: one half pitch (half channel, half
# rib) normal to a CH4 channel, meshed with exact C3D10 arcs.
# x: along the wall, y: from hot gas to core, z: along the channel.
module ThroatSlice
using GaSdf, Printf, LinearAlgebra, StaticArrays

const GAUSS = ntuple(i -> ntuple(j -> i == j ? 0.5854101966249685 : 0.1381966011250105, 4), 4)
const T0 = 293.15 # stress-free temperature, K

"""Geometry and thermal state of the rough CH4 station nearest z_mm."""
function station(a, z_mm)
    p = a.spec
    s = argmin(s -> abs(s.z_mm - z_mm), a.cooling.fuel_up.profile)
    z = s.z_mm
    rw = GaSdf._aerospike_spike_r(a, z)
    W = π * rw / p.n_channels * cosd(GaSdf._aerospike_spike_helix_deg(a, p, z))
    r = GaSdf._aerospike_spike_ch_r(a, p, z)
    t = GaSdf._aerospike_spike_t_hot(a, p, z)
    gas = GaSdf._aerospike_gas_state(a, p, GaSdf._aerospike_spike_mach(a, p),
                                     GaSdf._aerospike_subsonic_area(a, true), z, true)
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    film(T) = GaSdf._bartz_film(p, 2a.throat_gap_mm * 1e-3, c_star, gas, T)
    (; s, W, r, t, H=t + 2r + p.t_cold_mm, yc=t + r, λ=p.λ_wall_W_mK, film,
       hc0=s.h_c / s.jh_factor, p_net_MPa=s.p_Pa * 1e-6)
end

"""Structured polar mesh around the half channel, n cells per side."""
function slice_mesh(c; n=16, nr=14, depth=0.12)
    # Counter-clockwise outer contour from the hot face centre to the back.
    outer = [[SVector(c.W * i / n, 0.0) for i in 0:n-1];
             [SVector(c.W, c.H * i / 2n) for i in 0:2n-1];
             [SVector(c.W * (1 - i / n), c.H) for i in 0:n]]
    center = SVector(0.0, c.yc)
    m, layers = length(outer), 2
    id(i, j, k) = i + m * (j - 1) + m * (nr + 1) * (k - 1)
    pts = SVector{3,Float64}[]
    for k in 1:layers, j in 0:nr, o in outer
        d = o - center
        q = center + c.r * d / norm(d)
        f = (exp(0.8j / nr) - 1) / (exp(0.8) - 1)  # finer near the channel
        # Exact outer nodes: supports are selected by position.
        x = j == nr ? o : q + f * (o - q)
        push!(pts, SVector(abs(x[1]) < 1e-12 ? 0.0 : x[1], x[2], depth * (k - 1)))
    end
    tets = NTuple{4,Int}[]
    # Kuhn split: the same diagonals on every cell give a conforming mesh.
    for j in 1:nr, i in 1:m-1
        v(b) = id(i + b[1], j + b[2], 1 + b[3])
        for perm in ((1,2,3), (2,3,1), (3,1,2), (1,3,2), (3,2,1), (2,1,3))
            b = [0, 0, 0]
            t = [v(b)]
            for ax in perm
                b[ax] = 1
                push!(t, v(b))
            end
            GaSdf._tet_det(map(q -> pts[q], Tuple(t))) < 0 && ((t[3], t[4]) = (t[4], t[3]))
            push!(tets, Tuple(t))
        end
    end
    flat = GaSdf._quadratic_mesh(pts, tets; expected_euler=2)
    target = copy(flat.nodes_mm)
    on_arc(p) = abs(hypot(p[1], p[2] - c.yc) - c.r) < 1e-9
    for e in flat.elements, (k, (a, b)) in enumerate(GaSdf._TET_EDGES)
        A, B = flat.nodes_mm[e[a]], flat.nodes_mm[e[b]]
        on_arc(A) && on_arc(B) || continue
        x = (A + B) / 2
        d = SVector(x[1], x[2] - c.yc)
        d *= c.r / norm(d)
        target[e[4+k]] = SVector(abs(d[1]) < 1e-12 ? 0.0 : d[1], c.yc + d[2], x[3])
    end
    mesh = GaSdf._guard_projection(flat, target)
    mesh.limited_nodes == 0 || error("distorted channel arc")
    mesh
end

"""Nodal temperatures from 3D conduction on a padded voxel slice.
hot_scale multiplies the hot-gas film only (used to reach the 2D ridge peak)."""
function heat(c, mesh; dx=0.03, depth=0.12, hot_scale=1.0)
    ax(L) = range(-1.5dx; step=dx, length=ceil(Int, L / dx) + 4)
    xs, ys, zs = ax(c.W), ax(c.H), ax(depth)
    g = SparseGrid((length(xs), length(ys), length(zs)), xs, ys, zs; bg_value=dx)
    for I in CartesianIndices(axes(g))
        x, y, z = g.xs[I[1]], g.ys[I[2]], g.zs[I[3]]
        g[Tuple(I)...] = max(-x, x - c.W, -y, y - c.H, -z, z - depth, c.r - hypot(x, y - c.yc))
    end
    hot = WallLaw(T -> hot_scale * c.film(T)[1], T -> c.film(T)[2])
    cool = WallLaw(T -> c.hc0 * jackson_hall_factor(:ch4, c.s.p_Pa, c.s.T_cool_K, T; variant=:fixed_n).factor,
                   c.s.T_cool_K)
    function law(p, _)
        0 < p[1] < c.W && 0 < p[3] < depth || return 0
        p[2] < 0 && return 1
        hypot(p[1], p[2] - c.yc) < c.r ? 2 : 0
    end
    r = solve_solid_conduction(g, [hot, cool], law; k_W_mK=c.λ, rtol=1e-9, T_tol_K=1e-4)
    nodal_temperatures(mesh, g, r)
end

function deck(io, mesh, T, alloy, c, ex, ez; thermal=true, pressure=true)
    println(io, "*HEADING\nSpike throat slice, mm N MPa K")
    export_calculix(mesh, io)
    println(io, "*MATERIAL,NAME=CU\n*ELASTIC")
    Ts = 200.0:50.0:1100.0
    for t in Ts
        @printf(io, "%.8g, %.4g, %.8g\n", alloy.E_MPa(t), alloy.nu, t)
    end
    @printf(io, "*EXPANSION,ZERO=%.8g\n", T0)
    for t in Ts
        @printf(io, "%.8g, %.8g\n", thermal ? alloy.alpha_mean(t) : 0.0, t)
    end
    println(io, "*SOLID SECTION,ELSET=SOLID,MATERIAL=CU")
    println(io, "*INITIAL CONDITIONS,TYPE=TEMPERATURE\nNALL, $T0\n*STEP\n*STATIC\n*BOUNDARY")
    depth = maximum(p -> p[3], mesh.nodes_mm)
    count(p -> p[1] == c.W, mesh.nodes_mm) == count(p -> p[1] > c.W - 1e-6, mesh.nodes_mm) ||
        error("rib plane nodes missed by the supports")
    for (i, p) in enumerate(mesh.nodes_mm)
        p[1] == 0 && println(io, "$i, 1, 1, 0")
        p[1] == c.W && println(io, "$i, 1, 1, ", ex * c.W)
        p[3] == 0 && println(io, "$i, 3, 3, 0")
        p[3] == depth && println(io, "$i, 3, 3, ", ez * depth)
    end
    # One node stops the remaining rigid translation without any reaction.
    println(io, argmin(i -> norm(mesh.nodes_mm[i] - SVector(c.W, c.H, 0.0)), eachindex(mesh.nodes_mm)), ", 2, 2, 0")
    export_calculix_temperature(mesh, io, T)
    if pressure
        export_calculix_pressure(mesh, io, f -> abs(hypot(f.center_mm[1], f.center_mm[2] - c.yc) - c.r) < 1e-3 ? c.p_net_MPa : 0.0)
    end
    export_calculix_output(io)
    println(io, "*END STEP")
    mesh
end

run_case(mesh, T, alloy, c, ex, ez; kw...) =
    GaSdf._run_calculix(io -> deck(io, mesh, T, alloy, c, ex, ez; kw...), read_calculix).stress_MPa

function weights(mesh)
    [det(GaSdf._tet_gradient(map(i -> mesh.nodes_mm[i], e), L)) / 24 for L in GAUSS, e in mesh.elements]
end

# Forces on the rib plane and on the channel cross-section. The first one
# follows from virtual work and excludes the pressure acting on the arc.
function section_forces(σ, w, c, p)
    depth = sum(w) / (c.W * c.H - π * c.r^2 / 2)
    (sum(σ[1,:,:] .* w) - p * π * c.r^2 / 2 * depth) / c.W, sum(σ[3,:,:] .* w) / depth
end

"""Elastic stresses for a section free to expand while staying plane, and
for a section held at the expansion of metal at the coolant temperature."""
function solve(c, mesh, T, alloy; thermal=true, pressure=true)
    w = weights(mesh)
    p = pressure ? c.p_net_MPa : 0.0
    base = run_case(mesh, T, alloy, c, 0.0, 0.0; thermal, pressure)
    unit = 1e-3
    ux = run_case(mesh, T, alloy, c, unit, 0.0; thermal=false, pressure=false)
    uz = run_case(mesh, T, alloy, c, 0.0, unit; thermal=false, pressure=false)
    f0 = SVector(section_forces(base, w, c, p))
    K = hcat(SVector(section_forces(ux, w, c, 0.0)), SVector(section_forces(uz, w, c, 0.0)))
    k = -(K \ f0)
    cold = thermal ? alloy.alpha_mean(c.s.T_cool_K) * (c.s.T_cool_K - T0) : 0.0
    (; free=base .+ k[1] .* ux .+ k[2] .* uz, strains=k .* unit,
       held=base .+ (cold / unit) .* (ux .+ uz), w)
end

"""Values at integration points: T and position."""
function points(mesh, T)
    Tq = [sum(i -> L[i] * (2L[i] - 1) * T[e[i]], 1:4) +
          sum(k -> 4L[GaSdf._TET_EDGES[k][1]] * L[GaSdf._TET_EDGES[k][2]] * T[e[4+k]], 1:6)
          for L in GAUSS, e in mesh.elements]
    xq = [GaSdf._tet_interpolate(map(i -> mesh.nodes_mm[i], e), L) for L in GAUSS, e in mesh.elements]
    Tq, xq
end

function summary(σ, Tq, xq, w, alloy)
    vm = [von_mises(@view σ[:,i,e]) for i in axes(σ, 2), e in axes(σ, 3)]
    ratio = vm ./ alloy.yield_MPa.(Tq)
    strain = vm ./ alloy.E_MPa.(Tq)
    r, at = findmax(ratio)
    (; ratio=r, vm=vm[at], T=Tq[at], x=xq[at][1], y=xq[at][2], yield=alloy.yield_MPa(Tq[at]),
       yield_min=alloy.yield_min_MPa(Tq[at]), strain_pct=100maximum(strain),
       share=100sum(w[ratio .> 1]) / sum(w))
end

function report(; z_mm=3.875, n=16, nr=14, ridge_K=nothing, alloys=(:cucrzr, :grcop42),
                restraints=(0.1, 0.25, 0.5), a=nothing)
    a = isnothing(a) ? redirect_stdout(() -> size_aerospike_engine(AerospikeSpec()), devnull) : a
    c = station(a, z_mm)
    mesh = slice_mesh(c; n, nr)
    T = heat(c, mesh)
    scale = 1.0
    if !isnothing(ridge_K)
        lo, hi = 1.0, 2.5
        for _ in 1:12
            scale = (lo + hi) / 2
            T = heat(c, mesh; hot_scale=scale)
            maximum(T) < ridge_K ? (lo = scale) : (hi = scale)
        end
    end
    @printf("z %.2f mm, half pitch %.3f, r %.3f, t %.3f mm, %d C3D10, T %.0f..%.0f K, film x%.2f\n",
            c.s.z_mm, c.W, c.r, c.t, length(mesh.elements), minimum(T), maximum(T), scale)
    Tq, xq = points(mesh, T)
    rows = []
    for name in alloys, (load, th, pr) in (("T+p", true, true), ("p", false, true))
        alloy = copper_alloy(name)
        r = solve(c, mesh, T, alloy; thermal=th, pressure=pr)
        for mode in (:free, :held)
            load == "p" && mode == :held && continue
            m = summary(getproperty(r, mode), Tq, xq, r.w, alloy)
            @printf("%-8s %-4s %-5s vm %.0f MPa at (%.2f, %.2f) T %.0f K, yield %.0f (min %.0f), ratio %.2f, >yield %.0f %% vol, vm/E %.2f %%\n",
                    name, load, mode, m.vm, m.x, m.y, m.T, m.yield, m.yield_min, m.ratio, m.share, m.strain_pct)
            push!(rows, (; name, load, mode, m...))
        end
        load == "p" && continue
        for x in restraints # share of the way from free to held, on tensors
            m = summary((1 - x) .* r.free .+ x .* r.held, Tq, xq, r.w, alloy)
            @printf("%-8s %-4s %.0f %% restraint vm %.0f MPa, ratio %.2f, vm/E %.2f %%\n",
                    name, load, 100x, m.vm, m.ratio, m.strain_pct)
            push!(rows, (; name, load, mode=x, m...))
        end
    end
    flush(stdout)
    (; a, c, mesh, T, rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    r = report()
    report(; a=r.a, n=28, nr=24, alloys=(:cucrzr,))
    report(; a=r.a, ridge_K=786.0)
end
end
