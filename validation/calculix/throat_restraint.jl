# How much does the rest of the spike restrain the hot throat wall?
# Quarter of the built spike: 3D conduction on the real voxels, then a coarse
# elastic C3D8I model whose blocks carry the metal fraction and temperature of
# the fine voxels. The wall strain it gives is applied to the C3D10 throat slice.
module ThroatRestraint
using GaSdf, Printf, LinearAlgebra, StaticArrays
include("throat_slice.jl")
const T0 = ThroatSlice.T0

"""3D temperatures of the spike quarter x, y > 0, up to the top flange."""
function conduction(model; k_W_mK=320.0, verbose=false)
    a, g, p = model.sizing, model.solid, model.sizing.spec
    zf, zt, z_tip = a.z_face_mm, a.z_top_mm, a.z_tip_mm
    rs(z) = GaSdf._aerospike_spike_r(a, clamp(z, z_tip, zf))
    rc(z) = GaSdf._aerospike_cowl_in_r(a, clamp(z, 0.0, zf))
    in_quarter(q) = q[1] >= 0 && q[2] >= 0
    function region(q)
        in_quarter(q) && q[3] < zt || return false
        r = hypot(q[1], q[2])
        q[3] > zf - 0.5 ? r < a.R_ch_in_mm + 1 : r < (rs(q[3]) + rc(q[3])) / 2
    end
    at(q) = (argmin(abs.(g.xs .- q[1])), argmin(abs.(g.ys .- q[2])), argmin(abs.(g.zs .- q[3])))
    labels = GaSdf.SparseField{UInt8}(g)
    function gas_open(I)
        q = GaSdf._voxel_point(g, I)
        r = hypot(q[1], q[2])
        in_quarter(q) && q[3] < zt - 0.7 && !(zf <= q[3] <= zf + 2.2 && r < a.R_ch_out_mm + 2)
    end
    ring(r, θ, z) = (r * cosd(θ), r * sind(θ), z)
    r_mid = 0.5 * (a.R_ch_in_mm + a.R_ch_out_mm)
    n_gas = GaSdf._flood_label!(labels, g, [at(ring(r_mid, 45, zf - 12)), at(ring(100, 45, -60))],
                                GaSdf._AERO_GAS, gas_open)
    r_bay = min(0.5 * (a.r_core_supply_mm + a.R_ch_in_mm - 0.3 - p.t_hot_mm - 2p.r_ch_base_mm), 32.0)
    # Bays are centred on 0° and 60°, ribs on 30° and 90°.
    n_bay = GaSdf._flood_label!(labels, g, [at(ring(r_bay, θ, z)) for θ in (6, 60) for z in (zf - 15, max(z_tip + 40, -45.0))],
                                GaSdf._AERO_BAY, I -> g.zs[I[3]] < zt - 0.7 && in_quarter(GaSdf._voxel_point(g, I)))
    n_gas > 0 && n_bay > 0 || error("gas or bay seed not in an open voxel")
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    To, Tj = a.cooling.T_ox_torus_K, a.cooling.T_ox_jacket_K
    lox = GaSdf._aerospike_lox_loop(a, p, c_star; T_torus_K=To, T_jacket_K=Tj, heat_scale=1.0,
                                    allow_gas=true, rough_htc=true)
    w = GaSdf._aerospike_wall_laws(a, labels, voxel_size(g), To, To, lox; smooth=false, plume=0.25, rim_plume=0.0)
    # The return risers carry the heated lower-branch CH4, not the cold supply.
    riser = WallLaw(5e3, a.cooling.fuel_down.T_out_K)
    laws = [w.laws; riser]
    core = only(i for (i, l) in enumerate(w.laws) if l.h[1] == 8e3 && l.T_fluid[1] == p.T_fuel_in_K)
    z_split = GaSdf._aerospike_spike_split_z(a, p)
    function law_at(q, I)
        n = w.law_at(q, I)
        # Risers run inside the ribs, away from the central supply column.
        θ = atand(q[2], q[1])
        r = hypot(q[1], q[2])
        rib = r > a.r_core_supply_mm + 6 && r * sind(abs(mod(θ, 60) - 30)) < 2.6
        # The split torus crosses the ribs further out, with cold supply CH4.
        torus = abs(q[3] - z_split) < 4 && r > 40
        n == core && rib && !torus ? length(laws) : n
    end
    ranges = (searchsortedfirst(g.xs, 0):g.dims[1], searchsortedfirst(g.ys, 0):g.dims[2], 1:g.dims[3])
    solve_solid_conduction(g, laws, law_at; k_W_mK, region, ranges, verbose)
end

"""Blocks of size h: metal fraction and mean metal temperature."""
function blocks(g, T; h)
    dx = Float64(voxel_size(g))
    n = (ceil(Int, last(g.xs) / h), ceil(Int, last(g.ys) / h), ceil(Int, (last(g.zs) - first(g.zs)) / h))
    z0 = Float64(first(g.zs))
    metal, heat, seen = zeros(n), zeros(n), zeros(Int, n)
    for k in 1:g.dims[3], j in searchsortedfirst(g.ys, 0):g.dims[2], i in searchsortedfirst(g.xs, 0):g.dims[1]
        B = clamp.(floor.(Int, (g.xs[i] / h, g.ys[j] / h, (g.zs[k] - z0) / h)) .+ 1, 1, n)
        seen[B...] += 1
        t = T[i, j, k]
        isfinite(t) || continue
        metal[B...] += 1
        heat[B...] += t
    end
    (; f=metal ./ max.(seen, 1), T=heat ./ max.(metal, 1), z0, h, dx)
end

"""Coarse SDF of the blocks kept, one block of margin."""
function block_mesh(b; f_min=0.2)
    n, h = size(b.f), Float32(b.h)
    ax(m, o) = range(Float32(o) - h / 2; step=h, length=m + 2)
    xs, ys, zs = ax(n[1], 0), ax(n[2], 0), ax(n[3], b.z0)
    g = SparseGrid(n .+ 2, xs, ys, zs; bg_value=h)
    for I in CartesianIndices(b.f)
        b.f[I] >= f_min && (g[(Tuple(I) .+ 1)...] = -h / 2)
    end
    m = voxel_mesh(g)
    # Blocks joined to the main part by an edge only would float.
    main = argmax(c -> count(==(c), m.component), unique(m.component))
    if any(!=(main), m.component)
        for (e, I) in enumerate(m.voxels)
            m.component[e] == main || (g[Int.(I)...] = h)
        end
        m = voxel_mesh(g)
    end
    m
end

"""Static thermoelastic solution, symmetry on x = 0 and y = 0.
Stiffness of a block: E(T) f^m. `top` is :free or :fixed (in x and y, at the flange)."""
function strains(b, mesh, alloy; m=1, thermal=true, p_gas=0.0, wet=nothing, top=:free)
    f = [b.f[(Int.(I) .- 1)...] for I in mesh.voxels]
    Te = [b.T[(Int.(I) .- 1)...] for I in mesh.voxels]
    Tn, wn = zeros(length(mesh.nodes_mm)), zeros(length(mesh.nodes_mm))
    for (e, c) in enumerate(mesh.elements), i in c
        Tn[i] += f[e] * Te[e]; wn[i] += f[e]
    end
    Tn ./= wn
    bin = clamp.(round.(Int, 10f), 1, 10)
    zmax = maximum(p -> p[3], mesh.nodes_mm)
    function deck(io)
        text = sprint(io -> export_calculix(mesh, io))
        println(io, "*HEADING\nSpike quarter, mm N MPa K")
        print(io, replace(text, "TYPE=C3D8," => "TYPE=C3D8I,"))
        for k in unique(bin)
            println(io, "*ELSET,ELSET=F$k")
            foreach(e -> println(io, e), findall(==(k), bin))
            println(io, "*MATERIAL,NAME=M$k\n*ELASTIC")
            for t in 100.0:50.0:1100.0
                @printf(io, "%.8g, %.4g, %.8g\n", alloy.E_MPa(t) * (k / 10)^m, alloy.nu, t)
            end
            @printf(io, "*EXPANSION,ZERO=%.8g\n", T0)
            for t in 100.0:50.0:1100.0
                @printf(io, "%.8g, %.8g\n", thermal ? alloy.alpha_mean(t) : 0.0, t)
            end
            println(io, "*SOLID SECTION,ELSET=F$k,MATERIAL=M$k")
        end
        println(io, "*INITIAL CONDITIONS,TYPE=TEMPERATURE\nNALL, $T0\n*STEP\n*STATIC,SOLVER=ITERATIVE CHOLESKY\n*BOUNDARY")
        for (i, q) in enumerate(mesh.nodes_mm)
            flange = top == :fixed && q[3] > zmax - 1e-3
            (abs(q[1]) < 1e-3 || flange) && println(io, "$i, 1, 1, 0")
            (abs(q[2]) < 1e-3 || flange) && println(io, "$i, 2, 2, 0")
        end
        # Quarter symmetry leaves the axial translation: one node holds it.
        println(io, argmin(i -> norm(mesh.nodes_mm[i] - SVector(0, 0, zmax)), eachindex(mesh.nodes_mm)), ", 3, 3, 0")
        export_calculix_temperature(mesh, io, Tn)
        p_gas > 0 && export_calculix_pressure(mesh, io, q -> wet(q) ? p_gas : 0.0)
        println(io, "*NODE PRINT,NSET=NALL\nU\n*EL PRINT,ELSET=SOLID\nS")
        println(io, "*END STEP")
        mesh
    end
    r = GaSdf._run_calculix(deck, read_calculix)
    (; u=r.displacement_mm, E=[alloy.E_MPa(Te[e]) * (bin[e] / 10)^m for e in eachindex(f)])
end

# Depth below the hot wall and slope of its meridian, near height z.
function wall_frame(a, z; dz=1.7)
    rs(z) = GaSdf._aerospike_spike_r(a, z)
    slope = (rs(z + dz) - rs(z - dz)) / 2dz
    q -> (rs(q[3]) - hypot(q[1], q[2])) / hypot(1, slope), slope
end
in_wall(q, d, z, window; dz=1.7, depth=4.5) =
    abs(q[3] - z) < dz && d < depth && window[1] <= atand(q[2], q[1]) <= window[2]

"""Free strain of the wall metal and its mean temperature, on the fine voxels.
Block averages are too coarse here: the wall loses 150 K in 1.6 mm."""
function wall_thermal(a, g, T, alloy; z=3.875, window=(0, 90))
    d, _ = wall_frame(a, z)
    acc = zeros(3)
    ks = searchsortedfirst(g.zs, z - 2):searchsortedlast(g.zs, z + 2)
    for k in ks, j in searchsortedfirst(g.ys, 0):g.dims[2], i in searchsortedfirst(g.xs, 0):g.dims[1]
        t = T[i, j, k]
        isfinite(t) || continue
        q = SVector{3,Float64}(g.xs[i], g.ys[j], g.zs[k])
        in_wall(q, d(q), z, window) || continue
        acc .+= alloy.E_MPa(t) .* [1, alloy.alpha_mean(t) * (t - T0), t]
    end
    (; free=acc[2] / acc[1], T_mean=acc[3] / acc[1])
end

"""Mean total strain of the wall blocks along the hoop and the meridian.
Subtract `wall_thermal(...).free` to get what the rest of the spike imposes."""
function wall_strain(a, mesh, s; z=3.875, window=(0, 90))
    d, slope = wall_frame(a, z)
    h = mesh.spacing_mm
    acc = zeros(3)
    for (e, c) in enumerate(mesh.elements)
        q = sum(i -> mesh.nodes_mm[i], c) / 8
        in_wall(q, d(q), z, window) || continue
        G = zeros(3, 3)
        for n in c, col in 1:3
            G[:, col] .+= s.u[:, n] .* sign(mesh.nodes_mm[n][col] - q[col]) ./ 4h
        end
        ε = (G + G') / 2
        r = hypot(q[1], q[2])
        er = SVector(q[1] / r, q[2] / r, 0.0)
        et = SVector(-er[2], er[1], 0.0)
        em = (SVector(0.0, 0.0, 1.0) + slope * er) / hypot(1, slope)
        acc .+= s.E[e] .* [1, dot(et, ε * et), dot(em, ε * em)]
    end
    (; hoop=acc[2] / acc[1], meridian=acc[3] / acc[1])
end

"""C3D10 slice stresses when the wall is held away from its free strain by
`hoop` and `meridian`. Channels run at β from the meridian; the shear between
the two directions is neglected."""
function apply(c, mesh, T, alloy, β; hoop, meridian)
    r = ThroatSlice.solve(c, mesh, T, alloy)
    along = hoop * sind(β)^2 + meridian * cosd(β)^2
    across = hoop * cosd(β)^2 + meridian * sind(β)^2
    u = 1e-3
    ux = ThroatSlice.run_case(mesh, T, alloy, c, u, 0.0; thermal=false, pressure=false)
    uz = ThroatSlice.run_case(mesh, T, alloy, c, 0.0, u; thermal=false, pressure=false)
    Tq, xq = ThroatSlice.points(mesh, T)
    σ = r.free .+ (across / u) .* ux .+ (along / u) .* uz
    cold = alloy.alpha_mean(c.s.T_cool_K) * (c.s.T_cool_K - T0)
    (; ThroatSlice.summary(σ, Tq, xq, r.w, alloy)..., along, across,
       share_along=along / (cold - r.strains[2]), share_across=across / (cold - r.strains[1]))
end

const ZONES = (("moyenne", (0, 90)), ("baie0", (0, 12)), ("baie60", (50, 70)),
               ("nervure30", (26, 34)), ("nervure90", (86, 90)))
const CASES = ((2.4, 1, 0.0, :free), (2.4, 2, 0.0, :free), (2.4, 1, 0.0, :fixed),
               (2.0, 1, 0.0, :free), (1.6, 1, 0.0, :free), (2.0, 1, 2.0, :free))

"""Full study: about 15 min and 5 GB, with CCX. Writes one row per case and zone."""
function report(path=joinpath(@__DIR__, "throat_restraint.csv"); alloy=copper_alloy(:cucrzr))
    a = redirect_stdout(() -> size_aerospike_engine(AerospikeSpec()), devnull)
    model = build_aerospike_engine(a; resolution=0.4f0, verbose=false)
    r = conduction(model)
    r.converged || error("conduction did not converge")
    free = [wall_thermal(a, model.solid, r.T, alloy; window) for (_, window) in ZONES]
    open(path, "w") do io
        println(io, "zone,theta_min_deg,theta_max_deg,hoop_total,meridian_total,free_fine,T_mean_K,bloc_mm,exposant_raideur,p_gaz_MPa,bride")
        for (h, m, p_gas, top) in CASES
            mesh, b = let b = blocks(model.solid, r.T; h); block_mesh(b), b end
            function wet(q) # chamber gas on the spike wall, above the throat
                x, y, z = q.center_mm
                a.z_throat_in_mm < z < a.z_face_mm - 2 &&
                    abs(hypot(x, y) - GaSdf._aerospike_spike_r(a, z)) < 1.8h
            end
            s = strains(b, mesh, alloy; m, p_gas, wet, top)
            for ((zone, window), t) in zip(ZONES, free)
                w = wall_strain(a, mesh, s; window)
                @printf(io, "%s,%d,%d,%.6f,%.6f,%.5f,%.0f,%.1f,%d,%.1f,%s\n",
                        zone, window..., w.hoop, w.meridian, t.free, t.T_mean, h, m, p_gas, top)
            end
            flush(io)
        end
    end
    path
end

"""Slice peaks for the retained case of the CSV (2 mm blocks, gas pressure)."""
function slice_report(; csv=joinpath(@__DIR__, "throat_restraint.csv"),
                        path=joinpath(@__DIR__, "throat_restraint_slice.csv"))
    rows = [split(l, ",") for l in readlines(csv)[2:end]]
    imposed = map(("moyenne", "nervure30")) do zone
        r = only(r for r in rows if r[1] == zone && r[8:11] == ["2.0", "1", "2.0", "free"])
        t, m, f = parse.(Float64, r[4:6])
        (zone, t - f, m - f)
    end
    a = redirect_stdout(() -> size_aerospike_engine(AerospikeSpec()), devnull)
    c = ThroatSlice.station(a, 3.875)
    β = GaSdf._aerospike_spike_helix_deg(a, a.spec, c.s.z_mm)
    mesh = ThroatSlice.slice_mesh(c)
    open(path, "w") do io
        println(io, "alliage,film_chaud,zone,hoop,meridian,vm_MPa,T_pic_K,limite_MPa,etendue_pct,part_canal,part_travers")
        for scale in (1.0, 1.15)
            T = ThroatSlice.heat(c, mesh; hot_scale=scale)
            for name in (:cucrzr, :grcop42), (zone, hoop, mer) in (("libre", 0.0, 0.0), imposed...)
                r = apply(c, mesh, T, copper_alloy(name), β; hoop, meridian=mer)
                @printf(io, "%s,%.2f,%s,%.6f,%.6f,%.1f,%.0f,%.0f,%.3f,%.3f,%.3f\n", name, scale, zone, hoop, mer,
                        r.vm, r.T, r.yield, r.strain_pct, r.share_along, r.share_across)
            end
        end
    end
    path
end

if abspath(PROGRAM_FILE) == @__FILE__
    report()
    slice_report()
end
end
