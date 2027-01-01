using GaSdf, Printf, LinearAlgebra

include("run_lip_fine_study.jl")

function trim_ratio_from_lox(a, lox_loop)
    p = a.spec
    ox = lox_loop.ox
    if ox.p_out_Pa > p.p_c_Pa + a.dp_ox_Pa && isfinite(ox.T_out_K)
        jet = cryo_orifice_flow(:o2, cryo_props(:o2, ox.p_out_Pa, ox.T_out_K).h,
                                ox.p_out_Pa, p.p_c_Pa + a.dp_ox_Pa)
        return p.n_cowl_channels * p.Cd_trim * π * (1e-3a.r_ox_trim_mm)^2 * jet.G / a.m_dot_ox_kg_s
    end
    0.0
end

# Interpolate Q_W across exact coupled 0.40 mm maps using effective conductance
# G_eff(R) = 1 / (1 / h_ref + R), which tracks the physical 1/(1 + h*R) heat decay.
function interp_Q_by_R(exact_pts, R_target::Float64, h_ref::Float64)
    Rs = [pt.R for pt in exact_pts]
    idx = searchsortedlast(Rs, R_target)
    idx = clamp(idx, 1, length(Rs) - 1)
    p1, p2 = exact_pts[idx], exact_pts[idx + 1]
    G(R) = 1.0 / (1.0 / h_ref + R)
    w = (G(R_target) - G(p1.R)) / (G(p2.R) - G(p1.R))
    lerp(a, b) = a + w * (b - a)
    (; collector = lerp(p1.Q.collector, p2.Q.collector),
       jets      = lerp(p1.Q.jets,      p2.Q.jets),
       torus     = lerp(p1.Q.torus,     p2.Q.torus),
       jacket    = lerp(p1.Q.jacket,    p2.Q.jacket))
end

function solve_ysz_case(a, grid, lox_state; rim_plume::Float64, R_coat::Float64, k_W_mK::Float64=320.0)
    t0 = time()
    w = GaSdf._aerospike_wall_laws(a, grid.labels, voxel_size(grid.solid),
                                   lox_state.T_col, lox_state.T_jet, lox_state.lox_loop;
                                   smooth=false, plume=0.25, rim_plume, rim_tile_R=R_coat)
    result = solve_solid_conduction(grid.solid, w.laws, w.law_at; k_W_mK, region=grid.region, verbose=false)
    t_solve = time() - t0

    T_lip = -Inf; lip_pt = Vec3(0f0, 0f0, 0f0); lip_θ = 0.0
    T_back_max = -Inf
    T_hot_max  = -Inf
    T_back_at_hot = NaN
    dT_layer_max = 0.0
    q_max_W_m2 = 0.0
    Q_rim_W = 0.0
    A_rim_m2 = 0.0

    for f in result.walls
        q = GaSdf._voxel_point(grid.solid, f.solid)
        θ = rad2deg(atan(Float64(q[2]), Float64(q[1])))
        abs(θ) <= 22.5 || continue
        if w.part[f.law] === :lip && f.T_K > T_lip
            T_lip = f.T_K; lip_pt = q; lip_θ = θ
        end
        if w.rim_gas > 0 && f.law == w.rim_gas
            Q_rim_W += 8.0 * f.heat_W
            if f.area_mm2 > 0
                A_rim_m2 += 8.0 * 1e-6 * f.area_mm2
                q_loc = 1e6 * f.heat_W / f.area_mm2   # W/m²
                dT_loc = q_loc * R_coat
                T_surf = f.T_K + dT_loc
                f.T_K > T_back_max && (T_back_max = f.T_K)
                q_loc > q_max_W_m2 && (q_max_W_m2 = q_loc)
                dT_loc > dT_layer_max && (dT_layer_max = dT_loc)
                if T_surf > T_hot_max
                    T_hot_max = T_surf
                    T_back_at_hot = f.T_K
                end
            end
        end
    end
    q_avg_W_m2 = A_rim_m2 > 0 ? Q_rim_W / A_rim_m2 : 0.0
    dT_layer_avg = q_avg_W_m2 * R_coat
    (; T_lip, r=hypot(Float64(lip_pt[1]), Float64(lip_pt[2])), z=Float64(lip_pt[3]), θ=lip_θ,
       T_hot_max, T_back_max, T_back_at_hot,
       dT_layer_max, dT_layer_avg,
       Q_rim_kW = 1e-3 * Q_rim_W,
       q_max_MW_m2 = 1e-6 * q_max_W_m2,
       q_avg_MW_m2 = 1e-6 * q_avg_W_m2,
       A_rim_cm2 = 1e4 * A_rim_m2,
       converged = result.converged, t_solve)
end

function run_ysz_study()
    t_global = time()
    spec = AerospikeSpec()
    a = size_aerospike_engine(spec; verbose=false)

    # Reference Bartz h_g on the rim at T_wall = 600 K (for physically linear G_eff interpolation)
    c_star = spec.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    D_t = 2a.throat_gap_mm * 1e-3
    mach = GaSdf._aerospike_spike_mach(a, spec)
    area_c = GaSdf._aerospike_subsonic_area(a, false)
    s0 = GaSdf._aerospike_gas_state(a, spec, mach, area_c, 0.0, false)
    h_bartz_0 = first(GaSdf._bartz_film(spec, D_t, c_star, s0, 600.0))

    println("===========================================================================")
    println("  PHASE A: 4 coupled full 0.40 mm maps (±30°, |θ|<=22.5°) for nominal YSZ")
    println("===========================================================================")
    model = build_aerospike_engine(a; resolution=0.40f0, verbose=false)

    # Exact coupled 0.40 mm maps already measured on e9433a1 / 484ff2e:
    # (rim=0.25 bare & C/C from e9433a1 ±30°; rim=0.11 bare & C/C from 484ff2e — Q matches <0.3%)
    exact_by_rim = Dict{Float64, Vector{Any}}(
        0.11 => Any[
            (R=0.0,    label="bare",   trim=1.1000, T_tor=116.6, T_lip_map=NaN,
             Q=(; collector=37.6e3, jets=68.8e3, torus=57.4e3, jacket=626.3e3)),
            (R=8.0e-4, label="cc_3mm", trim=1.1440, T_tor=113.9, T_lip_map=NaN,
             Q=(; collector=34.7e3, jets=59.9e3, torus=55.3e3, jacket=619.8e3)),
        ],
        0.25 => Any[
            (R=0.0,    label="bare",   trim=1.0082, T_tor=122.27, T_lip_map=869.39,
             Q=(; collector=43.2e3, jets=86.5e3, torus=61.6e3, jacket=643.3e3)),
            (R=8.0e-4, label="cc_3mm", trim=1.1248, T_tor=114.94, T_lip_map=821.76,
             Q=(; collector=35.6e3, jets=63.2e3, torus=56.0e3, jacket=623.9e3)),
        ],
    )

    for rp in (0.11, 0.25), t_mm in (0.1, 0.2)
        t0 = time()
        m = aerospike_temperature_map(model; rim_plume=rp,
                                      rim_tile=(; t_mm, k_W_mK=1.0, R_contact=0.0),
                                      couple_lox=true, verbose=false)
        dt = time() - t0
        R = 1e-3 * t_mm / 1.0
        push!(exact_by_rim[rp], (
            R=R, label=@sprintf("ysz_%.1fmm_k1.0", t_mm),
            trim=m.lox.trim_flow_ratio, T_tor=m.lox.T_torus_K, T_lip_map=m.parts[:lip].T_K,
            Q=m.lox.Q_W, T_hot_map=m.tile.T_hot_max_K, T_back_map=m.tile.T_back_max_K,
            Q_rim_map=1e-3*m.tile.heat_W,
        ))
        @printf("  rim=%.2f YSZ %.1f mm (k=1.0, R=%.1e): %.1fs | map04 T_lip=%6.2f K | trim=%.4f | T_tor=%.2f K | p_out=%.3f MPa\n",
                rp, t_mm, R, dt, m.parts[:lip].T_K, m.lox.trim_flow_ratio, m.lox.T_torus_K, 1e-6*m.lox.p_out_Pa)
        @printf("    Q=(col=%.1f, jets=%.1f, tor=%.1f, jac=%.1f) kW | map04 Tile: T_hot=%.1f K, T_back=%.1f K, Q_rim=%.1f kW\n",
                1e-3*m.lox.Q_W.collector, 1e-3*m.lox.Q_W.jets, 1e-3*m.lox.Q_W.torus, 1e-3*m.lox.Q_W.jacket,
                m.tile.T_hot_max_K, m.tile.T_back_max_K, 1e-3*m.tile.heat_W)
        flush(stdout)
    end
    model = nothing; GC.gc()

    for rp in (0.11, 0.25)
        sort!(exact_by_rim[rp]; by = pt -> pt.R)
        # Validate interpolation accuracy at R = 2e-4 from (R = 1e-4, R = 8e-4)
        pts = exact_by_rim[rp]
        Q_pred = interp_Q_by_R([pts[2], pts[4]], 2e-4, rp * h_bartz_0)
        Q_true = pts[3].Q
        @printf("  [Interp check rim=%.2f @ R=2e-4 from 1e-4 & 8e-4]: Q_pred=(%.2f,%.2f,%.2f) vs exact=(%.2f,%.2f,%.2f) kW\n",
                rp, 1e-3*Q_pred.collector, 1e-3*Q_pred.jets, 1e-3*Q_pred.torus,
                1e-3*Q_true.collector, 1e-3*Q_true.jets, 1e-3*Q_true.torus)
    end
    flush(stdout)

    println("\n===========================================================================")
    println("  PHASE B: Enlarged ±30° lip sector at 0.25 mm (read |θ| <= 22.5°, on/off)")
    println("===========================================================================")
    g25_on  = build_lip_sector_grid(a; dx=0.25, half_deg=30.0, z_hi=24.0, z_target_near0=0.0)
    g25_off = build_lip_sector_grid(a; dx=0.25, half_deg=30.0, z_hi=24.0, z_target_near0=0.0625)
    @printf("  0.25 mm grids built (on=%.3f, off=%.3f) in %.1fs\n",
            g25_on.z_near0, g25_off.z_near0, g25_on.t_build + g25_off.t_build)
    flush(stdout)

    # Unique R configurations to evaluate (note: 0.1 mm @ k=0.7 ≡ 0.2 mm @ k=1.4 -> R = 1.4286e-4!)
    configs = [
        ("bare",             0.0,        "exact_040"),
        ("ysz_0.1mm_k1.4",   1e-4/1.4,   "interp_LOX"),
        ("ysz_0.1mm_k1.0",   1e-4/1.0,   "exact_040"),
        ("ysz_0.1k0.7_0.2k1.4", 1e-4/0.7, "interp_LOX"),
        ("ysz_0.2mm_k1.0",   2e-4/1.0,   "exact_040"),
        ("ysz_0.2mm_k0.7",   2e-4/0.7,   "interp_LOX"),
        ("cc_3mm_k5_Rc2e-4", 8e-4,       "exact_040"),
    ]

    csv_path = joinpath(@__DIR__, "ysz_comparison.csv")
    open(csv_path, "w") do io
        println(io, "rim_plume,config,R_m2KW,lox_source,trim_ratio,T_torus_K," *
                    "T25_on_K,T25_off_K,gain_bare_on_K,gain_bare_off_K,diff_cc_on_K," *
                    "T_hot_max_K,T_back_max_K,T_back_at_hot_K,dT_layer_max_K,dT_layer_avg_K," *
                    "Q_rim_kW,q_max_MW_m2,q_avg_MW_m2")
    end

    for rp in (0.11, 0.25)
        println("\n--- rim_plume = $(rp) (plume nez = 0.25 fixe, revêtement sur rebord uniquement) ---")
        pts = exact_by_rim[rp]
        exact_map = Dict(pt.R => pt for pt in pts)
        h_ref = rp * h_bartz_0
        rows = Any[]
        for (cfg, R, src) in configs
            Q = haskey(exact_map, R) ? exact_map[R].Q : interp_Q_by_R(pts, R, h_ref)
            ls = exact_lox_state(a, Q)
            trim = haskey(exact_map, R) ? exact_map[R].trim : trim_ratio_from_lox(a, ls.lox_loop)
            r_on  = solve_ysz_case(a, g25_on,  ls; rim_plume=rp, R_coat=R)
            r_off = solve_ysz_case(a, g25_off, ls; rim_plume=rp, R_coat=R)
            push!(rows, (; cfg, R, src, trim, T_tor=ls.T_tor, r_on, r_off))
        end
        bare_on  = rows[1].r_on.T_lip
        bare_off = rows[1].r_off.T_lip
        cc_on    = rows[end].r_on.T_lip
        for row in rows
            g_on  = row.r_on.T_lip  - bare_on
            g_off = row.r_off.T_lip - bare_off
            d_cc  = row.r_on.T_lip  - cc_on
            @printf("  %-20s R=%6.2e (%-10s) | trim=%5.1f%% | T_lip on/off=%6.1f/%6.1f K (vs nu=%+5.1f/%+5.1f, vs CC=%+5.1f) | T_hot=%6.0f K | T_Cu=%5.1f K | dT_couche max/moy=%6.0f/%5.0f K | Q_rim=%5.1f kW (q=%.2f/%.2f MW/m²)\n",
                    row.cfg, row.R, row.src, 100*row.trim,
                    row.r_on.T_lip, row.r_off.T_lip, g_on, g_off, d_cc,
                    row.r_on.T_hot_max, row.r_on.T_back_max,
                    row.r_on.dT_layer_max, row.r_on.dT_layer_avg,
                    row.r_on.Q_rim_kW, row.r_on.q_max_MW_m2, row.r_on.q_avg_MW_m2)
            open(csv_path, "a") do io
                @printf(io, "%.2f,%s,%.6e,%s,%.4f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.1f,%.2f,%.2f,%.1f,%.1f,%.2f,%.3f,%.3f\n",
                        rp, row.cfg, row.R, row.src, row.trim, row.T_tor,
                        row.r_on.T_lip, row.r_off.T_lip, g_on, g_off, d_cc,
                        row.r_on.T_hot_max, row.r_on.T_back_max, row.r_on.T_back_at_hot,
                        row.r_on.dT_layer_max, row.r_on.dT_layer_avg,
                        row.r_on.Q_rim_kW, row.r_on.q_max_MW_m2, row.r_on.q_avg_MW_m2)
            end
        end
        flush(stdout)
    end

    @printf("\nTotal elapsed time: %.1f min\n", (time() - t_global) / 60.0)
end

abspath(PROGRAM_FILE) == @__FILE__() && run_ysz_study()
