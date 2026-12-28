# ============================================================
#  aerospike_design_loop.jl — 3D-Map-Guided Aerospike Design Loop
#
#  First engineering application of `src/design_loop.jl`:
#    - Mixed continuous + categorical `AerospikeCandidate`
#      (`throat_geometry ∈ (:sharp, :fillet_4mm)` [geometry],
#       `rim_protection ∈ (:none, :cc_tile_3mm)` [simulation_only])
#    - Every trial re-runs `size_aerospike_engine` (consistent flows,
#      ΔP, cooling, injector, exit trims), builds the SparseGrid,
#      checks 3D flood-fill + overhang DFM + 2D inter-channel ribs,
#      and solves coupled 3D conduction at BOTH `rim_plume = 0` and
#      `rim_plume = 0.25` (rough)
#    - High-resolution confirmation re-evaluates baseline AND winner
#      at `0.50 mm` plus a smooth-tube upper-bound check
#    - Paired equal-budget control comparison (`aerospike_control_comparison`)
# ============================================================

"""
    AerospikeCandidate

Mixed continuous + categorical design candidate for the aerospike design loop.
- `spec`: full `AerospikeSpec` (continuous wall/channel/trim parameters)
- `throat_geometry`: `:sharp` (`r_spike_throat_fillet_mm = 0`) or `:fillet_4mm`
  (`r_spike_throat_fillet_mm = 4.0`, real printed geometry)
- `rim_protection`: `:none` or `:cc_tile_3mm` (simulated 3 mm C/C wall-law shield
  on the collector rim — **simulation only**, not voxelized)
"""
struct AerospikeCandidate
    spec            :: AerospikeSpec
    throat_geometry :: Symbol
    rim_protection  :: Symbol
    function AerospikeCandidate(spec::AerospikeSpec, throat_geometry::Symbol, rim_protection::Symbol)
        throat_geometry in (:sharp, :fillet_4mm) ||
            throw(ArgumentError("AerospikeCandidate: throat_geometry must be :sharp or :fillet_4mm"))
        rim_protection in (:none, :cc_tile_3mm) ||
            throw(ArgumentError("AerospikeCandidate: rim_protection must be :none or :cc_tile_3mm"))
        new(spec, throat_geometry, rim_protection)
    end
end

function Base.:(==)(a::AerospikeCandidate, b::AerospikeCandidate)
    a.throat_geometry === b.throat_geometry &&
    a.rim_protection === b.rim_protection &&
    a.spec == b.spec
end

function _with_aerospike_spec(spec::AerospikeSpec; overrides...)
    ov = Dict{Symbol,Any}(pairs(overrides))
    kw = NamedTuple{fieldnames(AerospikeSpec)}(
        Tuple(haskey(ov, f) ? ov[f] : getfield(spec, f) for f in fieldnames(AerospikeSpec))
    )
    AerospikeSpec(; kw...)
end

function _throat_fillet_for(mode::Symbol)::Float64
    mode === :sharp ? 0.0 : 4.0
end

function _rim_tile_for(mode::Symbol)
    mode === :cc_tile_3mm ? (; t_mm = 3.0, k_W_mK = 5.0, R_contact = 2e-4) : nothing
end

"""
    aerospike_candidate(spec=AerospikeSpec(); throat_geometry=nothing, rim_protection=:none)

Build an `AerospikeCandidate` keeping `spec.r_spike_throat_fillet_mm` synchronized
with `throat_geometry`.
"""
function aerospike_candidate(spec::AerospikeSpec = AerospikeSpec();
                             throat_geometry::Union{Nothing,Symbol} = nothing,
                             rim_protection::Symbol = :none)
    tg = throat_geometry === nothing ?
         (spec.r_spike_throat_fillet_mm > 0.0 ? :fillet_4mm : :sharp) :
         throat_geometry
    s2 = _with_aerospike_spec(spec; r_spike_throat_fillet_mm = _throat_fillet_for(tg))
    AerospikeCandidate(s2, tg, rim_protection)
end

function _update_candidate(c::AerospikeCandidate;
                           throat_geometry::Symbol = c.throat_geometry,
                           rim_protection::Symbol = c.rim_protection,
                           spec_overrides...)
    s = isempty(spec_overrides) ? c.spec : _with_aerospike_spec(c.spec; spec_overrides...)
    if throat_geometry !== c.throat_geometry
        s = _with_aerospike_spec(s; r_spike_throat_fillet_mm = _throat_fillet_for(throat_geometry))
    end
    AerospikeCandidate(s, throat_geometry, rim_protection)
end

# Fast 2D inter-channel rib peak across all 3 circuits (rough JH n=0.4, exact local Bartz).
# Avoids repeating 7 redundant 1D marches inside every design-loop iteration.
function _aerospike_fast_rib_2d(a::AerospikeSizing)
    p = a.spec
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    D_t = 2.0 * a.throat_gap_mm * 1e-3
    spike_mach = _aerospike_spike_mach(a, p)
    area_sp = _aerospike_subsonic_area(a, true)
    area_cw = _aerospike_subsonic_area(a, false)

    function branch_peak(loop, r_fn, β_fn, n_ch, on_spike, fl)
        prof = loop.profile
        n = length(prof)
        i_1d = argmax([s.T_wall_hot_K for s in prof])
        idxs = unique(sort!(vcat([1, i_1d, n], clamp.(round.(Int, range(1, n; length = 11)), 1, n))))
        area_fn = on_spike ? area_sp : area_cw
        t_best = -Inf
        z_best = NaN
        for idx in idxs
            st = prof[idx]
            z = st.z_mm
            r_w = on_spike ? _aerospike_spike_r(a, z) : _aerospike_cowl_in_r(a, z)
            r_ch = r_fn(z)
            w_eff = (2π * r_w / n_ch) * cosd(β_fn(z)) * 1e-3
            # Channels touching or leaving an unresolvably thin rib must fail, never be skipped.
            2e-3 * r_ch >= 0.94 * w_eff && return (; T_max_K = Inf, z_mm = z, rib_blocked = true)
            t_h = on_spike ? _aerospike_spike_t_hot(a, p, z) : p.t_hot_mm
            gas = _aerospike_gas_state(a, p, spike_mach, area_fn, z, on_spike)
            bfn = T -> begin
                hg, Taw, _ = bartz_htc_local(p.p_c_Pa, D_t, c_star, p.mu_g, p.cp_g,
                                             p.Pr_g, p.T_c_K, p.γ_gas;
                                             area_ratio = gas.area_ratio, M = gas.M, T_wall_K = T)
                (hg, Taw)
            end
            hc0 = st.h_c / get(st, :jh_factor, 1.0)
            res = solve_channel_wall_2d(; w_eff_m = w_eff, r_ch_m = r_ch * 1e-3,
                                        t_hot_m = t_h * 1e-3, t_cold_m = p.t_cold_mm * 1e-3,
                                        λ_wall = p.λ_wall_W_mK, h_g = st.h_g, T_aw_K = st.T_aw_K,
                                        h_c = hc0, T_cool_K = st.T_cool_K,
                                        fluid = fl, p_Pa = st.p_Pa, film_model = :fixed_n,
                                        bartz_fn = bfn, nx = 20, ny = 32)
            if res.T_wall_hot_max_K > t_best
                t_best = res.T_wall_hot_max_K
                z_best = z
            end
        end
        (; T_max_K = t_best, z_mm = z_best, rib_blocked = false)
    end

    up   = branch_peak(a.cooling.fuel_up,   z -> _aerospike_spike_ch_r(a, p, z),
                       z -> _aerospike_spike_helix_deg(a, p, z), p.n_channels, true, :ch4)
    dn   = branch_peak(a.cooling.fuel_down, z -> _aerospike_lower_ch_r(a, p, z),
                       z -> _aerospike_lower_helix_deg(a, p, z), p.n_lower_channels, true, :ch4)
    cowl = branch_peak(a.cooling.ox,        z -> _aerospike_cowl_ch_r(p, z),
                       z -> _aerospike_cowl_helix_deg(p, z), p.n_cowl_channels, false, :o2)
    (; spike_upper = up, spike_lower = dn, cowl,
       rib_blocked = up.rib_blocked || dn.rib_blocked || cowl.rib_blocked,
       T_max_K = max(up.T_max_K, dn.T_max_K, cowl.T_max_K))
end

function _aerospike_topology_ok(v, p::AerospikeSpec)
    checks = (
        ("throat pinched ($(round(100v.throat_area_ratio; digits=1))%)", v.throat_unpinched),
        ("CH4 loop disconnected",    v.fuel_spike_loop_to_plenum),
        ("CH4 upper channels",       v.channels_open_throat == p.n_channels),
        ("CH4 lower channels",       v.lower_channels_open == p.n_lower_channels),
        ("CH4 return risers",        v.return_risers_open == 6),
        ("LOX loop disconnected",    v.ox_cowl_loop_to_plenum),
        ("LOX cowl channels",        v.cowl_channels_open == p.n_cowl_channels),
        ("LOX lip jets",             v.lip_jets_open == p.n_cowl_downcomers),
        ("O2 exit trims",            v.ox_trim_open == p.n_cowl_channels),
        ("CH4 up trims",             v.fuel_up_trim_open == p.n_channels),
        ("CH4 riser trims",          v.fuel_dn_trim_open == 6),
        ("O2 injector bores",        v.ox_elements_open == p.n_elements),
        ("CH4 injector annuli",      v.fuel_elements_open == p.n_elements),
        ("LOX bypass",               v.zero_lox_bypass),
        ("CH4 -> chamber",           v.fuel_reaches_chamber),
        ("LOX -> chamber",           v.ox_reaches_chamber),
        ("internal cross-leak",      v.zero_internal_cross_leak),
        ("wall burn-through",        v.zero_wall_burn_through),
        ("exterior leak",            v.zero_exterior_leak),
        ("pocket leak",              v.zero_pocket_leak),
        ("trapped powder",           v.pockets_depowderable),
        ("bbox clipped",             v.no_bbox_clipping),
    )
    failed = [msg for (msg, ok) in checks if !ok]
    isempty(failed) ? (true, "ok") : (false, join(failed, ", "))
end

function _check_aerospike_geometry(cand::AerospikeCandidate;
                                   resolution::Real,
                                   overhang_max_pct::Real)
    sizing = size_aerospike_engine(cand.spec; verbose = false)
    sizing.feasible || return (false, "1D sizing infeasible", (; sizing))
    th = _aerospike_min_throat_area(sizing)
    (0.95 <= th.ratio_to_At <= 1.05) ||
        return (false, "throat pinched ($(round(100th.ratio_to_At; digits=1))%)", (; sizing))
    model = build_aerospike_engine(sizing; resolution = Float32(resolution), verbose = false)
    # 0.55 mm channels are sub-voxel above 0.55 mm; full flood-fill runs at <= 0.55 mm (e.g. confirm).
    check_flood = Float64(resolution) <= 0.55
    verif = nothing
    if check_flood
        verif = verify_aerospike_engine(model; verbose = false)
        ok, msg = _aerospike_topology_ok(verif, cand.spec)
        ok || return (false, msg, (; sizing, model, verif))
    end
    dfm = analyze_overhang(model.solid; build_dir = Vec3(0f0, 0f0, -1f0),
                           max_pct = Float64(overhang_max_pct), verbose = false)
    mass_kg = sparse_volume_mm3(model.solid) * 1e-9 * 8900.0
    rib_2d = _aerospike_fast_rib_2d(sizing)
    (true, "ok", (; sizing, model, verif, topology_checked = check_flood,
                    throat_area_ratio = th.ratio_to_At, dfm, mass_kg, rib_2d))
end

function _evaluate_aerospike_physics(cand::AerospikeCandidate, art;
                                     resolution::Real,
                                     limit_K::Real,
                                     overhang_max_pct::Real,
                                     severe_overhang_max_pct::Real,
                                     couple_lox::Bool,
                                     include_smooth::Bool = false)
    tile = _rim_tile_for(cand.rim_protection)
    map0  = aerospike_temperature_map(art.model; smooth = false, plume = 0.25, rim_plume = 0.0,
                                      limit_K, couple_lox, verbose = false)
    map25 = aerospike_temperature_map(art.model; smooth = false, plume = 0.25, rim_plume = 0.25,
                                      rim_tile = tile, limit_K, couple_lox, verbose = false)
    map_smooth = include_smooth ?
                 aerospike_temperature_map(art.model; smooth = true, plume = 0.25, rim_plume = 0.0,
                                           limit_K, couple_lox, verbose = false) : nothing

    p_crit_o2 = cryo_critical(:o2).p_crit
    constraints = (
        rib_2d_ok              = !art.rib_2d.rib_blocked && isfinite(art.rib_2d.T_max_K) && (art.rib_2d.T_max_K < limit_K),
        overhang_ok            = (art.dfm.overhang_pct <= overhang_max_pct) &&
                                 (art.dfm.severe_pct <= severe_overhang_max_pct),
        T_rim0_ok              = map0.converged && (map0.T_max_K < limit_K),
        T_rim25_ok             = map25.converged && (map25.T_max_K < limit_K),
        trim_rim0_ok           = map0.lox.trim_flow_ratio >= 0.98,
        trim_rim25_ok          = map25.lox.trim_flow_ratio >= 0.98,
        lox_supercrit_rim0_ok  = map0.lox.p_out_Pa > p_crit_o2,
        lox_supercrit_rim25_ok = map25.lox.p_out_Pa > p_crit_o2,
    )

    worst_map = map25.T_max_K >= map0.T_max_K ? map25 : map0
    worst_part = argmax(k -> worst_map.parts[k].T_K, collect(keys(worst_map.parts)))
    objective = max(map0.T_max_K, map25.T_max_K)

    metrics = (
        resolution_mm       = Float64(resolution),
        topology_checked    = art.topology_checked,
        T_max_K             = objective,
        T_rim0_K            = map0.T_max_K,
        T_rim25_K           = map25.T_max_K,
        T_ridge_rim0_K      = map0.parts[:spike_upper].T_K,
        T_ridge_rim25_K     = map25.parts[:spike_upper].T_K,
        T_lip_rim0_K        = map0.parts[:lip].T_K,
        T_lip_rim25_K       = map25.parts[:lip].T_K,
        T_cowl_rim0_K       = map0.parts[:cowl].T_K,
        T_lower_rim0_K      = map0.parts[:spike_lower].T_K,
        T_smooth_rim0_K     = map_smooth === nothing ? NaN : map_smooth.T_max_K,
        worst_part          = worst_part,
        worst_point_mm      = worst_map.parts[worst_part].point,
        trim_ratio_rim0     = map0.lox.trim_flow_ratio,
        trim_ratio_rim25    = map25.lox.trim_flow_ratio,
        p_out_rim0_MPa      = map0.lox.p_out_Pa / 1e6,
        p_out_rim25_MPa     = map25.lox.p_out_Pa / 1e6,
        dp_ch4_MPa          = art.sizing.dp_regen_Pa / 1e6,
        dp_lox_MPa          = art.sizing.dp_lox_regen_Pa / 1e6,
        rib_2d_max_K        = art.rib_2d.T_max_K,
        rib_2d_up_K         = art.rib_2d.spike_upper.T_max_K,
        rib_2d_dn_K         = art.rib_2d.spike_lower.T_max_K,
        rib_2d_cowl_K       = art.rib_2d.cowl.T_max_K,
        overhang_pct        = art.dfm.overhang_pct,
        severe_overhang_pct = art.dfm.severe_pct,
        mass_kg             = art.mass_kg,
        throat_area_ratio   = art.throat_area_ratio,
        throat_geometry     = cand.throat_geometry,
        rim_protection      = cand.rim_protection,
    )
    (; constraints, objective, metrics, artifact = (; art..., map0, map25, map_smooth))
end

# 3D-hotspot-driven proposal rule for `AerospikeCandidate`.
# Phase 1 fixes violated hard constraints first; Phase 2 targets only the active
# bottleneck (`worst_part`) once all constraints pass. Always prioritizes real
# `:geometry` modifications before any `:simulation_only` shield, and never repeats
# a candidate already attempted in `history`.
function _propose_aerospike_moves(current::DesignEval{AerospikeCandidate}, history;
                                  limit_K::Float64,
                                  allow_simulation_only::Bool)
    cand = current.candidate
    sp = cand.spec
    m = current.metrics
    tried = Set{AerospikeCandidate}(e.eval.candidate for e in history)
    push!(tried, cand)

    moves = DesignMove[]
    function add_cat!(label, next_cand; mode = :geometry)
        next_cand in tried && return
        push!(moves, DesignMove(label, next_cand; kind = :categorical, mode))
    end
    function add_cont!(label, fn; mode = :geometry)
        fn(1.0) in tried && return
        push!(moves, DesignMove(label, fn; kind = :continuous, mode, backtrack = true))
    end

    # Phase 1: fix violated hard constraints first (in priority order)
    if !current.feasible
        # 1a. Spike throat ridge over temperature limit
        if m.T_ridge_rim0_K >= limit_K || m.T_ridge_rim25_K >= limit_K
            if cand.throat_geometry === :sharp
                add_cat!("throat_geometry :sharp -> :fillet_4mm",
                         _update_candidate(cand; throat_geometry = :fillet_4mm); mode = :geometry)
            end
            if sp.t_hot_throat_mm > 1.00 + 1e-3
                t0 = sp.t_hot_throat_mm
                Δ = t0 - 1.00
                add_cont!(@sprintf("t_hot_throat %.2f -> 1.00 mm", t0),
                          α -> _update_candidate(cand; t_hot_throat_mm = round(t0 - α * Δ; digits = 3));
                          mode = :geometry)
            end
            if sp.r_ch_throat_mm > 0.60 + 1e-3
                r0 = sp.r_ch_throat_mm
                Δ = min(0.05, r0 - 0.60)
                add_cont!(@sprintf("r_ch_throat %.2f -> %.2f mm", r0, r0 - Δ),
                          α -> _update_candidate(cand; r_ch_throat_mm = round(r0 - α * Δ; digits = 3));
                          mode = :geometry)
            end
        end

        # 1b. LOX trim shortfall under collector-rim heating (`rim_plume = 0.25`)
        if m.trim_ratio_rim25 < 0.98 && sp.ox_trim_oversize < 1.05 - 1e-3
            ov0 = sp.ox_trim_oversize
            Δ = 1.05 - ov0
            add_cont!(@sprintf("ox_trim_oversize %.2f -> 1.05", ov0),
                      α -> _update_candidate(cand; ox_trim_oversize = round(ov0 + α * Δ; digits = 3));
                      mode = :geometry)
        end

        # 1c. Cowl / lower-spike over temperature limit or 2D rib failure
        if (m.T_cowl_rim0_K >= limit_K || m.rib_2d_cowl_K >= limit_K) && sp.r_ch_cowl_lip_mm > 0.66 + 1e-3
            r0 = sp.r_ch_cowl_lip_mm
            Δ = min(0.04, r0 - 0.66)
            add_cont!(@sprintf("r_ch_cowl_lip %.2f -> %.2f mm", r0, r0 - Δ),
                      α -> _update_candidate(cand; r_ch_cowl_lip_mm = round(r0 - α * Δ; digits = 3));
                      mode = :geometry)
        end
        if (m.T_lower_rim0_K >= limit_K || m.rib_2d_dn_K >= limit_K) && sp.r_ch_lower_top_mm > 0.50 + 1e-3
            r0 = sp.r_ch_lower_top_mm
            Δ = min(0.04, r0 - 0.50)
            add_cont!(@sprintf("r_ch_lower_top %.2f -> %.2f mm", r0, r0 - Δ),
                      α -> _update_candidate(cand; r_ch_lower_top_mm = round(r0 - α * Δ; digits = 3));
                      mode = :geometry)
        end

        # 1d. Simulated rim shield only if lip/trim still fails and allowed
        if allow_simulation_only && cand.rim_protection === :none &&
           (m.T_lip_rim25_K >= limit_K || m.trim_ratio_rim25 < 0.98)
            add_cat!("rim_protection :none -> :cc_tile_3mm [sim-only]",
                     _update_candidate(cand; rim_protection = :cc_tile_3mm); mode = :simulation_only)
        end
        return isempty(moves) ? nothing : moves
    end

    # Phase 2: all constraints pass — improve thermal margin on the active bottleneck only
    if m.worst_part === :spike_upper
        if cand.throat_geometry === :sharp
            add_cat!("throat_geometry :sharp -> :fillet_4mm",
                     _update_candidate(cand; throat_geometry = :fillet_4mm); mode = :geometry)
        elseif sp.t_hot_throat_mm > 1.00 + 1e-3
            t0 = sp.t_hot_throat_mm
            Δ = t0 - 1.00
            add_cont!(@sprintf("t_hot_throat %.2f -> 1.00 mm", t0),
                      α -> _update_candidate(cand; t_hot_throat_mm = round(t0 - α * Δ; digits = 3));
                      mode = :geometry)
        end
    elseif m.worst_part === :lip && allow_simulation_only && cand.rim_protection === :none
        add_cat!("rim_protection :none -> :cc_tile_3mm [sim-only]",
                 _update_candidate(cand; rim_protection = :cc_tile_3mm); mode = :simulation_only)
    elseif m.worst_part === :cowl && sp.r_ch_cowl_lip_mm > 0.66 + 1e-3
        r0 = sp.r_ch_cowl_lip_mm
        Δ = min(0.04, r0 - 0.66)
        add_cont!(@sprintf("r_ch_cowl_lip %.2f -> %.2f mm", r0, r0 - Δ),
                  α -> _update_candidate(cand; r_ch_cowl_lip_mm = round(r0 - α * Δ; digits = 3));
                  mode = :geometry)
    end

    isempty(moves) ? nothing : moves
end

"""
    aerospike_design_problem(; resolution=0.80f0, confirm_resolution=0.50f0,
                             limit_K=900.0, overhang_max_pct=2.0,
                             confirm_overhang_max_pct=2.0,
                             severe_overhang_max_pct=1.0,
                             allow_simulation_only=true, couple_lox=true) → DesignProblem

Build a `DesignProblem` driving the aerospike with its 3D coupled temperature map
at both `rim_plume = 0` and `rim_plume = 0.25`, plus 1D sizing, 2D rib sweep,
3D flood-fill topology (`≤ 0.55 mm`), and `-Z` LPBF overhang checks.
"""
function aerospike_design_problem(; resolution::Real = 0.80f0,
                                    confirm_resolution::Real = 0.50f0,
                                    limit_K::Real = 900.0,
                                    overhang_max_pct::Real = 2.0,
                                    confirm_overhang_max_pct::Real = 2.0,
                                    severe_overhang_max_pct::Real = 1.0,
                                    allow_simulation_only::Bool = true,
                                    couple_lox::Bool = true)
    lim = Float64(limit_K)
    ovh = Float64(overhang_max_pct)
    covh = Float64(confirm_overhang_max_pct)
    sovh = Float64(severe_overhang_max_pct)

    check_geom(cand::AerospikeCandidate) =
        _check_aerospike_geometry(cand; resolution, overhang_max_pct = ovh)

    evaluate(cand::AerospikeCandidate, art) =
        _evaluate_aerospike_physics(cand, art; resolution, limit_K = lim,
                                    overhang_max_pct = ovh, severe_overhang_max_pct = sovh,
                                    couple_lox, include_smooth = false)

    function confirm_fn(cand::AerospikeCandidate)
        ok, msg, art = _check_aerospike_geometry(cand; resolution = confirm_resolution,
                                                 overhang_max_pct = covh)
        ok || return DesignEval(cand, false, msg, Pair{Symbol,Bool}[], false, 1, Inf, (;), art)
        r = _evaluate_aerospike_physics(cand, art; resolution = confirm_resolution, limit_K = lim,
                                        overhang_max_pct = covh, severe_overhang_max_pct = sovh,
                                        couple_lox, include_smooth = true)
        cons = _normalize_constraints(r.constraints)
        n_viol = count(p -> !last(p), cons)
        DesignEval(cand, true, msg, cons, n_viol == 0, n_viol, r.objective, r.metrics, r.artifact)
    end

    DesignProblem(;
        name = "Aerospike 3D-guided thermal & hydraulic loop",
        check_geometry = check_geom,
        evaluate,
        propose = (cur, hist) -> _propose_aerospike_moves(cur, hist; limit_K = lim,
                                                          allow_simulation_only),
        done = (cur, _) -> cur.feasible && cur.metrics.T_max_K < lim - 30.0,
        confirm = confirm_fn,
    )
end

"""
    solve_aerospike_design(initial=aerospike_candidate();
                           resolution=0.80f0, confirm_resolution=0.50f0,
                           limit_K=900.0, min_improvement=15.0,
                           max_iterations=5, max_evaluations=8,
                           allow_simulation_only=true, confirm=false, verbose=true)

Run the 3D-map-guided parametric design loop on `initial::AerospikeCandidate`.
`min_improvement` defaults to `15.0 K` to guard against coarse-grid noise (`0.8 -> 0.5 mm`).
"""
function solve_aerospike_design(initial::AerospikeCandidate = aerospike_candidate();
                                resolution::Real = 0.80f0,
                                confirm_resolution::Real = 0.50f0,
                                limit_K::Real = 900.0,
                                overhang_max_pct::Real = 2.0,
                                confirm_overhang_max_pct::Real = 2.0,
                                min_improvement::Real = 15.0,
                                max_iterations::Int = 5,
                                max_evaluations::Int = 8,
                                allow_simulation_only::Bool = true,
                                couple_lox::Bool = true,
                                confirm::Bool = false,
                                verbose::Bool = true)
    prob = aerospike_design_problem(; resolution, confirm_resolution, limit_K,
                                    overhang_max_pct, confirm_overhang_max_pct,
                                    allow_simulation_only, couple_lox)
    run_design_loop(prob, initial; max_iterations, max_evaluations,
                    min_improvement, confirm, verbose)
end

"""
    aerospike_control_comparison(; resolution=0.80f0, limit_K=900.0,
                                 overhang_max_pct=2.0, min_improvement=15.0,
                                 couple_lox=true, verbose=true)

Paired ablation from an intentionally degraded spike throat wall
(`t_hot_throat_mm = 1.45 mm`, `t_hot_mm = 1.35 mm`): compares a local `−0.35 mm`
wall thinning at the 3D hotspot (`t_hot_throat_mm: 1.45 -> 1.10 mm`) against
removing the same `−0.35 mm` thickness on the rest of the hot wall away from the
throat arc (`t_hot_mm: 1.35 -> 1.00 mm`, larger affected area/volume, `−0.3 kg`),
at matched ΔP and mass flow. Compares on `T_ridge_rim0_K` with `min_improvement`
noise floor while still enforcing all 8 hard constraints across `rim_plume = 0` and `0.25`.
"""
function aerospike_control_comparison(; resolution::Real = 0.80f0,
                                        limit_K::Real = 900.0,
                                        overhang_max_pct::Real = 2.0,
                                        min_improvement::Real = 15.0,
                                        couple_lox::Bool = true,
                                        verbose::Bool = true)
    base = aerospike_candidate(AerospikeSpec(t_hot_throat_mm = 1.45, t_hot_mm = 1.35))
    guided = DesignMove("guided: t_hot_throat 1.45 -> 1.10 mm (−0.35 mm at throat arc)",
                        _update_candidate(base; t_hot_throat_mm = 1.10);
                        kind = :continuous, mode = :geometry)
    control = DesignMove("control: t_hot_mm 1.35 -> 1.00 mm (−0.35 mm away from throat)",
                         _update_candidate(base; t_hot_mm = 1.00);
                         kind = :continuous, mode = :geometry)
    prob = aerospike_design_problem(; resolution, limit_K, overhang_max_pct,
                                    allow_simulation_only = false, couple_lox)
    compare_control(prob, base, guided, control;
                    min_improvement, metric = ev -> ev.metrics.T_ridge_rim0_K, verbose)
end
