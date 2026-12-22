# =============================================================================
# aerospike_cooling.jl — Station-by-station regenerative cooling of the aerospike
#
# Marches each coolant along its channel with real-fluid properties (cryo_props):
#   • CH₄ spike loop : spike base → helical skin channels → sonic throat → chamber
#                      inner wall → fuel plenum.
#   • LOX cowl loop  : supply torus → DOWN channel along the cowl inner wall → lip
#                      turnaround (K = 1.5) → UP channel → LOX plenum.
# At each station: full Bartz with σ, local A/A_t and Mach (Angelino Prandtl-Meyer on
# the spike, isentropic subsonic in the annular chamber, sonic at the cowl lip), 1D
# wall conduction through t_hot, Gnielinski (× Dean factor on the helix) on the
# channel wetted perimeter π·D for the hot-wall strip 2π·r_wall/N. Heat raises the
# coolant enthalpy; Colebrook (× Dean factor) lowers its pressure. Below the critical
# pressure the march stops where the bulk coolant reaches saturated liquid.
# Not modelled: circumferential conduction between channels (fin effect), radiation,
# film cooling, two-phase flow and the unheated plenum runs except their friction.
# =============================================================================

# Mach number along the Angelino spike surface (supersonic, z ≤ z_throat_in).
function _aerospike_spike_mach(g, spec)
    ν_e = deg2rad(g.ν_exit_deg)
    zs, Ms = Float64[], Float64[]
    for M in range(1.0001, g.M_exit; length = 1024)
        ν  = prandtl_meyer(M, spec.γ_gas)
        μ  = asin(1.0 / M)
        α  = ν_e - ν
        term = clamp((area_mach_ratio(M, spec.γ_gas) / spec.expansion_ratio) *
                     sin(α + μ) / sin(μ), 0.0, 1.0)
        r = g.R_e_mm * sqrt(1.0 - term)
        push!(zs, -(g.R_e_mm - r) / tan(α + μ)); push!(Ms, M)
    end
    order = sortperm(zs)
    zs, Ms = zs[order], Ms[order]
    z -> _lin(zs, Ms, clamp(z, first(zs), last(zs)))
end

# Local (A/A_t, M) of the hot gas next to a wall station.
function _aerospike_gas_state(g, spec, spike_mach, z, on_spike::Bool)
    if on_spike && z <= g.z_throat_in_mm
        M = spike_mach(z)
        return (area_ratio = area_mach_ratio(M, spec.γ_gas), M = M)
    end
    z <= g.z_throat_in_mm && return (area_ratio = 1.0, M = 1.0)  # cowl lip, sonic line
    A = π * (_aerospike_cowl_in_r(g, z)^2 - _aerospike_spike_r(g, z)^2)
    AR = max(A / g.A_throat_mm2, 1.0)
    (area_ratio = AR, M = AR ≈ 1.0 ? 1.0 : mach_from_area_ratio(AR, spec.γ_gas; supersonic = false))
end

# Wall balance at one station: iterate T_wg because σ depends on it.
function _aerospike_wall(spec, gas, c_star, D_t, T_cool, h_c, w_hot, D_ch)
    T_wg = 0.5 * (spec.T_c_K + T_cool) * 0.3
    local h_g, T_aw, σ, q
    for _ in 1:40
        (h_g, T_aw, σ) = bartz_htc_local(spec.p_c_Pa, D_t, c_star, spec.mu_g, spec.cp_g,
                                         spec.Pr_g, spec.T_c_K, spec.γ_gas;
                                         area_ratio = gas.area_ratio, M = gas.M, T_wall_K = T_wg)
        R = 1.0 / h_g + spec.t_hot_mm * 1e-3 / spec.λ_wall_W_mK + w_hot / (h_c * π * D_ch)
        q = (T_aw - T_cool) / R
        T_new = T_aw - q / h_g
        abs(T_new - T_wg) < 1e-3 && (T_wg = T_new; break)
        T_wg = 0.5 * (T_wg + T_new)
    end
    (; q, T_wg, T_wc = T_cool + q * w_hot / (h_c * π * D_ch), h_g, T_aw, σ)
end

"""
    _march_coolant(spec, fluid, m_ch, p_in, T_in, stations, gas_at, c_star, D_t;
                   unheated_in_m=0, unheated_out_m=0, turn=nothing)

March one channel. `stations` is a vector of `(z, r_wall, r_ch, w_hot, dl, ds, κ)` in
flow order (mm, except `dl`, `ds` in m); `turn = (index, K)` adds a local loss.
"""
function _march_coolant(spec, fluid::Symbol, m_ch, p_in, T_in, stations, gas_at, c_star, D_t;
                        unheated_in_m = 0.0, unheated_out_m = 0.0, turn = nothing)
    ε = spec.roughness_um * 1e-6
    p = p_in
    h = cryo_props(fluid, p, T_in).h
    friction(props, D, len, κ) = begin
        v  = m_ch / (props.ρ * π * D^2 / 4)
        Re = reynolds(props.ρ, v, D, props.μ)
        colebrook_friction(Re, ε / D) * coil_friction_factor(κ) * (len / D) * 0.5 * props.ρ * v^2
    end
    D0 = 2e-3 * first(stations).r_ch
    p -= friction(cryo_props(fluid, p, T_in), D0, unheated_in_m, 0.0)
    prof = NamedTuple[]
    status = :ok
    Q = 0.0
    for (i, st) in enumerate(stations)
        sat = cryo_saturation(fluid, p)
        if sat !== nothing && h >= sat.h_liq
            status = :boiling; break
        end
        T = try
            cryo_temperature(fluid, p, h)
        catch err
            err isa DomainError || rethrow()
            status = :out_of_table; break
        end
        props = cryo_props(fluid, p, T)
        D = 2e-3 * st.r_ch
        v = m_ch / (props.ρ * π * D^2 / 4)
        Re = reynolds(props.ρ, v, D, props.μ)
        h_c = gnielinski(Re, props.Pr, props.k, D) * coil_nusselt_factor(st.κ)
        gas = gas_at(st.z)
        w = _aerospike_wall(spec, gas, c_star, D_t, T, h_c, st.w_hot, D)
        dQ = w.q * st.w_hot * st.ds
        Q += dQ
        push!(prof, (; z_mm = st.z, T_cool_K = T, p_Pa = p, T_wall_hot_K = w.T_wg,
                       T_wall_cold_K = w.T_wc, q_MW_m2 = w.q * 1e-6, h_g = w.h_g, σ = w.σ,
                       h_c, v_m_s = v, Re, M = gas.M, area_ratio = gas.area_ratio,
                       T_sat_K = sat === nothing ? NaN : sat.T_sat))
        h += dQ / m_ch
        p -= colebrook_friction(Re, ε / D) * coil_friction_factor(st.κ) * (st.dl / D) * 0.5 * props.ρ * v^2
        if turn !== nothing && i == turn[1]
            p -= turn[2] * 0.5 * props.ρ * v^2
        end
        p < 1.0e6 && (status = :pressure_lost; break)
    end
    T_out = NaN
    if status === :ok
        T_out = cryo_temperature(fluid, p, h)
        p -= friction(cryo_props(fluid, p, T_out), 2e-3 * last(stations).r_ch, unheated_out_m, 0.0)
    end
    _cooling_summary(fluid, status, prof, p_in, p, T_in, T_out, Q, m_ch)
end

function _cooling_summary(fluid, status, prof, p_in, p_out, T_in, T_out, Q_ch, m_ch)
    isempty(prof) && return (; fluid, status, profile = prof, T_wall_hot_max_K = NaN,
                             z_peak_mm = NaN, q_max_MW_m2 = NaN, T_wall_cold_max_K = NaN,
                             T_in_K = T_in, T_out_K = T_out, p_in_Pa = p_in, p_out_Pa = p_out,
                             dp_Pa = p_in - p_out, Q_channel_W = Q_ch, min_subcooling_K = NaN,
                             max_wall_superheat_K = NaN)
    i = argmax([s.T_wall_hot_K for s in prof])
    sub = [s.T_sat_K - s.T_cool_K for s in prof if !isnan(s.T_sat_K)]
    sup = [s.T_wall_cold_K - s.T_sat_K for s in prof if !isnan(s.T_sat_K)]
    (; fluid, status, profile = prof,
       T_wall_hot_max_K = prof[i].T_wall_hot_K, z_peak_mm = prof[i].z_mm,
       q_max_MW_m2 = maximum(s.q_MW_m2 for s in prof),
       T_wall_cold_max_K = maximum(s.T_wall_cold_K for s in prof),
       T_in_K = T_in, T_out_K = T_out, p_in_Pa = p_in, p_out_Pa = p_out, dp_Pa = p_in - p_out,
       Q_channel_W = Q_ch,
       min_subcooling_K = isempty(sub) ? NaN : minimum(sub),     # NaN: supercritical
       max_wall_superheat_K = isempty(sup) ? NaN : maximum(sup)) # > 0: nucleate boiling at wall
end

"""
    aerospike_cooling(g, spec, c_star; n_stations=240) → NamedTuple

Station-by-station march of both regenerative loops (see file header). `g` holds
the sized contour (`AerospikeSizing` or the equivalent NamedTuple). Returns `fuel`
and `ox` summaries (profiles, peak hot-wall temperature and its station, outlet
temperature and pressure, `status` ∈ `:ok`, `:boiling`, `:out_of_table`,
`:pressure_lost`) and the total heat loads `Q_fuel_W`, `Q_ox_W`.
"""
function aerospike_cooling(g, spec, c_star; n_stations::Int = 240)
    D_t = 2.0 * g.throat_gap_mm * 1e-3
    spike_mach = _aerospike_spike_mach(g, spec)

    # ── CH₄ spike loop: helical channels from the spike base to the fuel plenum ──
    z0, z1 = g.z_tip_mm, g.z_face_mm
    zs = collect(range(z0, z1; length = n_stations + 1))
    dθdz = 2π * spec.spiral_turns / (z1 - z0)
    ch_r(z) = spec.r_ch_throat_mm + (spec.r_ch_base_mm - spec.r_ch_throat_mm) *
              (1.0 - exp(-((z - g.z_throat_in_mm) / 22.0)^2))
    fuel_st = map(1:n_stations) do i
        za, zb = zs[i], zs[i + 1]; z = 0.5 * (za + zb)
        ra, rb = _aerospike_spike_r(g, za), _aerospike_spike_r(g, zb)
        r_w = 0.5 * (ra + rb)
        ds = hypot(zb - za, rb - ra) * 1e-3
        r_c = max(r_w - spec.t_hot_mm - ch_r(z), 1.0)
        dl = hypot(ds, r_c * 1e-3 * dθdz * (zb - za))
        c = 1.0 / dθdz                                   # helix lead per radian [mm]
        R_h = r_c * (1.0 + (c / r_c)^2)                  # helix radius of curvature [mm]
        (; z, r_wall = r_w, r_ch = ch_r(z), w_hot = 2π * r_w * 1e-3 / spec.n_channels,
           dl, ds, κ = curvature_ratio(2e-3 * ch_r(z), 2e-3 * R_h))
    end
    m_fuel_ch = g.m_dot_fuel_kg_s / spec.n_channels
    fuel = _march_coolant(spec, :ch4, m_fuel_ch, spec.p_fuel_cool_in_Pa, spec.T_fuel_in_K,
                          fuel_st, z -> _aerospike_gas_state(g, spec, spike_mach, z, true),
                          c_star, D_t)

    # ── LOX cowl loop: DOWN along the cowl inner wall, lip turnaround, UP ──
    zc = collect(range(z1, 0.0; length = n_stations ÷ 2 + 1))
    down = map(1:length(zc)-1) do i
        za, zb = zc[i], zc[i + 1]; z = 0.5 * (za + zb)
        ra, rb = _aerospike_cowl_in_r(g, za), _aerospike_cowl_in_r(g, zb)
        ds = hypot(zb - za, rb - ra) * 1e-3
        (; z, r_wall = 0.5 * (ra + rb), r_ch = spec.r_ch_cowl_mm,
           w_hot = 2π * 0.5 * (ra + rb) * 1e-3 / (2 * spec.n_cowl_pairs), dl = ds, ds, κ = 0.0)
    end
    cowl_st = vcat(down, reverse(down))
    m_ox_ch = g.m_dot_ox_kg_s / spec.n_cowl_pairs
    ox = _march_coolant(spec, :o2, m_ox_ch, spec.p_ox_cool_in_Pa, spec.T_ox_in_K,
                        cowl_st, z -> _aerospike_gas_state(g, spec, spike_mach, z, false),
                        c_star, D_t; unheated_in_m = 0.040, unheated_out_m = 0.040,
                        turn = (length(down), 1.5))

    (; fuel, ox, Q_fuel_W = fuel.Q_channel_W * spec.n_channels,
       Q_ox_W = ox.Q_channel_W * spec.n_cowl_pairs)
end
