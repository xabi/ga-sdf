# =============================================================================
# aerospike_cooling.jl — Station-by-station regenerative cooling of the aerospike
#
# Marches each coolant along its variable-pitch helical channels with real-fluid
# properties (cryo_props):
#   • CH₄ full-spike split-flow loop (100% of spike + truncated base cooled):
#       central core → 6 tilted 42° spokes → spike split torus at z_split (~-14 mm)
#       ├─ Upper branch (~75% ṁ_fuel): N_up variable-pitch helical channels
#       │   (z_split → sonic throat → annular chamber) → Annular Fuel Plenum.
#       └─ Lower branch (~25% ṁ_fuel): N_dn variable-pitch helical channels
#           (z_split → truncated spike tip z_tip) → Base Collection Torus →
#           Base Impingement Cavity (cools flat base!) → 6 vertical return risers
#           (inside the 6 structural ribs) → Annular Fuel Plenum.
#       The flow split fraction `split_dn` is solved by bisection so both parallel
#       branches have equal pressure drop from the split torus to the fuel plenum.
#   • LOX cowl loop : 2 radial ports → outer lip collector → N_dn short feeders and
#       tangential jets → lip distribution torus → N_cowl 1-pass variable-pitch helical UP channels
#       (tight helix at the sonic lip, near-axial in the chamber) → LOX plenum.
# At each station: full Bartz with σ, local A/A_t and Mach (Angelino Prandtl-Meyer on
# the spike, isentropic subsonic in the annular chamber, sonic at the cowl lip), 1D
# wall conduction through t_hot, Gnielinski (× Dean factor on the helix) on the
# channel wetted area π·D·dl for the hot-wall area w_hot·ds (effective pitch
# w_eff = w_hot·(ds/dl) = w_hot·cos β). Heat raises the coolant enthalpy; Colebrook
# (× Dean factor) lowers its pressure. Below the critical pressure the march stops
# where the bulk coolant reaches saturated liquid.
# The coolant acceleration lowers its static pressure, and meridional conduction in the
# hot wall smooths the narrow flux peak at the sonic throat.
# Not modelled: circumferential conduction between channels (fin effect), radiation,
# film cooling, supercritical near-wall property deterioration, and two-phase flow.
# =============================================================================

# Shared variable-pitch channel radius and helix-angle profiles (used by both the
# cooling march and the 3D SDF channel builder so physics and geometry match 1-to-1).
@inline function _aerospike_spike_split_z(g, spec)
    clamp(spec.spike_split_z_mm, g.z_tip_mm + 20.0, g.z_throat_in_mm - 5.0)
end

@inline function _aerospike_spike_throat_mid_z(g, spec)
    g.z_throat_in_mm + 0.35 * spec.r_spike_throat_fillet_mm
end

# Tabulated shape of the upper channels near the throat, nothing outside its range.
@inline function _spike_profile_at(spec, name::Symbol, z::Real)
    q = spec.spike_profile
    q === nothing && return nothing
    first(q.z_mm) <= z <= last(q.z_mm) || return nothing
    _lin(q.z_mm, getfield(q, name), Float64(z))
end

@inline function _aerospike_spike_t_hot(g, spec, z::Real)
    local_mm = _spike_profile_at(spec, :t_hot_mm, z)
    local_mm === nothing || return local_mm
    z_mid = _aerospike_spike_throat_mid_z(g, spec)
    w = exp(-((Float64(z) - z_mid) / 14.0)^2)
    spec.t_hot_mm - (spec.t_hot_mm - spec.t_hot_throat_mm) * w
end

@inline function _aerospike_spike_ch_r(g, spec, z::Real)
    local_mm = _spike_profile_at(spec, :r_ch_mm, z)
    local_mm === nothing || return local_mm
    z_mid = _aerospike_spike_throat_mid_z(g, spec)
    w = 1.0 - exp(-((z - z_mid) / 20.0)^2)
    spec.r_ch_throat_mm + (spec.r_ch_base_mm - spec.r_ch_throat_mm) * w
end

@inline function _aerospike_spike_helix_deg(g, spec, z::Real)
    local_deg = _spike_profile_at(spec, :helix_deg, z)
    local_deg === nothing || return local_deg
    z_mid = _aerospike_spike_throat_mid_z(g, spec)
    w = exp(-((z - z_mid) / 14.0)^2)
    spec.spike_helix_chamber_deg + (spec.spike_helix_throat_deg - spec.spike_helix_chamber_deg) * w
end

@inline function _aerospike_lower_ch_r(g, spec, z::Real)
    z_sp = _aerospike_spike_split_z(g, spec)
    u = clamp((z_sp - z) / max(z_sp - g.z_tip_mm, 1.0), 0.0, 1.0)
    spec.r_ch_lower_top_mm + (spec.r_ch_lower_tip_mm - spec.r_ch_lower_top_mm) * u
end

@inline function _aerospike_lower_helix_deg(g, spec, z::Real)
    z_sp = _aerospike_spike_split_z(g, spec)
    u = clamp((z_sp - z) / max(z_sp - g.z_tip_mm, 1.0), 0.0, 1.0)
    spec.spike_lower_helix_top_deg + (spec.spike_lower_helix_tip_deg - spec.spike_lower_helix_top_deg) * u
end

@inline function _aerospike_cowl_ch_r(spec, z::Real)
    w = 1.0 - exp(-(max(z, 0.0) / 18.0)^2)
    spec.r_ch_cowl_lip_mm + (spec.r_ch_cowl_mm - spec.r_ch_cowl_lip_mm) * w
end

@inline function _aerospike_cowl_helix_deg(spec, z::Real)
    w = exp(-(max(z, 0.0) / 18.0)^2)
    spec.cowl_helix_chamber_deg + (spec.cowl_helix_lip_deg - spec.cowl_helix_chamber_deg) * w
end

# Shared blunt cooled cowl-lip geometry used 1-to-1 by `aerospike_cooling`,
# `build_aerospike_engine`, and `solve_cowl_lip_2d`.
function _aerospike_lip_geom(g, spec)
    R_e       = g.R_e_mm
    r_lip_c   = R_e + 2.8
    z_lip     = -2.0
    r_tor     = 1.25
    z_bot     = -5.5
    r_jet     = spec.r_cowl_lip_jet_mm
    α_tan_deg = 25.0   # horizontal entry angle from torus tangent (cos 25° = 0.906)
    z_apex    = z_lip - r_tor / cos(deg2rad(48.0))
    (; r_lip_c, z_lip, r_tor, z_bot, r_jet, α_tan_deg, z_apex)
end

"""
    _aerospike_lip_torus_swirl(g, spec, p_in, T_in) → NamedTuple

Periodic azimuthal momentum & mass balance around the 360° cowl-lip distribution torus
fed by `spec.n_cowl_downcomers` identical horizontal tangential `-Z` teardrop ejector
nozzles (`r_jet = spec.r_cowl_lip_jet_mm`, entering at `25°` from tangent) and feeding
`spec.n_cowl_channels` helical UP channels uniformly around the ring.

Solves for the minimum circulating velocity `v_min` (worst point just upstream of each
tangential jet) so there is zero stagnation zone, and computes the ejector drop `dp_jet_Pa`
and rough/smooth convection coefficients at both `v_min` and `v_avg`.
"""
function _aerospike_lip_torus_swirl(g, spec, p_in::Real, T_in::Real)
    lg    = _aerospike_lip_geom(g, spec)
    pr    = cryo_props(:o2, p_in, T_in)
    R_tor = lg.r_lip_c * 1e-3
    r_tor = lg.r_tor * 1e-3
    D_tor = 2.0 * r_tor
    A_tor = π * r_tor^2
    n_dn  = spec.n_cowl_downcomers
    L_sec = 2π * R_tor / n_dn
    m_in  = g.m_dot_ox_kg_s / n_dn
    ε     = spec.roughness_um * 1e-6

    # Teardrop cross-section area ≈ 1.10 × π r_jet² (circle + 48° V-roof cap)
    A_jet   = 1.10 * π * (lg.r_jet * 1e-3)^2
    v_jet   = m_in / (pr.ρ * A_jet)
    dp_jet  = 0.5 * pr.ρ * v_jet^2 * 1.25   # jet dynamic head + 0.25 contraction/entry loss
    mom_in  = m_in * v_jet * cosd(lg.α_tan_deg)

    function residual(m_min::Float64)
        out_m = 0.0; drag = 0.0; ds = L_sec / 20
        for i in 1:20
            u  = (i - 0.5) / 20
            ms = m_min + (1.0 - u) * m_in
            vs = ms / (pr.ρ * A_tor)
            Re = reynolds(pr.ρ, vs, D_tor, pr.μ)
            f  = colebrook_friction(Re, ε / D_tor)
            out_m += (m_in / L_sec) * vs * ds
            drag  += (f / 8.0) * pr.ρ * vs^2 * (π * D_tor) * ds
        end
        mom_in - (out_m + drag)
    end
    m_min = 0.0
    if residual(0.0) > 0.0
        lo, hi = 0.0, 10.0 * m_in
        for _ in 1:50
            mid = 0.5 * (lo + hi)
            residual(mid) > 0.0 ? (lo = mid) : (hi = mid)
        end
        m_min = 0.5 * (lo + hi)
    end
    v_min = m_min / (pr.ρ * A_tor)
    v_max = (m_min + m_in) / (pr.ρ * A_tor)
    v_avg = 0.5 * (v_min + v_max)
    κ_tor = curvature_ratio(D_tor, 2.0 * R_tor)
    function hc_at(v::Float64)
        Re = reynolds(pr.ρ, max(v, 0.1), D_tor, pr.μ)
        h_s = gnielinski(Re, pr.Pr, pr.k, D_tor) * coil_nusselt_factor(κ_tor)
        r_enh = norris_roughness_factor(colebrook_friction(Re, ε / D_tor),
                                        colebrook_friction(Re, 0.0), pr.Pr)
        (rough = h_s * r_enh, smooth = h_s)
    end
    h_min = hc_at(v_min)
    h_avg = hc_at(v_avg)
    # Azimuthal profiles across one periodic sector [0°, 360°/n_dn] (repeated n_dn times around 360°)
    n_prof = 21
    sector_deg = 360.0 / n_dn
    θ_deg             = Vector{Float64}(undef, n_prof)
    m_profile_kg_s    = Vector{Float64}(undef, n_prof)
    v_profile_m_s     = Vector{Float64}(undef, n_prof)
    hc_rough_profile  = Vector{Float64}(undef, n_prof)
    hc_smooth_profile = Vector{Float64}(undef, n_prof)
    for k in 1:n_prof
        u = (k - 1) / (n_prof - 1)
        θ_deg[k]          = u * sector_deg
        ms                = m_min + (1.0 - u) * m_in
        vs                = ms / (pr.ρ * A_tor)
        hk                = hc_at(vs)
        m_profile_kg_s[k]    = ms
        v_profile_m_s[k]     = vs
        hc_rough_profile[k]  = hk.rough
        hc_smooth_profile[k] = hk.smooth
    end
    (; v_jet_m_s = v_jet, dp_jet_Pa = dp_jet,
       v_min_m_s = v_min, v_avg_m_s = v_avg, v_max_m_s = v_max,
       m_min_kg_s = m_min, m_max_kg_s = m_min + m_in,
       h_c_min_rough = h_min.rough, h_c_min_smooth = h_min.smooth,
       h_c_avg_rough = h_avg.rough, h_c_avg_smooth = h_avg.smooth,
       sector_deg, θ_deg, m_profile_kg_s, v_profile_m_s,
       hc_rough_profile, hc_smooth_profile)
end

# Mach number along the Angelino spike surface (supersonic, z ≤ z_throat_in).
# Aligns the Angelino Mach curve with the axial shift of `g.spike_zs` (when a C¹
# throat fillet is inscribed and axially recalibrated) so M(z_throat_in) = 1.0001.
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
    # Shift Angelino Z-coordinates by the exact axial shift applied to `g.spike_zs`
    # and anchor M = 1.0 at `g.z_throat_in_mm` (the audited sonic point on the throat arc).
    dz_sh = g.spike_zs[end] - zs[end]
    zs = zs .+ dz_sh
    z_th = g.z_throat_in_mm
    z -> z >= z_th ? 1.0001 : _lin(zs, Ms, clamp(z, first(zs), last(zs)))
end

# Subsonic (A/A_t) seen by each wall upstream of the sonic line: conical area of the
# shortest segment to the facing wall, as in `_aerospike_min_throat_area`. It tends to 1
# at the throat, where the radial annulus at constant z would jump to ≈ 2.
function _aerospike_subsonic_area(g, on_spike::Bool; n::Int = 400)
    z0 = on_spike ? g.z_throat_in_mm : 0.0
    z_facing = collect(range(on_spike ? 0.0 : g.z_throat_in_mm, g.z_face_mm; length = 4n))
    own    = on_spike ? _aerospike_spike_r   : _aerospike_cowl_in_r
    facing = on_spike ? _aerospike_cowl_in_r : _aerospike_spike_r
    r_facing = [facing(g, z) for z in z_facing]
    zs = z0 .+ (g.z_face_mm - z0) .* range(0.0, 1.0; length = n) .^ 2   # denser at the throat
    AR = map(zs) do z
        r = own(g, z)
        d, k = findmin(hypot.(z_facing .- z, r_facing .- r))
        max(π * (r + r_facing[k]) * d / g.A_throat_mm2, 1.0)
    end
    z -> _lin(zs, AR, clamp(z, first(zs), last(zs)))
end

# Local (A/A_t, M) of the hot gas next to a wall station. `subsonic_area` comes from
# `_aerospike_subsonic_area` for the same wall.
function _aerospike_gas_state(g, spec, spike_mach, subsonic_area, z, on_spike::Bool)
    if on_spike && z <= g.z_throat_in_mm
        M = spike_mach(z)
        return (area_ratio = area_mach_ratio(M, spec.γ_gas), M = M)
    end
    AR = subsonic_area(z)
    (area_ratio = AR, M = AR ≈ 1.0 ? 1.0 : mach_from_area_ratio(AR, spec.γ_gas; supersonic = false))
end

# Hot-gas film of the station march and of every aerospike solver: Bartz with the spec's
# `hot_gas_factor` on `h_g` alone (the bell nozzle shares the march and has no such factor).
# Plume and rim fractions multiply the result; never scale a marched `h_g` again.
_hot_gas_factor(p::AerospikeSpec) = p.hot_gas_factor
_hot_gas_factor(_) = 1.0

function _bartz_film(p, D_t, c_star, gas, T_wall_K)
    b = bartz_htc_local(p.p_c_Pa, D_t, c_star, p.mu_g, p.cp_g, p.Pr_g, p.T_c_K, p.γ_gas;
                        area_ratio = gas.area_ratio, M = gas.M, T_wall_K)
    (h_g = _hot_gas_factor(p) * b.h_g, T_aw = b.T_aw, σ = b.σ)
end

# Wall balance at one station: iterate T_wg (for Bartz σ) and, when `supercritical_film`
# is true, T_wc (for the Jackson-Hall supercritical film factor `(ρ_w/ρ_b)^0.3 (c̄_p/c_pb)^n`).
# `w_eff` is the hot-wall area per unit channel length: `w_hot * (ds / dl) = w_hot * cos(β)`.
function _aerospike_wall(spec, gas, c_star, D_t, T_cool, h_c_base, w_eff, D_ch;
                         t_hot_mm::Real = spec.t_hot_mm,
                         fluid::Union{Nothing,Symbol} = nothing,
                         p_Pa::Real = NaN,
                         film_model::Symbol = :none)
    T_wg = 0.5 * (spec.T_c_K + T_cool) * 0.3
    T_wc = T_cool + 200.0
    local h_g, T_aw, σ, q
    h_c = h_c_base
    jh_fac = 1.0
    clamped = false
    for _ in 1:60
        (h_g, T_aw, σ) = _bartz_film(spec, D_t, c_star, gas, T_wg)
        if film_model !== :none && fluid !== nothing && !isnan(p_Pa)
            jh = jackson_hall_factor(fluid, p_Pa, T_cool, T_wc; variant = film_model)
            jh_fac = jh.factor
            clamped = jh.clamped
            h_c = h_c_base * jh_fac
        end
        R = 1.0 / h_g + Float64(t_hot_mm) * 1e-3 / spec.λ_wall_W_mK + w_eff / (h_c * π * D_ch)
        q = (T_aw - T_cool) / R
        T_wg_new = T_aw - q / h_g
        T_wc_new = T_cool + q * w_eff / (h_c * π * D_ch)
        if abs(T_wg_new - T_wg) < 1e-3 && abs(T_wc_new - T_wc) < 1e-3
            T_wg, T_wc = T_wg_new, T_wc_new
            break
        end
        T_wg = 0.5 * (T_wg + T_wg_new)
        T_wc = 0.5 * (T_wc + T_wc_new)
    end
    (; q, T_wg, T_wc, h_g, T_aw, σ, h_c, jh_factor = jh_fac, film_clamped = clamped)
end

# Meridional conduction in the hot wall. The march balances each station alone, so a flux
# peak narrower than √(λt/h) ≈ 2 mm is overestimated. Solve λ t T'' + U_g (T_aw − T)
# − U_c (T − T_cool) = 0 at mid-wall (adiabatic ends) with the marched coolant state and
# film coefficients. Only the `t_hot` liner conducts: ribs and body are ignored.
function _smooth_hot_wall(spec, prof, stations)
    n = length(prof)
    n < 3 && return prof
    λ = spec.λ_wall_W_mK
    ts = [get(stations[i], :t_hot_mm, spec.t_hot_mm) * 1e-3 for i in 1:n]
    ds = [stations[i].ds for i in 1:n]
    link = [λ * 0.5 * (ts[i] + ts[i + 1]) / (0.5 * (ds[i] + ds[i + 1])) for i in 1:n-1]
    U_g = [1.0 / (1.0 / prof[i].h_g + 0.5 * ts[i] / λ) for i in 1:n]
    U_c = [1.0 / (0.5 * ts[i] / λ + (prof[i].T_wall_cold_K - prof[i].T_cool_K) / (prof[i].q_MW_m2 * 1e6)) for i in 1:n]
    diag = [(U_g[i] + U_c[i]) * ds[i] + (i > 1 ? link[i - 1] : 0.0) + (i < n ? link[i] : 0.0) for i in 1:n]
    rhs  = [(U_g[i] * prof[i].T_aw_K + U_c[i] * prof[i].T_cool_K) * ds[i] for i in 1:n]
    T = SymTridiagonal(diag, -link) \ rhs
    map(1:n) do i
        q = U_g[i] * (prof[i].T_aw_K - T[i])
        merge(prof[i], (; T_wall_hot_K = prof[i].T_aw_K - q / prof[i].h_g,
                          T_wall_cold_K = T[i] - 0.5 * ts[i] / λ * U_c[i] * (T[i] - prof[i].T_cool_K),
                          q_MW_m2 = q * 1e-6))
    end
end

# Unheated feeder / downcomer / return-riser friction + minor loss (K) at constant state.
function _feeder_dp(spec, fluid::Symbol, m_duct, p_in, T_in, D_m, L_m, K_minor)
    ε = spec.roughness_um * 1e-6
    props = cryo_props(fluid, p_in, T_in)
    v = m_duct / (props.ρ * π * D_m^2 / 4)
    Re = reynolds(props.ρ, v, D_m, props.μ)
    (colebrook_friction(Re, ε / D_m) * (L_m / D_m) + K_minor) * 0.5 * props.ρ * v^2
end

"""
    _march_coolant(spec, fluid, m_ch, p_in, T_in, stations, gas_at, c_star, D_t;
                   dp_inlet_Pa=0.0, unheated_in_m=0.0, unheated_out_m=0.0, turn=nothing,
                   K_in=0.0)

March one channel. `stations` is a vector of `(z, r_wall, r_ch, w_hot, dl, ds, κ)` in
flow order (mm, except `dl`, `ds` in m); `dp_inlet_Pa` accounts for an upstream
cold feeder/downcomer drop, and `turn = (index, K)` adds a local loss. The static-pressure
change `(ṁ/A)·Δv` of the expanding, accelerating coolant is included. `K_in` scales the
dynamic head at the first station: 1 for the acceleration from a manifold at rest, plus
the entrance loss coefficient. The exit dynamic head is not recovered. `heat_scale`
multiplies the heat entering the coolant (3D share of the hot-wall heat).
`allow_gas` lets a coolant that crosses the critical pressure already hotter than the
vapour line go on as a gas; without it any subcritical state above the liquid line stops.
"""
function _march_coolant(spec, fluid::Symbol, m_ch, p_in, T_in, stations, gas_at, c_star, D_t;
                        dp_inlet_Pa = 0.0, unheated_in_m = 0.0, unheated_out_m = 0.0, turn = nothing,
                        K_in = 0.0, film_model::Symbol = :none, rough_htc::Bool = false,
                        heat_scale = 1.0, allow_gas::Bool = false)
    ε = spec.roughness_um * 1e-6
    p = p_in - dp_inlet_Pa
    h = cryo_props(fluid, p, T_in).h
    friction(props, D, len, κ) = begin
        v  = m_ch / (props.ρ * π * D^2 / 4)
        Re = reynolds(props.ρ, v, D, props.μ)
        colebrook_friction(Re, ε / D) * coil_friction_factor(κ) * (len / D) * 0.5 * props.ρ * v^2
    end
    D0 = 2e-3 * first(stations).r_ch
    v0 = m_ch / (cryo_props(fluid, p, T_in).ρ * π * D0^2 / 4)
    p -= K_in * 0.5 * m_ch / (π * D0^2 / 4) * v0
    unheated_in_m > 0 && (p -= friction(cryo_props(fluid, p, T_in), D0, unheated_in_m, 0.0))
    prof = NamedTuple[]
    status = :ok
    Q = 0.0
    is_gas(sat, h, p) = allow_gas && h >= cryo_props(fluid, p, sat.T_sat + 1e-6).h
    v_prev = NaN
    for (i, st) in enumerate(stations)
        sat = cryo_saturation(fluid, p)
        if sat !== nothing && h >= sat.h_liq && !is_gas(sat, h, p)
            status = :boiling; break
        end
        T = try
            cryo_temperature(fluid, p, h; vapour = allow_gas)
        catch err
            err isa DomainError || rethrow()
            status = :out_of_table; break
        end
        props = cryo_props(fluid, p, T)
        D = 2e-3 * st.r_ch
        v = m_ch / (props.ρ * π * D^2 / 4)
        i > 1 && (p -= m_ch / (π * D^2 / 4) * (v - v_prev))
        v_prev = v
        Re = reynolds(props.ρ, v, D, props.μ)
        f_r = colebrook_friction(Re, ε / D)
        r_enh = rough_htc ? norris_roughness_factor(f_r, colebrook_friction(Re, 0.0), props.Pr) : 1.0
        h_c_base = gnielinski(Re, props.Pr, props.k, D) * coil_nusselt_factor(st.κ) * r_enh
        gas = gas_at(st.z)
        t_hot_st = get(st, :t_hot_mm, spec.t_hot_mm)
        w = _aerospike_wall(spec, gas, c_star, D_t, T, h_c_base, st.w_hot * (st.ds / st.dl), D;
                            t_hot_mm = t_hot_st, fluid, p_Pa = p, film_model)
        dQ = heat_scale * w.q * st.w_hot * st.ds
        Q += dQ
        push!(prof, (; z_mm = st.z, T_cool_K = T, p_Pa = p, T_wall_hot_K = w.T_wg,
                       T_wall_cold_K = w.T_wc, q_MW_m2 = w.q * 1e-6, h_g = w.h_g, T_aw_K = w.T_aw, σ = w.σ,
                       h_c = w.h_c, jh_factor = w.jh_factor, rough_factor = r_enh, film_clamped = w.film_clamped,
                       v_m_s = v, Re, M = gas.M, area_ratio = gas.area_ratio,
                       T_sat_K = sat === nothing ? NaN : sat.T_sat))
        h += dQ / m_ch
        p -= f_r * coil_friction_factor(st.κ) * (st.dl / D) * 0.5 * props.ρ * v^2
        if turn !== nothing && i == turn[1]
            p -= turn[2] * 0.5 * props.ρ * v^2
        end
        p < 1.0e6 && (status = :pressure_lost; break)
    end
    T_out = NaN
    if status === :ok
        sat_end = cryo_saturation(fluid, p)
        if sat_end !== nothing && h >= sat_end.h_liq && !is_gas(sat_end, h, p)
            status = :boiling
        else
            T_out = try
                cryo_temperature(fluid, p, h; vapour = allow_gas)
            catch err
                err isa DomainError || rethrow()
                status = :out_of_table
                NaN
            end
        end
        if status === :ok && unheated_out_m > 0
            p -= friction(cryo_props(fluid, p, T_out), 2e-3 * last(stations).r_ch, unheated_out_m, 0.0)
        end
    end
    _cooling_summary(fluid, status, _smooth_hot_wall(spec, prof, stations), p_in, p, T_in, T_out, Q, m_ch)
end

function _cooling_summary(fluid, status, prof, p_in, p_out, T_in, T_out, Q_ch, m_ch)
    isempty(prof) && return (; fluid, status, profile = prof, T_wall_hot_max_K = NaN,
                             z_peak_mm = NaN, q_max_MW_m2 = NaN, T_wall_cold_max_K = NaN,
                             T_in_K = T_in, T_out_K = T_out, p_in_Pa = p_in, p_out_Pa = p_out,
                             dp_Pa = p_in - p_out, Q_channel_W = Q_ch, min_subcooling_K = NaN,
                             max_wall_superheat_K = NaN, film_clamped_stations = 0)
    i = argmax([s.T_wall_hot_K for s in prof])
    sub = [s.T_sat_K - s.T_cool_K for s in prof if !isnan(s.T_sat_K)]
    sup = [s.T_wall_cold_K - s.T_sat_K for s in prof if !isnan(s.T_sat_K)]
    n_clamped = count(s -> get(s, :film_clamped, false), prof)
    (; fluid, status, profile = prof,
       T_wall_hot_max_K = prof[i].T_wall_hot_K, z_peak_mm = prof[i].z_mm,
       q_max_MW_m2 = maximum(s.q_MW_m2 for s in prof),
       T_wall_cold_max_K = maximum(s.T_wall_cold_K for s in prof),
       T_in_K = T_in, T_out_K = T_out, p_in_Pa = p_in, p_out_Pa = p_out, dp_Pa = p_in - p_out,
       Q_channel_W = Q_ch,
       min_subcooling_K = isempty(sub) ? NaN : minimum(sub),     # NaN: supercritical
       max_wall_superheat_K = isempty(sup) ? NaN : maximum(sup), # > 0: nucleate boiling at wall
       film_clamped_stations = n_clamped)
end

# LOX jacket of the cowl. The 1D sizing uses the lip heat of the spec; the 3D map passes
# the torus temperature reached after the heat they really pick up.
function _aerospike_lox_loop(g, spec, c_star; T_torus_K::Real = spec.T_ox_in_K,
                             T_jacket_K::Real = T_torus_K, heat_scale::Real = 1.0,
                             allow_gas::Bool = false, n_stations::Int = 960, film_model::Symbol = :fixed_n,
                             rough_htc::Bool = true)
    # ── LOX cowl loop: ±Y ports → lip collector → feeders and jets → lip torus → 1-pass variable-pitch helical UP ──
    zc = collect(range(0.0, g.z_face_mm; length = n_stations + 1))
    cowl_st = map(1:n_stations) do i
        za, zb = zc[i], zc[i + 1]; z = 0.5 * (za + zb)
        ra, rb = _aerospike_cowl_in_r(g, za), _aerospike_cowl_in_r(g, zb)
        r_w = 0.5 * (ra + rb)
        ds = hypot(zb - za, rb - ra) * 1e-3
        r_ch = _aerospike_cowl_ch_r(spec, z)
        β = _aerospike_cowl_helix_deg(spec, z)
        r_c = r_w + spec.t_hot_mm + r_ch
        dl = ds * hypot(1.0, tand(β))
        κ = β == 0.0 ? 0.0 : curvature_ratio(2e-3 * r_ch, 2e-3 * (r_c / sind(β)^2))
        (; z, r_wall = r_w, r_ch, w_hot = 2π * r_w * 1e-3 / spec.n_cowl_channels, dl, ds, κ)
    end
    # The collector flow falls to zero half-way between the ports: friction of L/3 at full
    # flow. The jet head itself is in `lip_swirl.dp_jet_Pa`; its bore friction is here.
    cg = _aerospike_lip_collector_geom(g, spec)
    m_port, m_jet = g.m_dot_ox_kg_s / cg.n_ports, g.m_dot_ox_kg_s / spec.n_cowl_downcomers
    feed_dp(m, r_mm, L_mm, K) = _feeder_dp(spec, :o2, m, spec.p_ox_cool_in_Pa, T_torus_K,
                                           2e-3r_mm, 1e-3L_mm, K)
    dp_ox_dn = feed_dp(m_port, cg.r_port, cg.y_port - cg.R_col, 1.5) +
               feed_dp(0.5m_port, cg.r_col, cg.L_quadrant / 3, 0.0) +
               feed_dp(m_jet, cg.r_feed, cg.L_feed, 1.5) +
               feed_dp(m_jet, cg.r_jet, cg.s_jet_free, 0.0)
    p_before_jet = max(spec.p_ox_cool_in_Pa - dp_ox_dn, 1.5e6)
    lip_swirl = _aerospike_lip_torus_swirl(g, spec, p_before_jet, T_torus_K)
    m_ox_ch = g.m_dot_ox_kg_s / spec.n_cowl_channels
    spike_mach = _aerospike_spike_mach(g, spec)
    area_cw = _aerospike_subsonic_area(g, false)
    ox = _march_coolant(spec, :o2, m_ox_ch, spec.p_ox_cool_in_Pa, T_jacket_K,
                        cowl_st, z -> _aerospike_gas_state(g, spec, spike_mach, area_cw, z, false),
                        c_star, 2.0 * g.throat_gap_mm * 1e-3; dp_inlet_Pa = dp_ox_dn + lip_swirl.dp_jet_Pa,
                        unheated_out_m = 0.055, K_in = 1.5,
                        film_model, rough_htc, heat_scale, allow_gas)
    (; ox, lip_swirl, p_jacket_in_Pa = spec.p_ox_cool_in_Pa - dp_ox_dn - lip_swirl.dp_jet_Pa)
end

"""
    aerospike_cooling(g, spec, c_star; n_stations=960) → NamedTuple

Station-by-station march of both variable-pitch helical regenerative loops (see file
header). On the CH₄ spike loop, solves the parallel flow split `fuel_split_dn` between
the upper throat/chamber branch (`fuel_up`, `z_split → z_face`) and the lower spike
branch (`fuel_down`, `z_split → z_tip` + base impingement + 6 return risers) so both
branches match pressure drop into the Annular Fuel Plenum.

Returns `fuel` (merged spike envelope), `fuel_up`, `fuel_down`, `fuel_split_dn`, `ox`,
and total heat loads `Q_fuel_W`, `Q_fuel_up_W`, `Q_fuel_down_W`, `Q_ox_W`.
"""
function aerospike_cooling(g, spec, c_star; n_stations::Int = 960,
                           film_model::Symbol = :fixed_n, rough_htc::Bool = true)
    D_t = 2.0 * g.throat_gap_mm * 1e-3
    spike_mach = _aerospike_spike_mach(g, spec)
    area_sp = _aerospike_subsonic_area(g, true)
    gas_sp = z -> _aerospike_gas_state(g, spec, spike_mach, area_sp, z, true)

    # ── CH₄ full-spike split-flow loop: 6 spokes → split torus (z_split) → UP + DOWN ──
    z_sp = _aerospike_spike_split_z(g, spec)
    z1   = g.z_face_mm

    # Upper branch stations: z_split → z_face (N_channels), using exact local t_hot(z)
    zs_up = collect(range(z_sp, z1; length = n_stations + 1))
    up_st = map(1:n_stations) do i
        za, zb = zs_up[i], zs_up[i + 1]; z = 0.5 * (za + zb)
        ra, rb = _aerospike_spike_r(g, za), _aerospike_spike_r(g, zb)
        r_w = 0.5 * (ra + rb)
        ds = hypot(zb - za, rb - ra) * 1e-3
        r_ch = _aerospike_spike_ch_r(g, spec, z)
        β = _aerospike_spike_helix_deg(g, spec, z)
        t_h = _aerospike_spike_t_hot(g, spec, z)
        r_c = max(r_w - t_h - r_ch, 1.0)
        dl = ds * hypot(1.0, tand(β))
        κ = β == 0.0 ? 0.0 : curvature_ratio(2e-3 * r_ch, 2e-3 * (r_c / sind(β)^2))
        (; z, r_wall = r_w, r_ch, t_hot_mm = t_h, w_hot = 2π * r_w * 1e-3 / spec.n_channels, dl, ds, κ)
    end

    # Lower branch stations: z_split → z_tip (N_lower_channels, cools 100% of lower spike!)
    n_dn_st = max(div(n_stations * 2, 3), 80)
    zs_dn = collect(range(z_sp, g.z_tip_mm; length = n_dn_st + 1))
    dn_st = map(1:n_dn_st) do i
        za, zb = zs_dn[i], zs_dn[i + 1]; z = 0.5 * (za + zb)
        ra, rb = _aerospike_spike_r(g, za), _aerospike_spike_r(g, zb)
        r_w = 0.5 * (ra + rb)
        ds = hypot(zb - za, rb - ra) * 1e-3
        r_ch = _aerospike_lower_ch_r(g, spec, z)
        β = _aerospike_lower_helix_deg(g, spec, z)
        r_c = max(r_w - spec.t_hot_mm - r_ch, 1.0)
        dl = ds * hypot(1.0, tand(β))
        κ = β == 0.0 ? 0.0 : curvature_ratio(2e-3 * r_ch, 2e-3 * (r_c / sind(β)^2))
        (; z, r_wall = r_w, r_ch, w_hot = 2π * r_w * 1e-3 / spec.n_lower_channels, dl, ds, κ)
    end

    # Cold feeder loss through 6 tilted radial spokes (r = 2.4 mm, L ≈ 60 mm) + turn (K = 1.5)
    dp_fuel_feed = _feeder_dp(spec, :ch4, g.m_dot_fuel_kg_s / 6.0,
                              spec.p_fuel_cool_in_Pa, spec.T_fuel_in_K, 4.8e-3, 0.060, 1.5)
    p_split = spec.p_fuel_cool_in_Pa - dp_fuel_feed
    L_ret_m = (g.z_face_mm - g.z_tip_mm + 15.0) * 1e-3  # 6 return risers from base cavity → fuel plenum

    function eval_split(f_dn::Float64)
        m_up_ch = g.m_dot_fuel_kg_s * (1.0 - f_dn) / spec.n_channels
        m_dn_ch = g.m_dot_fuel_kg_s * f_dn / spec.n_lower_channels
        fu = _march_coolant(spec, :ch4, m_up_ch, p_split, spec.T_fuel_in_K,
                            up_st, gas_sp, c_star, D_t; unheated_out_m = 0.015, K_in = 1.5,
                            film_model, rough_htc)
        fl = _march_coolant(spec, :ch4, m_dn_ch, p_split, spec.T_fuel_in_K,
                            dn_st, gas_sp, c_star, D_t; K_in = 1.5, film_model, rough_htc)
        dp_ret = if fl.status === :ok && fl.p_out_Pa >= 1.0e6
            _feeder_dp(spec, :ch4, g.m_dot_fuel_kg_s * f_dn / 6.0,
                       fl.p_out_Pa, fl.T_out_K, 3.8e-3, L_ret_m, 2.0)
        else
            0.0
        end
        (fu, fl, dp_ret)
    end

    # Kirchhoff hydraulic balance: bisect f_dn ∈ [0.05, 0.65] so ΔP_dn + ΔP_ret == ΔP_up
    lo, hi = 0.05, 0.65
    for _ in 1:22
        mid = 0.5 * (lo + hi)
        fu, fl, dp_ret = eval_split(mid)
        if fl.status === :out_of_table
            lo = mid          # lower branch needs more flow to stay within table
        elseif fl.status !== :ok || (fl.dp_Pa + dp_ret) > fu.dp_Pa
            hi = mid
        else
            lo = mid
        end
    end
    fuel_split_dn = 0.5 * (lo + hi)
    fu, fl_raw, dp_ret = eval_split(fuel_split_dn)

    # Account for upstream spoke drop & return-riser drop in per-branch summaries
    fuel_up = merge(fu, (; p_in_Pa = spec.p_fuel_cool_in_Pa,
                           dp_Pa = spec.p_fuel_cool_in_Pa - fu.p_out_Pa))
    p_dn_out = fl_raw.p_out_Pa - dp_ret
    fuel_down = merge(fl_raw, (; p_in_Pa = spec.p_fuel_cool_in_Pa,
                                 p_out_Pa = p_dn_out,
                                 dp_Pa = spec.p_fuel_cool_in_Pa - p_dn_out))
    fuel_split_dp_rel = abs(fuel_up.dp_Pa - fuel_down.dp_Pa) /
                        max(abs(fuel_up.dp_Pa), abs(fuel_down.dp_Pa), 1.0)

    # Merged full-spike CH₄ summary (worst status, hottest wall, mixed outlet enthalpy/T)
    fuel_status = if fuel_up.status === :ok && fuel_down.status === :ok
        :ok
    elseif fuel_up.status === :boiling || fuel_down.status === :boiling
        :boiling
    elseif fuel_up.status === :pressure_lost || fuel_down.status === :pressure_lost
        :pressure_lost
    else
        fuel_up.status !== :ok ? fuel_up.status : fuel_down.status
    end
    p_fuel_out = min(fuel_up.p_out_Pa, fuel_down.p_out_Pa)
    Q_fuel_up_W   = fuel_up.Q_channel_W * spec.n_channels
    Q_fuel_down_W = fuel_down.Q_channel_W * spec.n_lower_channels
    Q_fuel_W      = Q_fuel_up_W + Q_fuel_down_W

    # Mixed plenum CH₄ outlet temperature by enthalpy conservation
    T_fuel_out = if fuel_status === :ok && p_fuel_out >= 1.0e6
        h_mix = (1.0 - fuel_split_dn) * cryo_props(:ch4, fuel_up.p_out_Pa, fuel_up.T_out_K).h +
                fuel_split_dn         * cryo_props(:ch4, fl_raw.p_out_Pa,  fl_raw.T_out_K).h
        try
            cryo_temperature(:ch4, p_fuel_out, h_mix)
        catch err
            err isa DomainError || rethrow()
            NaN
        end
    else
        NaN
    end

    # Full-spike axial profile sorted ascending from z_tip → z_face
    full_prof = vcat(reverse(fuel_down.profile), fuel_up.profile)
    fuel = _cooling_summary(:ch4, fuel_status, full_prof,
                            spec.p_fuel_cool_in_Pa, p_fuel_out,
                            spec.T_fuel_in_K, T_fuel_out,
                            Q_fuel_W / spec.n_channels, g.m_dot_fuel_kg_s / spec.n_channels)

    # The LOX reaches the channels already warmed by the lip feed and the torus.
    h_ox = cryo_props(:o2, spec.p_ox_cool_in_Pa, spec.T_ox_in_K).h + spec.Q_ox_feed_W / g.m_dot_ox_kg_s
    T_ox_torus_K = cryo_temperature(:o2, spec.p_ox_cool_in_Pa, h_ox)
    lox_loop(T_jacket_K) = _aerospike_lox_loop(g, spec, c_star; T_torus_K = T_ox_torus_K, T_jacket_K,
                                               n_stations, film_model, rough_htc)
    p_jacket = lox_loop(T_ox_torus_K).p_jacket_in_Pa
    T_ox_jacket_K = cryo_temperature(:o2, p_jacket, h_ox + spec.Q_ox_torus_W / g.m_dot_ox_kg_s)
    (; ox, lip_swirl) = lox_loop(T_ox_jacket_K)

    (; fuel, fuel_up, fuel_down, fuel_split_dn, fuel_split_dp_rel, ox, lip_swirl,
       T_ox_torus_K, T_ox_jacket_K,
       Q_fuel_W, Q_fuel_up_W, Q_fuel_down_W,
       Q_ox_W = ox.Q_channel_W * spec.n_cowl_channels)
end
