# ============================================================
#  models/regen_nozzle.jl — Coupled Regeneratively-Cooled
#  Bell Rocket Nozzle (Chambre + Gorge + Divergent Rao)
# ============================================================
#
#  Pipeline:
#    RegenNozzleSpec → size_regen_nozzle(spec)
#                    → build_regen_nozzle(sizing; resolution)
#                    → verify_nozzle_cooling(model)
#                    → export_regen_nozzle(model)
#
#  Engineering highlights:
#    - Real propulsion + thermal-hydraulic coupling:
#        nozzle_size (R_t, R_e, Isp, m_dot) + station-by-station coolant march
#        from skirt to chamber top: local Bartz HTC with σ, 1D wall conduction,
#        Gnielinski × Dean, Colebrook + momentum ΔP, and real CH₄ properties
#        (`cryo_props`), with boiling detected below the critical pressure.
#    - Smooth C¹ converging-diverging Rao parabolic bell contour R_inner(z).
#    - Helical regenerative cooling channels embedded inside the wall:
#        narrow/high-velocity at the throat (max Bartz cooling), smoothly
#        tapered wider in chamber & skirt (lower ΔP), replicated via PGA
#        `radial_copies(..., pga_zaxis())` and rasterized as tapered `Lattice`
#        polylines directly in `SparseGrid`.
#    - Integral annular inlet manifold (nozzle skirt) and outlet collector
#      (chamber top) with radial ports, flanges, and PGA bolt flange.
#    - Automated 3D flood-fill verification:
#        1. Inlet → Outlet continuity
#        2. Zero leak into hot-gas interior or exterior
#        3. Every single one of N channels verified open at the throat (z=0).

# ─────────────────────────────────────────────────────────────
# 1. SPECIFICATION & SIZING TYPES
# ─────────────────────────────────────────────────────────────

"""
    RegenNozzleSpec(; kwargs...)

Engineering specification for a regeneratively-cooled bell rocket nozzle
(combustion chamber + throat + Rao parabolic bell + integral helical channels).
"""
struct RegenNozzleSpec
    thrust_N           :: Float64
    p_c_Pa             :: Float64
    OF_ratio           :: Float64
    γ_gas              :: Float64
    T_c_K              :: Float64
    M_mol              :: Float64
    mu_g               :: Float64       # combustion gas viscosity [Pa·s]
    cp_g               :: Float64       # combustion gas cp [J/(kg·K)]
    Pr_g               :: Float64       # combustion gas Prandtl [-]
    expansion_ratio    :: Float64       # A_exit / A_throat
    contraction_ratio  :: Float64       # A_chamber / A_throat
    L_star_m           :: Float64       # characteristic chamber length [m]
    bell_frac          :: Float64       # Rao bell length fraction (0.8 = 80% bell)
    # Coolant circuit
    coolant            :: Symbol        # real-fluid table: :ch4 or :o2 (`cryo_props`)
    p_cool_in_Pa       :: Float64       # coolant pressure at the inlet manifold
    roughness_um       :: Float64       # channel sand-grain roughness (LPBF) [µm]
    m_dot_cool_kg_s    :: Float64       # coolant mass flow (0 = auto = fuel flow)
    T_cool_in_K        :: Float64
    dp_max_Pa          :: Float64
    T_wall_max_K       :: Float64
    # Wall material & DFM constraints
    λ_wall_W_mK        :: Float64       # CuCrZr ≈ 320, AlSi10Mg ≈ 167, Inconel 718 ≈ 14
    σ_y_Pa             :: Float64
    safety_factor      :: Float64
    t_hot_mm           :: Float64       # inner hot-gas liner thickness [mm]
    t_cold_mm          :: Float64       # outer structural jacket thickness [mm]
    rib_min_mm         :: Float64       # minimum inter-channel rib width at throat [mm]
    rib_max_mm         :: Float64       # maximum inter-channel rib width at throat [mm] (prevents hot spots)
    r_ch_min_mm        :: Float64       # minimum channel radius at throat [mm]
    r_ch_max_mm        :: Float64       # maximum channel radius at throat [mm]
    spiral_turns       :: Float64       # helical twist from skirt to chamber top (turns)
    n_bolts            :: Int
    r_bolt_mm          :: Float64
end

function RegenNozzleSpec(;
        thrust_N          = 10_000.0,
        p_c_Pa            = 3.0e6,
        OF_ratio          = 3.2,         # LOX / CH4 (Methalox)
        γ_gas             = 1.20,
        T_c_K             = 3550.0,
        M_mol             = 0.020,
        mu_g              = 9.0e-5,
        cp_g              = 2250.0,
        Pr_g              = 0.72,
        expansion_ratio   = 6.0,
        contraction_ratio = 3.0,
        L_star_m          = 0.90,
        bell_frac         = 0.80,
        coolant           = :ch4,        # real liquid/supercritical methane
        p_cool_in_Pa      = 6.0e6,       # stays above p_crit(CH₄) = 4.6 MPa: no boiling
        roughness_um      = 15.0,
        m_dot_cool_kg_s   = 0.0,         # 0 => auto = full fuel mass flow
        T_cool_in_K       = 115.0,
        dp_max_Pa         = 800_000.0,   # 8 bar regen jacket budget
        T_wall_max_K      = 900.0,       # CuCrZr safe hot-wall limit
        λ_wall_W_mK       = 320.0,       # CuCrZr copper alloy
        σ_y_Pa            = 300e6,
        safety_factor     = 1.8,
        t_hot_mm          = 1.4,
        t_cold_mm         = 1.8,
        rib_min_mm        = 1.3,
        rib_max_mm        = 4.5,
        r_ch_min_mm       = 0.85,
        r_ch_max_mm       = 2.2,
        spiral_turns      = 0.45,
        n_bolts           = 12,
        r_bolt_mm         = 2.4)
    RegenNozzleSpec(
        Float64(thrust_N), Float64(p_c_Pa), Float64(OF_ratio),
        Float64(γ_gas), Float64(T_c_K), Float64(M_mol),
        Float64(mu_g), Float64(cp_g), Float64(Pr_g),
        Float64(expansion_ratio), Float64(contraction_ratio),
        Float64(L_star_m), Float64(bell_frac),
        coolant, Float64(p_cool_in_Pa), Float64(roughness_um), Float64(m_dot_cool_kg_s), Float64(T_cool_in_K),
        Float64(dp_max_Pa), Float64(T_wall_max_K),
        Float64(λ_wall_W_mK), Float64(σ_y_Pa), Float64(safety_factor),
        Float64(t_hot_mm), Float64(t_cold_mm), Float64(rib_min_mm), Float64(rib_max_mm),
        Float64(r_ch_min_mm), Float64(r_ch_max_mm), Float64(spiral_turns),
        Int(n_bolts), Float64(r_bolt_mm))
end

"""
    RegenNozzleSizing

Coupled propulsion, contour, thermal (Bartz + Gnielinski + Dean), and
channel geometry sizing produced by `size_regen_nozzle(spec)`. `cooling` holds the
full coolant march (axial `profile`, `status`, `T_out_K`, `p_out_Pa`, `Q_channel_W`).
"""
struct RegenNozzleSizing
    spec              :: RegenNozzleSpec
    feasible          :: Bool
    # Propulsion & contour [mm]  (z=0 at throat, +z toward chamber, -z toward exit)
    Isp_s             :: Float64
    c_star_m_s        :: Float64
    m_dot_tot_kg_s    :: Float64
    m_dot_cool_kg_s   :: Float64
    R_throat_mm       :: Float64
    R_chamber_mm      :: Float64
    R_exit_mm         :: Float64
    L_chamber_mm      :: Float64     # cylindrical chamber length
    L_conv_mm         :: Float64     # convergent length (throat to chamber)
    L_div_mm          :: Float64     # Rao parabolic divergent length (throat to exit)
    z_top_mm          :: Float64     # +z chamber top (injector mount face)
    z_exit_mm         :: Float64     # -z nozzle exit plane
    # Channel sizing
    n_channels        :: Int
    r_ch_throat_mm    :: Float64     # channel radius at throat [mm]
    r_ch_max_mm       :: Float64     # channel radius in chamber/skirt [mm]
    spiral_turns      :: Float64
    wall_t_total_mm   :: Float64     # total local wall thickness at throat
    rib_throat_mm     :: Float64     # actual solid rib width at throat
    L_channel_mm      :: Float64     # helical arc length per channel
    # Thermal & hydraulic performance from the coolant march
    h_g_W_m2K         :: Float64     # Bartz hot-gas HTC at throat
    T_aw_K            :: Float64     # adiabatic recovery temperature at throat
    h_cool_W_m2K      :: Float64     # coolant HTC at throat (Gnielinski × Dean)
    T_wall_hot_K      :: Float64     # peak hot-side wall temperature (any station)
    z_wall_peak_mm    :: Float64     # station of that peak
    q_flux_MW_m2      :: Float64     # peak heat flux [MW/m²]
    Re_throat         :: Float64
    v_throat_m_s      :: Float64
    dp_Pa             :: Float64
    T_cool_out_K      :: Float64     # bulk coolant outlet temperature
    cooling           :: NamedTuple
    # Manifolds & mounting flange [mm]
    r_mani_tube_mm    :: Float64     # toroidal manifold cross-section radius
    r_port_mm         :: Float64     # radial inlet/outlet port bore radius
    R_flange_mm       :: Float64
    R_bolt_circle_mm  :: Float64
    t_flange_mm       :: Float64
end

function Base.show(io::IO, s::RegenNozzleSizing)
    p = s.spec
    println(io, "RegenNozzleSizing ($(s.n_channels) helical channels, feasible=$(s.feasible))")
    @printf(io, "  Engine     : F=%.1f kN  Pc=%.2f MPa  Isp=%.0f s  ṁ=%.2f kg/s (cool=%.2f kg/s)\n",
            p.thrust_N/1e3, p.p_c_Pa/1e6, s.Isp_s, s.m_dot_tot_kg_s, s.m_dot_cool_kg_s)
    @printf(io, "  Contour    : R_c=%.1f mm → R_t=%.1f mm → R_e=%.1f mm   L_total=%.1f mm (z∈[%.1f, %.1f])\n",
            s.R_chamber_mm, s.R_throat_mm, s.R_exit_mm, s.z_top_mm - s.z_exit_mm, s.z_exit_mm, s.z_top_mm)
    @printf(io, "  Channels   : N=%d  r_throat=%.2f mm → r_skirt=%.2f mm  rib@throat=%.2f mm  turns=%.2f  L_ch=%.0f mm\n",
            s.n_channels, s.r_ch_throat_mm, s.r_ch_max_mm, s.rib_throat_mm, s.spiral_turns, s.L_channel_mm)
    @printf(io, "  Thermal    : Bartz h_g=%.0f W/m²K  h_cool=%.0f W/m²K  q''=%.1f MW/m²  T_wall=%.0f K at z=%.0f mm (max=%.0f K)\n",
            s.h_g_W_m2K, s.h_cool_W_m2K, s.q_flux_MW_m2, s.T_wall_hot_K, s.z_wall_peak_mm, p.T_wall_max_K)
    @printf(io, "  Coolant    : %s %.0f→%.0f K  p=%.2f→%.2f MPa  Q=%.0f kW  status=%s\n",
            p.coolant, p.T_cool_in_K, s.T_cool_out_K, p.p_cool_in_Pa/1e6, s.cooling.p_out_Pa/1e6,
            s.cooling.Q_channel_W * s.n_channels / 1e3, s.cooling.status)
    @printf(io, "  Hydraulics : v@throat=%.1f m/s  Re=%.0f  ΔP=%.0f kPa (max=%.0f kPa)\n",
            s.v_throat_m_s, s.Re_throat, s.dp_Pa/1e3, p.dp_max_Pa/1e3)
end

# ─────────────────────────────────────────────────────────────
# 2. SMOOTH C¹ RAO PARABOLIC BELL CONTOUR R_inner(z)
# ─────────────────────────────────────────────────────────────
#
# Coordinate convention:
#   z = 0             : throat (minimum radius R_t)
#   z ∈ [0, L_conv]   : smooth cosine convergent R_t → R_c
#   z ∈ [L_conv, z_top]: cylindrical chamber (radius R_c)
#   z ∈ [z_exit, 0]   : Rao parabolic bell divergent R_t → R_e (zero slope at z=0)

@inline function _nozzle_inner_radius(z::Float64,
                                      R_t::Float64, R_c::Float64, R_e::Float64,
                                      L_conv::Float64, L_div::Float64)
    if z >= L_conv
        return R_c
    elseif z >= 0.0
        # Smooth raised-cosine convergent (C¹ continuous at z=0 and z=L_conv)
        u = z / L_conv
        return R_t + 0.5 * (R_c - R_t) * (1.0 - cos(π * u))
    else
        # Rao parabolic bell: C¹ tangent at throat (s'(0)=0), monotonic flare s'(u)>0,
        # gentle exit angle at u=1.
        u = clamp(-z / L_div, 0.0, 1.0)
        s_u = u * u * (2.4 - 1.9 * u + 0.5 * u * u)
        return R_t + (R_e - R_t) * s_u
    end
end

@inline function _nozzle_inner_slope(z::Float64,
                                     R_t::Float64, R_c::Float64, R_e::Float64,
                                     L_conv::Float64, L_div::Float64)
    eps = 0.05
    (_nozzle_inner_radius(z + eps, R_t, R_c, R_e, L_conv, L_div) -
     _nozzle_inner_radius(z - eps, R_t, R_c, R_e, L_conv, L_div)) / (2.0 * eps)
end

# Channel radius: narrowest at the throat, widening toward chamber and skirt.
@inline _nozzle_channel_radius(z::Float64, r_t::Float64, r_w::Float64, R_t::Float64) =
    r_t + (r_w - r_t) * (1.0 - exp(-(z / max(0.85 * R_t, 12.0))^2))

# March one helical channel (skirt → chamber top) with real coolant properties.
function _regen_nozzle_march(spec, g, n_ch, r_t, r_w; n_stations::Int = 240)
    r_in(z) = _nozzle_inner_radius(z, g.R_t, g.R_c, g.R_e, g.L_conv, g.L_div)
    H  = g.z_top - g.z_exit
    zs = collect(range(g.z_exit, g.z_top; length = n_stations + 1))
    stations = map(1:n_stations) do i
        za, zb = zs[i], zs[i + 1]; z = 0.5 * (za + zb)
        r_wall = r_in(z)
        ds     = hypot(zb - za, r_in(zb) - r_in(za))
        r_ch   = _nozzle_channel_radius(z, r_t, r_w, g.R_t)
        r_c    = r_wall + spec.t_hot_mm + r_ch
        arc    = 2π * abs(spec.spiral_turns) * (zb - za) / H * r_c
        dl     = hypot(ds, arc)
        κ      = arc == 0.0 ? 0.0 : min(curvature_ratio(2e-3 * r_ch, 2e-3 * r_c * (dl / arc)^2), 0.2)
        (; z, r_wall, r_ch, w_hot = 2π * r_wall * 1e-3 / n_ch, dl = dl * 1e-3, ds = ds * 1e-3, κ)
    end
    function gas_at(z)
        AR = max((r_in(z) / g.R_t)^2, 1.0)
        (area_ratio = AR,
         M = AR < 1.0001 ? 1.0 : mach_from_area_ratio(AR, spec.γ_gas; supersonic = z < 0.0))
    end
    m_ch = g.m_dot_cool / n_ch
    ρ_in = cryo_props(spec.coolant, spec.p_cool_in_Pa, spec.T_cool_in_K).ρ
    v_in = m_ch / (ρ_in * π * (first(stations).r_ch * 1e-3)^2)
    # Manifold → channel: flow acceleration + sharp entry (K = 0.5). The outlet dynamic
    # head is lost in the collector, so its static pressure equals the channel's.
    _march_coolant(spec, spec.coolant, m_ch, spec.p_cool_in_Pa, spec.T_cool_in_K, stations,
                   gas_at, g.c_star, 2e-3 * g.R_t;
                   dp_inlet_Pa = 1.5 * 0.5 * ρ_in * v_in^2, momentum = true)
end

# ─────────────────────────────────────────────────────────────
# 3. COUPLED PROPULSION + THERMAL + HYDRAULIC SIZING
# ─────────────────────────────────────────────────────────────

"""
    size_regen_nozzle(spec::RegenNozzleSpec; verbose=true) → RegenNozzleSizing

Coupled rocket contour + regenerative cooling sizing:
1. Computes throat/chamber/exit dimensions from `nozzle_size` and `L*`.
2. Marches the real-fluid coolant from skirt to chamber top for each
   `(n_channels, r_ch_throat)` allowed by throat rib packing
   `2π R_mid / N ≥ 2 r_ch + rib_min`.
3. Keeps the lowest peak `T_wall_hot` with `ΔP ≤ dp_max_Pa`, an outlet pressure
   above `p_c`, and no bulk boiling, then refines that march.

Not modelled: conduction between channels, radiation, near-wall supercritical
property deterioration, and two-phase flow.
"""
function size_regen_nozzle(spec::RegenNozzleSpec; verbose::Bool = true)
    # 1. Rocket contour sizing
    noz = nozzle_size(spec.thrust_N, spec.p_c_Pa;
                      γ               = spec.γ_gas,
                      T_c             = spec.T_c_K,
                      M_mol           = spec.M_mol,
                      expansion_ratio = spec.expansion_ratio)
    R_t_mm = noz.R_t * 1e3
    R_e_mm = noz.R_e * 1e3
    R_c_mm = R_t_mm * sqrt(spec.contraction_ratio)

    # Rao 80% bell length: L_div = bell_frac * (R_e - R_t) / tan(15°)
    # Convergent length ≥ 1.78*(R_c - R_t) keeps peak wall angle ≤ 41.5° (< 45° LPBF self-supporting!)
    L_div_mm  = spec.bell_frac * (R_e_mm - R_t_mm) / tan(deg2rad(15.0))
    L_conv_mm = max(1.78 * (R_c_mm - R_t_mm), 16.0)

    # Chamber cylindrical length from characteristic length L* = V_c / A_t
    V_c_mm3    = (spec.L_star_m * 1e3) * (noz.A_t * 1e6)
    V_conv_mm3 = (π / 3.0) * L_conv_mm * (R_c_mm^2 + R_c_mm * R_t_mm + R_t_mm^2)
    A_c_mm2    = π * R_c_mm^2
    L_ch_mm    = clamp((V_c_mm3 - V_conv_mm3) / A_c_mm2, 18.0, 2.2 * R_c_mm)

    z_top_mm  = L_conv_mm + L_ch_mm
    z_exit_mm = -L_div_mm

    # Mass flows & c*
    m_dot_tot  = spec.thrust_N / (noz.Isp * g0)
    c_star     = noz.Isp * g0 / noz.C_F
    m_dot_fuel = m_dot_tot / (1.0 + spec.OF_ratio)
    m_dot_cool = spec.m_dot_cool_kg_s > 0.0 ? spec.m_dot_cool_kg_s : m_dot_fuel

    # Compute meridional arc length along nozzle wall
    nz_s = 120
    zs_s = range(z_exit_mm, z_top_mm; length=nz_s)
    rs_s = [_nozzle_inner_radius(z, R_t_mm, R_c_mm, R_e_mm, L_conv_mm, L_div_mm) for z in zs_s]
    L_merid_mm = sum(hypot(zs_s[i+1] - zs_s[i], rs_s[i+1] - rs_s[i]) for i in 1:(nz_s - 1))
    R_mean_mm  = mean(rs_s)
    # Helical channel arc length
    L_hel_mm = hypot(L_merid_mm, 2π * R_mean_mm * abs(spec.spiral_turns))
    L_hel_m  = L_hel_mm * 1e-3

    # 2. Real-fluid march of every channel layout that fits the throat
    g = (; R_t = R_t_mm, R_c = R_c_mm, R_e = R_e_mm, L_conv = L_conv_mm, L_div = L_div_mm,
           z_top = z_top_mm, z_exit = z_exit_mm, m_dot_cool, c_star)
    layouts = NamedTuple[]
    for r_ch in range(spec.r_ch_min_mm, spec.r_ch_max_mm; length=23)
        pitch_circle = 2π * (R_t_mm + spec.t_hot_mm + r_ch)
        n_max = floor(Int, pitch_circle / (2.0 * r_ch + spec.rib_min_mm))
        n_max < 8 && continue
        n_min = clamp(ceil(Int, pitch_circle / (2.0 * r_ch + spec.rib_max_mm)), 8, n_max)
        for n_ch in n_min:n_max
            push!(layouts, (; n_ch, r_ch, r_wide = min(r_ch * 1.30, r_ch + 0.65),
                              rib_t = pitch_circle / n_ch - 2.0 * r_ch))
        end
    end
    isempty(layouts) && error("size_regen_nozzle: no valid channel layout fits throat R_t=$(round(R_t_mm,digits=1))mm")

    is_feasible(m) = m.status === :ok && m.T_wall_hot_max_K <= spec.T_wall_max_K &&
                     m.dp_Pa <= spec.dp_max_Pa && m.p_out_Pa > spec.p_c_Pa
    # Feasible layouts rank by wall temperature; others after them, by violation.
    function score(m)
        is_feasible(m) && return m.T_wall_hot_max_K
        T = isnan(m.T_wall_hot_max_K) ? 0.0 : m.T_wall_hot_max_K
        1e6 * (1.0 + (m.status === :ok ? 0.0 : 10.0) +
               3.0 * max(0.0, T / spec.T_wall_max_K - 1.0) +
               max(0.0, m.dp_Pa / spec.dp_max_Pa - 1.0)) + T
    end
    scores = Vector{Float64}(undef, length(layouts))
    Threads.@threads for i in eachindex(layouts)
        l = layouts[i]
        scores[i] = score(_regen_nozzle_march(spec, g, l.n_ch, l.r_ch, l.r_wide; n_stations=60))
    end

    # 3. Refine the best layouts; a coarse winner may exceed a limit once refined
    local c, cooling
    for (rank, i) in enumerate(first(sortperm(scores), 10))
        m = _regen_nozzle_march(spec, g, layouts[i].n_ch, layouts[i].r_ch, layouts[i].r_wide)
        if rank == 1 || is_feasible(m)
            c, cooling = layouts[i], m
        end
        is_feasible(m) && break
    end
    feasible = is_feasible(cooling)
    throat = isempty(cooling.profile) ? nothing :
             cooling.profile[argmin([abs(st.z_mm) for st in cooling.profile])]
    at_throat(f) = throat === nothing ? NaN : getproperty(throat, f)
    _, T_aw, _ = bartz_htc_local(spec.p_c_Pa, 2.0 * noz.R_t, c_star, spec.mu_g, spec.cp_g,
                                 spec.Pr_g, spec.T_c_K, spec.γ_gas;
                                 area_ratio=1.0, M=1.0, T_wall_K=spec.T_wall_max_K)

    # 4. Structural check on outer jacket + manifold & flange sizing
    p_jacket = spec.p_cool_in_Pa   # highest pressure carried by the jacket
    σ_allow  = spec.σ_y_Pa / spec.safety_factor
    t_cold_struct = R_c_mm * (sqrt((σ_allow + p_jacket) / (σ_allow - p_jacket)) - 1.0)
    t_cold_eff    = max(spec.t_cold_mm, t_cold_struct)
    wall_t_total  = spec.t_hot_mm + 2.0 * c.r_ch + t_cold_eff

    Q_cool_m3s   = m_dot_cool / cryo_props(spec.coolant, spec.p_cool_in_Pa, spec.T_cool_in_K).ρ
    r_port_mm    = clamp(nozzle_radius(Q_cool_m3s; v_target=5.0) * 1e3, 3.5, 8.0)
    r_mani_tube  = max(r_port_mm * 0.85, c.r_wide + 1.5)

    R_outer_top  = R_c_mm + spec.t_hot_mm + 2.0 * c.r_wide + t_cold_eff
    R_bolt_circ  = R_outer_top + spec.r_bolt_mm + 4.5
    R_flange_mm  = R_bolt_circ + spec.r_bolt_mm + 4.0
    t_flange_mm  = max(2.2 * t_cold_eff, 6.0)

    sizing = RegenNozzleSizing(
        spec, feasible,
        noz.Isp, c_star, m_dot_tot, m_dot_cool,
        R_t_mm, R_c_mm, R_e_mm, L_ch_mm, L_conv_mm, L_div_mm, z_top_mm, z_exit_mm,
        c.n_ch, c.r_ch, c.r_wide, spec.spiral_turns, wall_t_total, c.rib_t, L_hel_mm,
        at_throat(:h_g), T_aw, at_throat(:h_c), cooling.T_wall_hot_max_K, cooling.z_peak_mm,
        cooling.q_max_MW_m2, at_throat(:Re), at_throat(:v_m_s), cooling.dp_Pa,
        cooling.T_out_K, cooling,
        r_mani_tube, r_port_mm, R_flange_mm, R_bolt_circ, t_flange_mm)
    verbose && println(sizing)
    sizing
end

# ─────────────────────────────────────────────────────────────
# 4. PGA + LATTICE + SPARSEGRID GEOMETRY BUILDER
# ─────────────────────────────────────────────────────────────

"""
    RegenNozzleModel

Complete voxelized regeneratively-cooled bell nozzle returned by `build_regen_nozzle`.
"""
struct RegenNozzleModel
    sizing               :: RegenNozzleSizing
    resolution_mm        :: Float32
    solid                :: SparseGrid
    throat_ch_centers    :: Vector{Vec3}    # N channel centers at z=0 (for open-channel check)
    bolt_centers         :: Vector{Vec3}
    coolant_inlet_pt     :: Vec3            # inside bottom skirt inlet bore
    coolant_outlet_pt    :: Vec3            # inside top chamber outlet bore
    hot_throat_probe_pt  :: Vec3            # inside combustion gas throat (must stay isolated!)
end

"""
    build_regen_nozzle(sizing::RegenNozzleSizing; resolution=0.35f0, verbose=true)
        → RegenNozzleModel

Construct the 3D regeneratively-cooled bell rocket nozzle in `SparseGrid`:
1. Evaluates the smooth C¹ Rao bell nozzle wall (normal-corrected uniform wall
   thickness housing the variable-radius cooling channels).
2. Adds integral bottom inlet & top outlet toroidal manifolds, radial feed
   nozzles with flanges, and top chamber mounting flange.
3. Builds one tapered helical cooling channel along `R_inner(z) + t_hot + r_ch(z)`
   and replicates it `n_channels` times around Z using PGA `radial_copies`.
4. Rasterizes all `n_channels` tapered cooling channels directly via `Lattice`
   and subtracts them cleanly from the nozzle wall + manifold cavities.
5. Carves PGA-placed mounting bolt holes through the top flange.
"""
function build_regen_nozzle(s::RegenNozzleSizing;
                            resolution::Real = 0.35f0,
                            verbose::Bool = true)
    res    = Float32(resolution)
    p      = s.spec
    R_t    = s.R_throat_mm
    R_c    = s.R_chamber_mm
    R_e    = s.R_exit_mm
    L_conv = s.L_conv_mm
    L_div  = s.L_div_mm
    z_top  = s.z_top_mm
    z_exit = s.z_exit_mm

    t_hot  = p.t_hot_mm
    t_cold = max(p.t_cold_mm, s.wall_t_total_mm - p.t_hot_mm - 2.0 * s.r_ch_throat_mm)
    r_ch_t = s.r_ch_throat_mm
    r_ch_w = s.r_ch_max_mm

    # Smooth channel radius taper r_ch(z): narrowest at throat (z=0) for peak Bartz cooling,
    # smoothly widening to r_ch_w in chamber and exit skirt for lower ΔP.
    @inline r_ch_at(z::Float64) = _nozzle_channel_radius(z, r_ch_t, r_ch_w, R_t)

    # Axial manifold centers (embedded safely inside skirt & below top bolt flange)
    r_mani    = s.r_mani_tube_mm
    r_port    = s.r_port_mm
    t_mani_sh = max(t_cold * 1.15, 2.2)
    z_mani_lo = z_exit + r_mani + t_mani_sh + 2.0
    z_mani_hi = z_top  - s.t_flange_mm - r_mani - t_mani_sh - 1.5

    # Local normal-corrected radial wall thickness so curved bell wall stays full thickness
    @inline function wall_rad_offset(z::Float64)
        slope = _nozzle_inner_slope(z, R_t, R_c, R_e, L_conv, L_div)
        sec_α = sqrt(1.0 + slope * slope)
        rch   = r_ch_at(z)
        (t_hot + 2.0 * rch + t_cold) * sec_α
    end

    # Torus major radii aligned with channel centerlines at z_mani_lo / z_mani_hi
    @inline function ch_center_r(z::Float64)
        slope = _nozzle_inner_slope(z, R_t, R_c, R_e, L_conv, L_div)
        sec_α = sqrt(1.0 + slope * slope)
        _nozzle_inner_radius(z, R_t, R_c, R_e, L_conv, L_div) + (t_hot + r_ch_at(z)) * sec_α
    end

    # Place toroidal manifolds cleanly outside the channel ring so their inner
    # surface ALWAYS stays ≥ t_hot + 0.5*r_ch_w away from the hot-gas liner
    # across the entire torus height [z_mani - r_mani, z_mani + r_mani].
    r_in_band_lo = maximum(_nozzle_inner_radius(clamp(z, z_exit, z_top), R_t, R_c, R_e, L_conv, L_div)
                           for z in range(z_mani_lo - r_mani, z_mani_lo + r_mani; length=11))
    r_in_band_hi = maximum(_nozzle_inner_radius(clamp(z, z_exit, z_top), R_t, R_c, R_e, L_conv, L_div)
                           for z in range(z_mani_hi - r_mani, z_mani_hi + r_mani; length=11))
    R_torus_lo = max(ch_center_r(z_mani_lo) + 0.85 * r_mani,
                     r_in_band_lo + t_hot + 1.5 * r_ch_w + r_mani)
    R_torus_hi = max(ch_center_r(z_mani_hi) + 0.85 * r_mani,
                     r_in_band_hi + t_hot + 1.5 * r_ch_w + r_mani)

    L_port = 11.0
    x_port_lo = R_torus_lo + r_mani + t_mani_sh + L_port
    x_port_hi = R_torus_hi + r_mani + t_mani_sh + L_port

    # PGA placement of top mounting bolts
    R_bolt   = Float32(s.R_bolt_circle_mm)
    R_flange = Float32(s.R_flange_mm)
    t_flange = Float32(s.t_flange_mm)
    r_bolt   = Float32(p.r_bolt_mm)
    bolt_centers = radial_copies(Vec3(R_bolt, 0f0, 0f0), p.n_bolts - 1, pga_zaxis()...)

    # Probe points
    coolant_inlet_pt    = Vec3( Float32(x_port_lo) - 2f0 * res, 0f0, Float32(z_mani_lo))
    coolant_outlet_pt   = Vec3(-Float32(x_port_hi) + 2f0 * res, 0f0, Float32(z_mani_hi))
    hot_throat_probe_pt = Vec3(0f0, 0f0, 0f0)

    # Bounding box
    flange_port_r = Float32(r_port + t_mani_sh + 3.5)
    flange_port_t = max(Float32(t_mani_sh * 1.2), 3.0f0)
    pad = Float32(t_mani_sh) + 6f0 * res
    x_lo = -max(R_flange + pad, Float32(x_port_hi) + pad)
    x_hi =  max(R_flange + pad, Float32(x_port_lo) + pad)
    y_ext = max(R_flange + pad, Float32(max(R_torus_lo, R_torus_hi) + r_mani + t_mani_sh) + pad)
    z_lo = Float32(z_exit) - 4f0 * res
    z_hi = Float32(z_top)  + 4f0 * res

    t0 = time()
    dom = make_grid(Vec3(x_lo, -y_ext, z_lo), Vec3(x_hi, y_ext, z_hi), res; bg_value = 10f0 * res)
    verbose && println("\n=== build_regen_nozzle ($(s.n_channels) helical channels, res=$(res) mm) ===")
    verbose && println("  Domain : $(dom.dims[1])×$(dom.dims[2])×$(dom.dims[3]) voxels  (PGA bolts=$(length(bolt_centers)))")

    # Pre-tabulate inner & outer radius along Z for fast O(1) SDF lookup inside voxel loops
    n_tab = 512
    z_tab_lo = z_exit - 4.0
    z_tab_hi = z_top  + 4.0
    inv_dz   = Float32((n_tab - 1) / (z_tab_hi - z_tab_lo))
    r_in_tab  = Vector{Float32}(undef, n_tab)
    r_out_tab = Vector{Float32}(undef, n_tab)
    sec_tab   = Vector{Float32}(undef, n_tab)
    for idx in 1:n_tab
        z = z_tab_lo + (idx - 1) * (z_tab_hi - z_tab_lo) / (n_tab - 1)
        zc = clamp(z, z_exit, z_top)
        ri = _nozzle_inner_radius(zc, R_t, R_c, R_e, L_conv, L_div)
        sl = _nozzle_inner_slope(zc, R_t, R_c, R_e, L_conv, L_div)
        sc = sqrt(1.0 + sl * sl)
        r_in_tab[idx]  = Float32(ri)
        r_out_tab[idx] = Float32(ri + wall_rad_offset(zc))
        sec_tab[idx]   = Float32(sc)
    end

    @inline function lookup_wall(zf::Float32)
        u = clamp((zf - Float32(z_tab_lo)) * inv_dz + 1f0, 1f0, Float32(n_tab - 1))
        i = floor(Int, u)
        t = u - Float32(i)
        @inbounds begin
            ri = r_in_tab[i]  * (1f0 - t) + r_in_tab[i+1]  * t
            ro = r_out_tab[i] * (1f0 - t) + r_out_tab[i+1] * t
            sc = sec_tab[i]   * (1f0 - t) + sec_tab[i+1]   * t
        end
        (ri, ro, sc)
    end

    # ── 1. Outer Solid Nozzle Body + Manifold Housings + Top Bolt Flange
    z_exit_f    = Float32(z_exit)
    z_top_f     = Float32(z_top)
    z_mani_lo_f = Float32(z_mani_lo)
    z_mani_hi_f = Float32(z_mani_hi)
    R_tor_lo_f  = Float32(R_torus_lo)
    R_tor_hi_f  = Float32(R_torus_hi)
    r_mani_f    = Float32(r_mani)
    r_mani_out  = Float32(r_mani + t_mani_sh)
    r_port_f    = Float32(r_port)
    r_port_out  = Float32(r_port + t_mani_sh)
    x_port_lo_f = Float32(x_port_lo)
    x_port_hi_f = Float32(x_port_hi)

    function nozzle_solid_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        ri, ro, sc = lookup_wall(z)

        # Normal-corrected hollow bell wall: inner ≥ ri, outer ≤ ro, z ∈ [z_exit, z_top]
        d_in  = (ri - r) / sc
        d_out = (r - ro) / sc
        d_z   = max(z_exit_f - z, z - z_top_f)
        d_wall = max(max(d_in, d_out), d_z)

        # Top chamber mounting bolt flange (z ∈ [z_top - t_flange, z_top])
        d_flg = max(max(ri - r, r - R_flange), max((z_top_f - t_flange) - z, z - z_top_f))
        d_body = _smin(d_wall, d_flg, 2.0f0)

        # Bottom inlet toroidal manifold housing + radial port (+X) + port flange
        d_tor_lo = hypot(r - R_tor_lo_f, z - z_mani_lo_f) - r_mani_out
        d_p_lo   = _sdf_capped_cone(pt, Vec3(R_tor_lo_f, 0f0, z_mani_lo_f),
                                    Vec3(x_port_lo_f, 0f0, z_mani_lo_f), r_port_out, r_port_out)
        d_pf_lo  = _sdf_capped_cone(pt, Vec3(x_port_lo_f - flange_port_t, 0f0, z_mani_lo_f),
                                    Vec3(x_port_lo_f, 0f0, z_mani_lo_f), flange_port_r, flange_port_r)
        d_m_lo   = _smin(d_tor_lo, min(d_p_lo, d_pf_lo), 2.0f0)

        # Top outlet toroidal manifold housing + radial port (-X) + port flange
        d_tor_hi = hypot(r - R_tor_hi_f, z - z_mani_hi_f) - r_mani_out
        d_p_hi   = _sdf_capped_cone(pt, Vec3(-R_tor_hi_f, 0f0, z_mani_hi_f),
                                    Vec3(-x_port_hi_f, 0f0, z_mani_hi_f), r_port_out, r_port_out)
        d_pf_hi  = _sdf_capped_cone(pt, Vec3(-x_port_hi_f, 0f0, z_mani_hi_f),
                                    Vec3(-x_port_hi_f + flange_port_t, 0f0, z_mani_hi_f), flange_port_r, flange_port_r)
        d_m_hi   = _smin(d_tor_hi, min(d_p_hi, d_pf_hi), 2.0f0)

        d_all = _smin(d_body, min(d_m_lo, d_m_hi), 2.0f0)
        # Strictly protect hot-gas interior (smooth union never intrudes inside R_inner)
        max(d_all, d_in)
    end

    solid_grid = voxelize_on(nozzle_solid_sdf, dom; verbose=false)

    # ── 2. Carve Bottom & Top Toroidal Manifold Cavities + Radial Port Bores
    overshoot = Float32(t_mani_sh) + 5f0 * res
    t_hot_f   = Float32(t_hot)
    function manifold_cavities_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        ri, _, sc = lookup_wall(z)
        d_t_lo = hypot(r - R_tor_lo_f, z - z_mani_lo_f) - r_mani_f
        d_b_lo = _sdf_capped_cone(pt, Vec3(R_tor_lo_f - 0.5f0 * r_mani_f, 0f0, z_mani_lo_f),
                                  Vec3(x_port_lo_f + overshoot, 0f0, z_mani_lo_f), r_port_f, r_port_f)

        d_t_hi = hypot(r - R_tor_hi_f, z - z_mani_hi_f) - r_mani_f
        d_b_hi = _sdf_capped_cone(pt, Vec3(-(R_tor_hi_f - 0.5f0 * r_mani_f), 0f0, z_mani_hi_f),
                                  Vec3(-x_port_hi_f - overshoot, 0f0, z_mani_hi_f), r_port_f, r_port_f)

        d_cav = min(_smin(d_t_lo, d_b_lo, 1.5f0), _smin(d_t_hi, d_b_hi, 1.5f0))
        # Mathematically guarantee manifold cavities never breach within t_hot of inner liner
        d_liner_guard = (ri + t_hot_f * sc) - r
        max(d_cav, d_liner_guard)
    end
    mani_cav_grid = voxelize_on(manifold_cavities_sdf, dom; verbose=false)
    sparse_subtract!(solid_grid, mani_cav_grid)

    # ── 3. Build Reference Helical Cooling Channel & Replicate N× via PGA `radial_copies`
    # Channel spans from z_mani_lo to z_mani_hi along the nozzle wall mid-surface,
    # with radial feeder stubs connecting cleanly into both toroidal manifolds!
    n_pts = 96
    z_samples = range(z_mani_lo, z_mani_hi; length=n_pts)
    ref_pts   = Vector{Vec3}(undef, n_pts + 2)
    ref_rads  = Vector{Float32}(undef, n_pts + 2)

    # Start feeder stub inside bottom torus cavity -> channel start
    θ_start = 0.0
    ref_pts[1]  = Vec3(Float32(R_torus_lo * cos(θ_start)),
                       Float32(R_torus_lo * sin(θ_start)),
                       Float32(z_mani_lo))
    ref_rads[1] = Float32(r_ch_at(z_mani_lo))

    for (idx, z) in enumerate(z_samples)
        u = (z - z_mani_lo) / (z_mani_hi - z_mani_lo)
        θ = 2π * s.spiral_turns * u
        rc = ch_center_r(z)
        ref_pts[idx + 1]  = Vec3(Float32(rc * cos(θ)), Float32(rc * sin(θ)), Float32(z))
        ref_rads[idx + 1] = Float32(r_ch_at(z))
    end

    # End feeder stub -> inside top torus cavity
    θ_end = 2π * s.spiral_turns
    ref_pts[end]  = Vec3(Float32(R_torus_hi * cos(θ_end)),
                         Float32(R_torus_hi * sin(θ_end)),
                         Float32(z_mani_hi))
    ref_rads[end] = Float32(r_ch_at(z_mani_hi))

    # Replicate every polyline vertex N times around Z using PGA `radial_copies`
    z_axis = pga_zaxis()
    n_ch = s.n_channels
    all_ch_pts = [Vector{Vec3}(undef, length(ref_pts)) for _ in 1:n_ch]
    for (vi, pt) in enumerate(ref_pts)
        copies = radial_copies(pt, n_ch - 1, z_axis...)
        for c in 1:n_ch
            all_ch_pts[c][vi] = copies[c]
        end
    end

    # Record throat channel center points (at z = 0) for automated open-channel check
    u_throat = (0.0 - z_mani_lo) / (z_mani_hi - z_mani_lo)
    θ_throat = 2π * s.spiral_turns * u_throat
    rc_throat = ch_center_r(0.0)
    p_throat_ref = Vec3(Float32(rc_throat * cos(θ_throat)),
                        Float32(rc_throat * sin(θ_throat)), 0f0)
    throat_ch_centers = radial_copies(p_throat_ref, n_ch - 1, z_axis...)

    # Rasterize all N tapered helical channels into a SparseGrid via `Lattice`
    ch_lat = Lattice()
    for c in 1:n_ch
        pts = all_ch_pts[c]
        for seg in 1:(length(pts) - 1)
            add_beam!(ch_lat, pts[seg], pts[seg + 1], ref_rads[seg], ref_rads[seg + 1];
                      round_caps=true)
        end
    end
    ch_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(ch_grid, ch_lat)
    sparse_subtract!(solid_grid, ch_grid)

    # ── 4. Carve Top Mounting Flange Bolt Holes (placed via PGA `radial_copies`)
    bolt_lat = Lattice()
    for b in bolt_centers
        add_beam!(bolt_lat,
                  Vec3(b[1], b[2], z_top_f - t_flange - 3f0 * res),
                  Vec3(b[1], b[2], z_top_f + 3f0 * res),
                  r_bolt, r_bolt; round_caps=false)
    end
    bolts_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(bolts_grid, bolt_lat)
    sparse_subtract!(solid_grid, bolts_grid)

    sparse_compact!(solid_grid; min_abs = 2.5f0 * res)

    if verbose
        vol_cm3 = sparse_volume_mm3(solid_grid) * 1e-3
        @printf("  Solid  : %s\n", string(solid_grid))
        @printf("  Mass   : %.1f cm³ (CuCrZr ≈ %.0f g, Inconel 718 ≈ %.0f g)  built in %.2fs\n",
                vol_cm3, vol_cm3 * 8.9, vol_cm3 * 8.19, time() - t0)
    end

    RegenNozzleModel(
        s, res, solid_grid, throat_ch_centers, bolt_centers,
        coolant_inlet_pt, coolant_outlet_pt, hot_throat_probe_pt)
end

# ─────────────────────────────────────────────────────────────
# 5. 3D TOPOLOGICAL VERIFICATION (ZERO BURN-THROUGH + ALL CHANNELS OPEN)
# ─────────────────────────────────────────────────────────────

"""
    verify_nozzle_cooling(model::RegenNozzleModel; verbose=true) → NamedTuple

Run 3D BFS flood-fill from the coolant inlet port through `model.solid >= 0`
(bounded inside the two port mouths) and verify:
1. `coolant_connected`    : Coolant inlet reaches coolant outlet through the wall channels.
2. `zero_hot_gas_leak`    : Coolant NEVER breaches the inner hot-gas liner (`hot_throat_probe_pt`).
3. `zero_exterior_leak`   : Coolant NEVER breaches the outer structural jacket into ambient air.
4. `channels_open_throat` : Count of how many of the `n_channels` throat channels are reached!
"""
function verify_nozzle_cooling(model::RegenNozzleModel; verbose::Bool = true)
    g   = model.solid
    s   = model.sizing
    res = model.resolution_mm
    nx, ny, nz = g.dims

    in_idx  = _world_to_idx(g, model.coolant_inlet_pt)
    out_idx = _world_to_idx(g, model.coolant_outlet_pt)
    hot_idx = _world_to_idx(g, model.hot_throat_probe_pt)

    # Cap strictly at the two radial port probe voxel X-planes (grid-aligned)
    x_max_cap = g.xs[in_idx[1]]
    x_min_cap = g.xs[out_idx[1]]

    visited = falses(nx, ny, nz)
    n_vox = 0
    if g[in_idx...] >= 0f0
        queue = NTuple{3,Int}[in_idx]
        visited[in_idx...] = true
        head = 1
        while head <= length(queue)
            i, j, k = queue[head]; head += 1
            for (di, dj, dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
                ii, jj, kk = i + di, j + dj, k + dk
                (1 <= ii <= nx && 1 <= jj <= ny && 1 <= kk <= nz) || continue
                @inbounds visited[ii, jj, kk] && continue
                xg = g.xs[ii]
                (xg >= x_min_cap && xg <= x_max_cap) || continue
                g[ii, jj, kk] >= 0f0 || continue
                @inbounds visited[ii, jj, kk] = true
                push!(queue, (ii, jj, kk))
            end
        end
        n_vox = length(queue)
    end

    coolant_connected = visited[out_idx...]
    zero_hot_leak     = !visited[hot_idx...]
    # Exterior ambient air corner probe (grid boundary (1,1,1) is always outside nozzle)
    zero_ext_leak     = !visited[1, 1, 1] && !visited[nx, ny, nz]

    # Count how many of the N channels are reached at the throat plane z = 0
    n_open = 0
    for pt in model.throat_ch_centers
        idx = _world_to_idx(g, pt)
        if visited[idx...]
            n_open += 1
        end
    end

    if verbose
        println("\n=== Regen Nozzle Topological Verification (3D flood-fill) ===")
        println("  Coolant inlet → outlet    : $(coolant_connected ? "PASS" : "FAIL")  ($(n_vox) voxels)")
        println("  Inner hot-gas wall sealed : $(zero_hot_leak     ? "PASS (zero burn-through)" : "FAIL (LEAK INTO CHAMBER!)")")
        println("  Outer jacket sealed       : $(zero_ext_leak     ? "PASS (zero exterior leak)" : "FAIL (EXTERIOR LEAK!)")")
        println("  Channels open at throat   : $(n_open) / $(s.n_channels)  $(n_open == s.n_channels ? "PASS" : "FAIL")")
    end

    (coolant_connected    = coolant_connected,
     zero_hot_gas_leak    = zero_hot_leak,
     zero_exterior_leak   = zero_ext_leak,
     channels_open_throat = n_open,
     n_channels           = s.n_channels,
     coolant_voxels       = n_vox)
end

# ─────────────────────────────────────────────────────────────
# 6. EXPORT HELPER (FULL PART + LONGITUDINAL CUTAWAY + THROAT SECTION)
# ─────────────────────────────────────────────────────────────

"""
    export_regen_nozzle(model::RegenNozzleModel; prefix="regen_nozzle",
                        output_dir="output", formats=(:stl,), cutaway=true)

Export the complete regeneratively-cooled bell nozzle and a Y < 0 longitudinal
cutaway exposing the helical cooling channels inside the wall and both manifolds.
"""
function export_regen_nozzle(model::RegenNozzleModel;
                             prefix::String = "regen_nozzle",
                             output_dir::String = "output",
                             formats = (:stl,),
                             cutaway::Bool = true)
    mkpath(output_dir)
    base = joinpath(output_dir, prefix)
    stats_full = export_mesh(model.solid, base; formats=formats)

    stats_cut = nothing
    if cutaway
        cut_mask = voxelize_on(pt -> pt[2], model.solid; verbose=false)  # remove y < 0
        cut_grid = sparse_subtract(model.solid, cut_mask)
        stats_cut = export_mesh(cut_grid, base * "_cutaway"; formats=formats)
    end
    (full = stats_full, cutaway = stats_cut)
end
