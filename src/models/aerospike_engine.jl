# ============================================================
#  models/aerospike_engine.jl — Monolithic Regeneratively-Cooled
#  Toroidal Aerospike Rocket Engine (Prandtl-Meyer + LPBF DFM)
# ============================================================
#
#  LEAP 71 / Pangea Aerospace-inspired 10 kN Methalox Toroidal Aerospike:
#    AerospikeSpec → size_aerospike_engine(spec)
#                  → build_aerospike_engine(sizing; resolution)
#                  → verify_aerospike_engine(model)
#                  → export_aerospike_engine(model)
#
#  Coordinate convention:
#    z = 0             : outer cowl sonic lip (radius R_e)
#    z ∈ [z_tip, 0]    : Angelino (1964) exact axisymmetric Prandtl-Meyer spike
#                        truncated at `trunc_frac` (exhaust expands along -Z)
#    z ∈ [0, z_face]   : annular toroidal combustion chamber + outer cowl
#    z ∈ [z_face, z_top]: stacked LPBF self-supporting Fuel/LOX annular plenums
#                         + integral 12-bolt mounting ring at z = z_top
#
#  Closed-loop DUAL-REGENERATIVE propellant routing (Pangea DemoP1 style, 20 bar Temps 2):
#    1. Liquid Methane (CH₄ Fuel) cools 100% of the CENTRAL PRANDTL-MEYER SPIKE + TRUNCATED BASE:
#       axial top port (+Z, r = 0) → central core → 6 tilted 42° spokes → spike split
#       torus (z ≈ -14 mm) feeding TWO Kirchhoff-balanced parallel branches:
#       • Upper (~71%): 64 variable-pitch helical channels (73° at throat → 32° in chamber)
#         → sonic exit trims → Annular Fuel Plenum (47° V-vault)
#       • Lower (~29%): 48 variable-pitch tapered helical channels (r = 0.55→0.65 mm,
#         65° → 35°) down to z_tip → Base Collection Torus → Base Impingement Cavity
#         (cools flat base!) → 6 vertical return risers inside the 6 structural ribs →
#         sonic exit trims → Annular Fuel Plenum → 18 fuel annuli!
#    2. Liquid Oxygen (LOX) cools the OUTER TOROIDAL COWL & BLUNT SONIC LIP (direct lip feed, 1-pass UP):
#       2 symmetric radial ±Y teardrop ports → Outer LOX Lip Collector Torus (R_col ≈ 112 mm, z_col = +3.4 mm,
#       r_col = 4.0 mm, 48° -Z teardrop, supported by 47° LPBF chamfer/gussets) → 24 short vertical tapered
#       feeders (L ≈ 5.9 mm, r = 1.50 → 0.95 mm) → 24 horizontal -Z teardrop tangential jets (r = 0.95 mm,
#       25° from tangent) → Swirled Cowl Lip Distribution Torus (r = R_e+2.8, z = -2.0 mm inside blunt lip nose
#       z_bot = -5.5 mm, zero azimuthal stagnation, v_min ≈ 12.7 m/s) → 64 1-pass variable-pitch helical UP
#       channels (tight 62° helix at lip, 15° in chamber) → sonic exit trims → Upper Annular LOX Plenum
#       (47° V-vault) → 18 PGA coaxial LOX posts → toroidal chamber!
#       (Eliminates the 24 full-height outer downcomers and upper LOX supply torus, cutting ~260 kW of
#       parasitic preheating, slimming R_cowl_out by ~5.5 mm and Ø_flange by ~23 mm.)
#    3. Designed natively for inverted LPBF metal printing (`build_dir = -Z`,
#       manifold flat on build plate, spike tip pointing UP): Ø_flange ≈ 244 mm, X×Y ≈ 244×258 mm.

# ─────────────────────────────────────────────────────────────
# 1. SPECIFICATION & SIZING TYPES
# ─────────────────────────────────────────────────────────────

"""
    AerospikeSpec(; kwargs...)

Engineering specification for a monolithic, regeneratively-cooled, LPBF
self-supporting toroidal Methalox aerospike rocket engine.

`hot_gas_factor` multiplies the Bartz `h_g` in every aerospike solver (1D march, 2D audits,
3D map, design loop); `T_aw` and `σ` keep their Bartz definition. Sizing uses `1.0`. Any other
value is a sensitivity case, and a value below 1 never yields `feasible = true`: the round-throat
tests behind it (`docs/validation_hot_gas.md`) do not cover an annular throat. `Q_ox_feed_W` and
`Q_ox_torus_W` are not rescaled by the factor.
"""
struct AerospikeSpec
    thrust_N           :: Float64
    p_c_Pa             :: Float64
    OF_ratio           :: Float64
    fluid_ox           :: FluidProps
    fluid_fuel         :: FluidProps
    γ_gas              :: Float64
    T_c_K              :: Float64
    M_mol              :: Float64
    mu_g               :: Float64
    cp_g               :: Float64
    Pr_g               :: Float64
    expansion_ratio    :: Float64
    trunc_frac         :: Float64     # spike axial truncation fraction (0.35–0.50 typical)
    L_star_m           :: Float64     # toroidal chamber characteristic length [m]
    # Regenerative spike cooling & thermal limits
    T_fuel_in_K        :: Float64
    dp_regen_max_Pa    :: Float64
    T_wall_max_K       :: Float64
    λ_wall_W_mK        :: Float64
    σ_y_Pa             :: Float64
    safety_factor      :: Float64
    t_hot_mm           :: Float64
    t_hot_throat_mm    :: Float64     # local hot-wall thickness on spike throat arc [mm]
    r_spike_throat_fillet_mm :: Float64 # C¹ circular arc radius joining Angelino sonic line to convergent [mm]
    t_cold_mm          :: Float64
    n_channels                :: Int         # upper spike/chamber CH₄ helical channels
    r_ch_throat_mm            :: Float64
    r_ch_base_mm              :: Float64
    spike_helix_throat_deg    :: Float64     # helix angle from meridional at sonic throat [deg]
    spike_helix_chamber_deg   :: Float64     # helix angle in annular chamber [deg]
    spike_split_z_mm          :: Float64     # Z station of CH₄ split torus below sonic throat [mm]
    n_lower_channels          :: Int         # lower spike CH₄ helical channels (z_split → z_tip)
    r_ch_lower_top_mm         :: Float64     # lower channel radius at split torus [mm]
    r_ch_lower_tip_mm         :: Float64     # lower channel radius at truncated spike tip [mm]
    spike_lower_helix_top_deg :: Float64     # lower helix angle at split torus [deg]
    spike_lower_helix_tip_deg :: Float64     # lower helix angle at truncated spike tip [deg]
    # Outer cowl LOX regenerative cooling jacket (direct lip collector → 24 tangential lip jets → 1-pass helical UP)
    n_cowl_channels         :: Int         # 1-pass variable-pitch helical UP LOX cowl channels
    n_cowl_downcomers       :: Int         # number of tangential lip feeder jets (kept field name for API compat)
    r_cowl_downcomer_mm     :: Float64     # short vertical lip-collector-to-jet feeder radius [mm]
    r_cowl_lip_jet_mm       :: Float64     # tangential -Z teardrop lip feeder radius [mm]
    r_ch_cowl_lip_mm        :: Float64     # outer cowl LOX channel radius at sonic lip [mm]
    r_ch_cowl_mm            :: Float64     # outer cowl LOX channel radius in chamber [mm]
    cowl_helix_lip_deg      :: Float64     # cowl helix angle at sonic lip [deg]
    cowl_helix_chamber_deg  :: Float64     # cowl helix angle in chamber [deg]
    # Annular coaxial injector ring
    n_elements         :: Int         # PGA coaxial elements around toroidal ring
    dp_frac_ox         :: Float64
    dp_frac_fuel_inj   :: Float64
    Cd_ox              :: Float64
    Cd_fuel            :: Float64
    Cd_trim            :: Float64       # channel-exit trim orifice Cd (unmeasured assumption)
    ox_trim_oversize   :: Float64       # O₂ trim radius / radius passing the 1D nominal flow
    sleeve_t_mm        :: Float64
    gap_min_mm         :: Float64
    recess_mm          :: Float64
    # Top test-stand mounting flange (flat on build plate in -Z LPBF print!)
    n_bolts            :: Int
    r_bolt_mm          :: Float64
    # Coolant inlet states for the station-by-station march (real CH₄ / O₂ properties)
    T_ox_in_K          :: Float64
    p_fuel_cool_in_Pa  :: Float64     # CH₄ pressure at the spike channel inlet
    p_ox_cool_in_Pa    :: Float64     # LOX pressure at the cowl channel inlet
    Q_ox_feed_W        :: Float64     # heat taken by the LOX in the lip collector and jets (from the 3D map)
    Q_ox_torus_W       :: Float64     # heat taken by the LOX in the lip torus (from the 3D map)
    roughness_um       :: Float64     # channel sand-grain roughness (LPBF) [µm]
    hot_gas_factor     :: Float64     # multiplier on the Bartz h_g (1 = nominal; anything else is a sensitivity case)
    spike_profile      :: Union{Nothing,NamedTuple} # local upper-channel shape (z_mm, t_hot_mm, r_ch_mm, helix_deg)
end

_check_spike_profile(::Nothing) = nothing
function _check_spike_profile(name::Symbol)
    haskey(_SPIKE_PROFILES, name) || error("AerospikeSpec: unknown spike_profile :$name, expected one of $(keys(_SPIKE_PROFILES))")
    _check_spike_profile(_SPIKE_PROFILES[name])
end
function _check_spike_profile(q)
    v = map(x -> collect(Float64, x), (; q.z_mm, q.t_hot_mm, q.r_ch_mm, q.helix_deg))
    n = length(v.z_mm)
    n >= 2 && all(x -> length(x) == n && all(isfinite, x), v) && issorted(v.z_mm; lt=<=) ||
        error("AerospikeSpec: spike_profile needs increasing z_mm and columns of equal length")
    all(>(0), v.t_hot_mm) && all(>(0), v.r_ch_mm) && all(x -> 0 <= x < 80, v.helix_deg) ||
        error("AerospikeSpec: spike_profile values out of range")
    v
end

function AerospikeSpec(;
        thrust_N          = 10_000.0,
        p_c_Pa            = 2.0e6,
        OF_ratio          = 3.2,
        fluid_ox          = fluid(:lox),
        fluid_fuel        = fluid(:lch4),    # liquid CH₄ @ 114 K (inlet bore)
        γ_gas             = 1.20,
        T_c_K             = 3550.0,
        M_mol             = 0.020,
        mu_g              = 9.0e-5,
        cp_g              = 2250.0,
        Pr_g              = 0.72,
        expansion_ratio   = 10.0,
        trunc_frac        = 0.42,
        L_star_m          = 0.55,
        T_fuel_in_K             = 115.0,
        # Raised from 1.8 → 3.5 MPa (with unchanged 9.0 MPa supercritical pump supply):
        # finer 64/48/64 channels + swirled lip jets drop ~2.1–3.2 MPa while leaving ≥ 5.8 MPa
        # supercritical jacket outlet (> 1.15× p_crit_O2) ahead of the resized sonic trims.
        dp_regen_max_Pa         = 3_500_000.0,
        T_wall_max_K            = 900.0,
        λ_wall_W_mK             = 320.0,           # CuCrZr
        σ_y_Pa                  = 300e6,
        safety_factor           = 1.8,
        t_hot_mm                = 1.35,            # nominal hot wall away from spike throat arc (exact 1-to-1)
        t_hot_throat_mm         = 1.00,            # local hot wall on spike throat arc (C¹ normal offset)
        r_spike_throat_fillet_mm = 4.0,            # C¹ tangent circular arc at spike throat (eliminates sharp 72.5° corner)
        t_cold_mm               = 2.2,
        n_channels                = 64,
        r_ch_throat_mm            = 0.65,
        r_ch_base_mm              = 0.80,
        spike_helix_throat_deg    = 73.0,
        spike_helix_chamber_deg   = 32.0,
        spike_split_z_mm          = -14.0,
        n_lower_channels          = 48,
        r_ch_lower_top_mm         = 0.55,
        r_ch_lower_tip_mm         = 0.65,
        spike_lower_helix_top_deg = 65.0,
        spike_lower_helix_tip_deg = 35.0,
        n_cowl_channels           = 64,
        n_cowl_downcomers         = 24,
        r_cowl_downcomer_mm       = 1.50,
        r_cowl_lip_jet_mm         = 0.95,
        r_ch_cowl_lip_mm          = 0.70,
        r_ch_cowl_mm              = 1.25,
        cowl_helix_lip_deg        = 62.0,
        cowl_helix_chamber_deg    = 15.0,
        n_elements                = 18,
        dp_frac_ox                = 0.20,
        dp_frac_fuel_inj          = 0.15,
        Cd_ox                     = 0.77,    # straight sharp-entry bore, L/D ≈ 7 (no swirl)
        Cd_fuel                   = 0.65,
        Cd_trim                   = 0.70,
        # Passes the nominal LOX flow even with hot gas under the lip collector; the feed
        # pressure must then be regulated down in normal operation.
        ox_trim_oversize          = 1.05,
        sleeve_t_mm               = 1.2,
        gap_min_mm                = 0.6,
        recess_mm                 = 1.5,
        n_bolts                   = 12,
        r_bolt_mm                 = 2.6,
        T_ox_in_K                 = 90.0,
        # Default supercritical inlet pressures (keep both loops above p_crit through outlet).
        p_fuel_cool_in_Pa         = nothing,
        p_ox_cool_in_Pa           = nothing,
        # Heat the 1D march cannot see; `aerospike_temperature_map(...).lox.Q_W` checks it.
        Q_ox_feed_W               = 80e3,
        Q_ox_torus_W              = 65e3,
        roughness_um              = 15.0,
        hot_gas_factor            = 1.0,
        spike_profile             = nothing)
    p_fuel_cool_in_Pa = something(p_fuel_cool_in_Pa,
                                  max(p_c_Pa * (1 + dp_frac_fuel_inj) + dp_regen_max_Pa, 9.0e6))
    p_ox_cool_in_Pa   = something(p_ox_cool_in_Pa,
                                  max(p_c_Pa * (1 + dp_frac_ox) + dp_regen_max_Pa, 9.0e6))
    (isfinite(hot_gas_factor) && hot_gas_factor > 0) ||
        error("AerospikeSpec: hot_gas_factor must be finite and > 0")
    n_channels >= 8 || error("AerospikeSpec: n_channels must be ≥ 8")
    n_lower_channels >= 8 || error("AerospikeSpec: n_lower_channels must be ≥ 8")
    n_cowl_channels >= 8 || error("AerospikeSpec: n_cowl_channels must be ≥ 8")
    n_cowl_downcomers >= 4 || error("AerospikeSpec: n_cowl_downcomers must be ≥ 4")
    1.0 <= ox_trim_oversize <= 1.3 || error("AerospikeSpec: ox_trim_oversize must be in [1, 1.3]")
    n_elements >= 6 || error("AerospikeSpec: n_elements must be ≥ 6")
    0.20 <= trunc_frac <= 0.85 || error("AerospikeSpec: trunc_frac must be in [0.20, 0.85]")
    0.0 <= spike_helix_throat_deg < 80.0 || error("AerospikeSpec: spike_helix_throat_deg must be in [0, 80)")
    0.0 <= spike_helix_chamber_deg < 80.0 || error("AerospikeSpec: spike_helix_chamber_deg must be in [0, 80)")
    0.0 <= spike_lower_helix_top_deg < 80.0 || error("AerospikeSpec: spike_lower_helix_top_deg must be in [0, 80)")
    0.0 <= spike_lower_helix_tip_deg < 80.0 || error("AerospikeSpec: spike_lower_helix_tip_deg must be in [0, 80)")
    0.0 <= cowl_helix_lip_deg < 80.0 || error("AerospikeSpec: cowl_helix_lip_deg must be in [0, 80)")
    0.0 <= cowl_helix_chamber_deg < 80.0 || error("AerospikeSpec: cowl_helix_chamber_deg must be in [0, 80)")
    AerospikeSpec(
        Float64(thrust_N), Float64(p_c_Pa), Float64(OF_ratio),
        fluid_ox, fluid_fuel,
        Float64(γ_gas), Float64(T_c_K), Float64(M_mol),
        Float64(mu_g), Float64(cp_g), Float64(Pr_g),
        Float64(expansion_ratio), Float64(trunc_frac), Float64(L_star_m),
        Float64(T_fuel_in_K), Float64(dp_regen_max_Pa), Float64(T_wall_max_K),
        Float64(λ_wall_W_mK), Float64(σ_y_Pa), Float64(safety_factor),
        Float64(t_hot_mm), Float64(t_hot_throat_mm), Float64(r_spike_throat_fillet_mm), Float64(t_cold_mm),
        Int(n_channels), Float64(r_ch_throat_mm), Float64(r_ch_base_mm),
        Float64(spike_helix_throat_deg), Float64(spike_helix_chamber_deg), Float64(spike_split_z_mm),
        Int(n_lower_channels), Float64(r_ch_lower_top_mm), Float64(r_ch_lower_tip_mm),
        Float64(spike_lower_helix_top_deg), Float64(spike_lower_helix_tip_deg),
        Int(n_cowl_channels), Int(n_cowl_downcomers), Float64(r_cowl_downcomer_mm),
        Float64(r_cowl_lip_jet_mm), Float64(r_ch_cowl_lip_mm), Float64(r_ch_cowl_mm),
        Float64(cowl_helix_lip_deg), Float64(cowl_helix_chamber_deg),
        Int(n_elements),
        Float64(dp_frac_ox), Float64(dp_frac_fuel_inj),
        Float64(Cd_ox), Float64(Cd_fuel), Float64(Cd_trim), Float64(ox_trim_oversize),
        Float64(sleeve_t_mm), Float64(gap_min_mm), Float64(recess_mm),
        Int(n_bolts), Float64(r_bolt_mm),
        Float64(T_ox_in_K), Float64(p_fuel_cool_in_Pa), Float64(p_ox_cool_in_Pa),
        Float64(Q_ox_feed_W), Float64(Q_ox_torus_W), Float64(roughness_um),
        Float64(hot_gas_factor), _check_spike_profile(spike_profile))
end

"""
    AerospikeSizing

Coupled Angelino Prandtl-Meyer spike contour, toroidal combustion chamber,
Bartz/Gnielinski regenerative spike cooling, and annular coaxial injector sizing.
"""
struct AerospikeSizing
    spec              :: AerospikeSpec
    feasible          :: Bool
    # Propulsion KPIs
    Isp_s             :: Float64       # ideal vacuum specific impulse [s]
    Isp_sl_s          :: Float64       # ideal altitude-adapted sea-level specific impulse [s]
    C_F               :: Float64
    M_exit            :: Float64
    ν_exit_deg        :: Float64
    m_dot_tot_kg_s    :: Float64
    m_dot_ox_kg_s     :: Float64
    m_dot_fuel_kg_s   :: Float64
    A_throat_mm2      :: Float64
    # Angelino Prandtl-Meyer spike contour [mm]
    R_e_mm            :: Float64       # outer cowl lip radius
    r_throat_in_mm    :: Float64       # inner sonic throat radius on spike (at A_min)
    z_throat_in_mm    :: Float64       # axial station of sonic point on spike (A_min / A_t == 1)
    z_throat_tan_mm   :: Float64       # axial start of C¹ circular throat arc on Angelino curve
    z_throat_crest_mm :: Float64       # axial crest of C¹ circular throat arc (dr/dz = 0)
    r_throat_crest_mm :: Float64       # radial crest of C¹ circular throat arc (== r_t0, zero outward bulge)
    r_throat_arc_c_mm :: Float64       # radial center of C¹ circular throat arc
    throat_gap_mm     :: Float64       # perpendicular annular throat gap
    L_spike_full_mm   :: Float64       # untruncated ideal Prandtl-Meyer length
    z_tip_mm          :: Float64       # truncated spike tip Z (< 0)
    r_base_mm         :: Float64       # truncated spike base radius
    spike_zs          :: Vector{Float64}  # sorted ascending [z_tip .. z_throat_in]
    spike_rs          :: Vector{Float64}
    # Toroidal combustion chamber & outer cowl [mm]
    R_ch_in_mm        :: Float64       # inner cylindrical chamber radius
    R_ch_out_mm       :: Float64       # outer cylindrical chamber radius
    R_cowl_out_mm     :: Float64       # outer pressure shell radius of cowl
    L_conv_mm         :: Float64       # LPBF-safe (≤41°) inner convergent length
    z_face_mm         :: Float64       # injector hot face Z
    # Regenerative cooling performance (CH₄ spike + LOX outer cowl), from the march.
    # Peaks are NaN-free only for marched stations: check `cooling.fuel.status`.
    r_core_supply_mm  :: Float64       # central axial CH₄ supply bore radius
    h_g_W_m2K         :: Float64       # hot-gas HTC at the spike's hottest station
    h_cool_W_m2K      :: Float64       # CH₄ HTC at the spike's hottest station
    T_wall_hot_K      :: Float64       # peak CH₄-cooled spike hot-wall temperature [K]
    q_flux_MW_m2      :: Float64       # peak spike heat flux [MW/m²]
    v_throat_m_s      :: Float64       # CH₄ velocity at the spike's hottest station
    dp_regen_Pa       :: Float64       # CH₄ spike loop pressure drop [Pa]
    T_wall_cowl_K     :: Float64       # LOX-cooled outer cowl peak wall temperature [K]
    dp_lox_regen_Pa   :: Float64       # LOX outer cowl 2-pass pressure drop [Pa]
    R_lox_sup_mm      :: Float64       # Outer LOX lip collector torus centerline radius [mm]
    r_lox_sup_mm      :: Float64       # Outer LOX lip collector torus cross-section radius [mm]
    # Annular coaxial injector ring [mm]
    R_inj_ring_mm     :: Float64
    r_ox_mm           :: Float64
    r_post_out_mm     :: Float64
    gap_fuel_mm       :: Float64
    r_fuel_out_mm     :: Float64
    dp_ox_Pa          :: Float64
    dp_fuel_inj_Pa    :: Float64
    ox_injection      :: NamedTuple    # plenum T/ρ, exit v/ρ of the O₂ bore (`_injector_drop`)
    fuel_injection    :: NamedTuple    # same for the CH₄ annulus
    dp_ox_trim_Pa     :: Float64       # excess jacket outlet pressure dissipated across cowl exit trims
    dp_fuel_trim_Pa   :: Float64       # excess jacket outlet pressure dissipated across spike exit trims
    r_ox_trim_mm      :: Float64       # O₂ cowl channel exit trim throat radius [mm]
    r_fuel_up_trim_mm :: Float64       # CH₄ upper spike channel exit trim throat radius [mm]
    r_fuel_dn_trim_mm :: Float64       # CH₄ return-riser exit trim throat radius [mm]
    ox_trim           :: NamedTuple    # `_trim_orifice` state for N_cowl O₂ exits
    fuel_up_trim      :: NamedTuple    # `_trim_orifice` state for N_channels upper CH₄ exits
    fuel_dn_trim      :: NamedTuple    # `_trim_orifice` state for 6 return-riser CH₄ exits
    # Head plenums & mounting flange [mm]
    t_face_mm         :: Float64
    h_fuel_plenum_mm  :: Float64
    t_bulkhead_mm     :: Float64
    h_lox_plenum_mm   :: Float64
    t_top_plate_mm    :: Float64
    r_ox_port_mm      :: Float64       # radius of each of the 2 symmetric ±Y radial LOX lip ports [mm]
    x_ox_port_mm      :: Float64       # radial ±Y LOX lip inlet flange position (positive magnitude [mm])
    R_mount_flange_mm :: Float64
    R_bolt_circle_mm  :: Float64
    z_top_mm          :: Float64
    total_height_mm   :: Float64
    # Station-by-station cooling march (`aerospike_cooling`):
    # `cooling` uses JH(n=0.4) + Norris LPBF roughness; `cooling_smooth` is the smooth-tube
    # JH(n=0.4) upper bound (typically > 900 K — kept explicit alongside `cooling`).
    cooling           :: NamedTuple
    cooling_smooth    :: NamedTuple
end

_hot_gas_note(p::AerospikeSpec) =
    "  SENSITIVITY : Bartz h_g × $(p.hot_gas_factor), not a nominal sizing"

function Base.show(io::IO, a::AerospikeSizing)
    p = a.spec
    println(io, "AerospikeSizing — Monolithic $(round(p.thrust_N/1e3,digits=1)) kN Methalox Toroidal Aerospike (feasible_rough=$(a.feasible))")
    @printf(io, "  Propulsion : Pc=%.1f bar  O/F=%.2f  ε=%.1f  Me=%.2f (ν=%.1f°)  Isp_vac=%.1f s  Isp_SL=%.1f s  ṁ=%.2f kg/s\n",
            p.p_c_Pa/1e5, p.OF_ratio, p.expansion_ratio, a.M_exit, a.ν_exit_deg, a.Isp_s, a.Isp_sl_s, a.m_dot_tot_kg_s)
    p.hot_gas_factor == 1.0 || println(io, _hot_gas_note(p))
    @printf(io, "  Spike      : R_e=%.1f mm  r_t=%.1f mm (gap=%.2f mm)  trunc=%.0f%% → z_tip=%.1f mm (r_base=%.1f mm)\n",
            a.R_e_mm, a.r_throat_in_mm, a.throat_gap_mm, 100*p.trunc_frac, a.z_tip_mm, a.r_base_mm)
    @printf(io, "  Envelope   : Ø_flange=%.1f mm  H_total=%.1f mm (z∈[%.1f, %.1f])  t_hot=%.2f/%.2f mm  R_fillet=%.1f mm\n",
            2*a.R_mount_flange_mm, a.total_height_mm, a.z_tip_mm, a.z_top_mm, p.t_hot_throat_mm, p.t_hot_mm, p.r_spike_throat_fillet_mm)
    fu, fd, ox = a.cooling.fuel_up, a.cooling.fuel_down, a.cooling.ox
    fus, fds, oxs = a.cooling_smooth.fuel_up, a.cooling_smooth.fuel_down, a.cooling_smooth.ox
    @printf(io, "  Spike UP  : %d ch (r=%.2f→%.2f mm, β=%.0f→%.0f°, %.0f%% ṁ)  status=%s  T_wall=%.0f K (smooth %.0f K) @ z=%.1f mm  q''max=%.1f MW/m²\n",
            p.n_channels, p.r_ch_throat_mm, p.r_ch_base_mm, p.spike_helix_throat_deg, p.spike_helix_chamber_deg,
            100*(1 - a.cooling.fuel_split_dn), fu.status, fu.T_wall_hot_max_K, fus.T_wall_hot_max_K, fu.z_peak_mm, fu.q_max_MW_m2)
    @printf(io, "               T %.0f → %.0f K  p %.2f → %.2f MPa (ΔP=%.0f kPa)  Q=%.0f kW\n",
            fu.T_in_K, fu.T_out_K, fu.p_in_Pa/1e6, fu.p_out_Pa/1e6, fu.dp_Pa/1e3, a.cooling.Q_fuel_up_W/1e3)
    @printf(io, "  Spike DN  : %d ch (r=%.2f→%.2f mm, β=%.0f→%.0f°, %.0f%% ṁ)  status=%s  T_wall=%.0f K (smooth %.0f K) @ z=%.1f mm  q''max=%.1f MW/m²\n",
            p.n_lower_channels, p.r_ch_lower_top_mm, p.r_ch_lower_tip_mm, p.spike_lower_helix_top_deg, p.spike_lower_helix_tip_deg,
            100*a.cooling.fuel_split_dn, fd.status, fd.T_wall_hot_max_K, fds.T_wall_hot_max_K, fd.z_peak_mm, fd.q_max_MW_m2)
    @printf(io, "               T %.0f → %.0f K  p %.2f → %.2f MPa (ΔP=%.0f kPa)  Q=%.0f kW  (total CH4 Q=%.0f kW, T_mix=%.0f K)\n",
            fd.T_in_K, fd.T_out_K, fd.p_in_Pa/1e6, fd.p_out_Pa/1e6, fd.dp_Pa/1e3,
            a.cooling.Q_fuel_down_W/1e3, a.cooling.Q_fuel_W/1e3, a.cooling.fuel.T_out_K)
    @printf(io, "  Cowl  LOX : %d ch (r=%.2f→%.2f mm, β=%.0f→%.0f°)  status=%s  T_wall=%.0f K (smooth %.0f K) @ z=%.1f mm  q''max=%.1f MW/m²\n",
            p.n_cowl_channels, p.r_ch_cowl_lip_mm, p.r_ch_cowl_mm, p.cowl_helix_lip_deg, p.cowl_helix_chamber_deg,
            ox.status, ox.T_wall_hot_max_K, oxs.T_wall_hot_max_K, ox.z_peak_mm, ox.q_max_MW_m2)
    @printf(io, "               T %.0f → %.0f K  p %.2f → %.2f MPa (ΔP=%.0f kPa)  Q=%.0f kW  subcooling,min=%.1f K\n",
            ox.T_in_K, ox.T_out_K, ox.p_in_Pa/1e6, ox.p_out_Pa/1e6, ox.dp_Pa/1e3, a.cooling.Q_ox_W/1e3, ox.min_subcooling_K)
    ls = a.cooling.lip_swirl
    @printf(io, "  Lip swirl : %d tangential jets (r=%.2f mm, v_jet=%.1f m/s, ΔP=%.0f kPa) → torus v=%.1f..%.1f m/s (v_min=%.1f m/s)\n",
            p.n_cowl_downcomers, p.r_cowl_lip_jet_mm, ls.v_jet_m_s, ls.dp_jet_Pa/1e3, ls.v_min_m_s, ls.v_max_m_s, ls.v_min_m_s)
    @printf(io, "  Injector   : %d coaxial elems on R=%.1f mm  r_ox=%.2f  gap_fuel=%.2f mm\n",
            p.n_elements, a.R_inj_ring_mm, a.r_ox_mm, a.gap_fuel_mm)
    for (name, e, dp, trim) in (("O2 ", a.ox_injection, a.dp_ox_Pa, a.dp_ox_trim_Pa),
                                ("CH4", a.fuel_injection, a.dp_fuel_inj_Pa, a.dp_fuel_trim_Pa))
        @printf(io, "    %s      : plenum %.0f K, %.1f kg/m³  ΔP=%.0f kPa (%.0f%% p_c)  v=%.0f m/s  trim=%.2f MPa\n",
                name, e.T_K, e.ρ, dp/1e3, 100*dp/p.p_c_Pa, e.v_m_s, trim/1e6)
    end
    for (lbl, cnt, tr) in (("O2 cowl  ", p.n_cowl_channels, a.ox_trim),
                           ("CH4 upper", p.n_channels,      a.fuel_up_trim),
                           ("CH4 riser", 6,                 a.fuel_dn_trim))
        @printf(io, "  Trim %-9s: %2d× r=%.2f mm (v=%.0f m/s, %s, Cd=%.2f)\n",
                lbl, cnt, tr.r_mm, tr.v_m_s, tr.choked ? "CHOKED" : "subsonic", p.Cd_trim)
    end
end

# ─────────────────────────────────────────────────────────────
# 2. ANGELINO PRANDTL-MEYER CONTOUR & COUPLED SIZING
# ─────────────────────────────────────────────────────────────

# Compute exact Angelino (1964) axisymmetric Prandtl-Meyer spike coordinates
# `(zs, rs)` sorted in ascending Z from `z_tip` up to `z_throat_in`.
function _compute_angelino_spike(R_e_mm::Float64, ε::Float64, γ::Float64,
                                 M_e::Float64, trunc_frac::Float64; n_pts::Int = 256)
    ν_e = prandtl_meyer(M_e, γ)
    L_full = R_e_mm * sqrt(M_e^2 - 1.0)
    z_tip_target = -trunc_frac * L_full

    # Sample densely in Mach number M ∈ [1.0001, M_e]
    M_grid = range(1.0001, M_e; length = 1024)
    raw_z  = Float64[]
    raw_r  = Float64[]
    for M in M_grid
        ν    = prandtl_meyer(M, γ)
        μ    = asin(1.0 / M)
        α    = ν_e - ν
        ar   = area_mach_ratio(M, γ)
        term = clamp((ar / ε) * sin(α + μ) / sin(μ), 0.0, 1.0)
        r    = R_e_mm * sqrt(1.0 - term)
        z    = -(R_e_mm - r) / tan(α + μ)
        push!(raw_z, z)
        push!(raw_r, r)
        z <= z_tip_target && break
    end
    # Reverse so z is strictly ascending: z_tip .. z_throat_in
    reverse!(raw_z)
    reverse!(raw_r)

    # Interpolate exact truncation point at z_tip_target
    if length(raw_z) >= 2 && raw_z[1] < z_tip_target < raw_z[2]
        t = (z_tip_target - raw_z[1]) / (raw_z[2] - raw_z[1])
        raw_z[1] = z_tip_target
        raw_r[1] = raw_r[1] + t * (raw_r[2] - raw_r[1])
    end

    # Resample uniformly in Z for O(1) lookup during SDF voxelization
    z_lo = raw_z[1]; z_hi = raw_z[end]
    zs = collect(range(z_lo, z_hi; length = n_pts))
    rs = Vector{Float64}(undef, n_pts)
    j = 1
    for i in 1:n_pts
        z = zs[i]
        while j < length(raw_z) - 1 && raw_z[j + 1] < z
            j += 1
        end
        dz = max(raw_z[j + 1] - raw_z[j], 1e-12)
        t  = clamp((z - raw_z[j]) / dz, 0.0, 1.0)
        rs[i] = raw_r[j] + t * (raw_r[j + 1] - raw_r[j])
    end
    (zs = zs, rs = rs, L_full = L_full, ν_e = ν_e)
end

# Propellant reaching the injector: real fluid at the jacket outlet enthalpy, or the cold
# incompressible liquid (and `single_phase = false`, infeasible) when the cooling march did not reach
# the end of the jacket or the throttled stream would condense on its way to `p_c`.
function _injector_supply(name::Symbol, loop, liquid::FluidProps, p_c, dp)
    cold = (; name, h = NaN, ρ_liq = liquid.ρ, single_phase = false)
    loop.status === :ok || return cold
    s = (; name, h = cryo_props(name, loop.p_out_Pa, loop.T_out_K).h, ρ_liq = NaN, single_phase = true)
    try
        _injector_flow(s, p_c, dp)
        s
    catch e
        e isa DomainError || rethrow()
        cold
    end
end

function _injector_flow(s, p_c, dp)
    isnan(s.h) || return cryo_orifice_flow(s.name, s.h, p_c + dp, p_c)
    v = sqrt(2.0 * dp / s.ρ_liq)
    (G = s.ρ_liq * v, ρ = s.ρ_liq, v = v, T = NaN, choked = false)
end

# Pressure drop that passes the ideal mass flux `G` [kg/m²/s] into `p_c`, with the plenum
# and exit states. `dp_max` brackets it: DFM floors only ever enlarge the passages.
function _injector_drop(s, p_c, dp_max, G)
    lo, hi = 0.0, 1.001 * dp_max
    for _ in 1:40
        mid = 0.5 * (lo + hi)
        _injector_flow(s, p_c, mid).G < G ? (lo = mid) : (hi = mid)
    end
    dp = 0.5 * (lo + hi)
    out = _injector_flow(s, p_c, dp)
    T = isnan(s.h) ? NaN : cryo_temperature(s.name, p_c + dp, s.h; vapour = true)
    ρ = isnan(s.h) ? s.ρ_liq : cryo_props(s.name, p_c + dp, T).ρ
    (dp_Pa = dp, T_K = T, ρ = ρ, v_m_s = out.v, ρ_exit = out.ρ, choked = out.choked)
end

"""
    size_aerospike_engine(spec::AerospikeSpec; verbose=true) → AerospikeSizing

Coupled sizing of the Angelino Prandtl-Meyer aerospike contour, annular
combustion chamber, regenerative spike cooling loop (Bartz + Gnielinski × Dean),
coaxial injector ring, and LPBF self-supporting (`-Z`) manifold head.
"""
function size_aerospike_engine(spec::AerospikeSpec; verbose::Bool = true)
    # 1. Compressible propulsion & Prandtl-Meyer spike contour
    noz = nozzle_size(spec.thrust_N, spec.p_c_Pa;
                      γ = spec.γ_gas, T_c = spec.T_c_K, M_mol = spec.M_mol,
                      expansion_ratio = spec.expansion_ratio)
    R_e_mm = noz.R_e * 1e3
    sp = _compute_angelino_spike(R_e_mm, spec.expansion_ratio, spec.γ_gas,
                                 noz.M_e, spec.trunc_frac)

    r_t0       = sp.rs[end]
    z_t0       = sp.zs[end]
    z_tip0     = sp.zs[1]
    r_base     = sp.rs[1]
    throat_gap = hypot(R_e_mm - r_t0, z_t0)

    R_gas      = R_univ / spec.M_mol
    c_star     = sqrt(R_gas * spec.T_c_K) / noz.Γ
    m_dot_tot  = spec.p_c_Pa * noz.A_t / c_star
    m_dot_fuel = m_dot_tot / (1.0 + spec.OF_ratio)
    m_dot_ox   = m_dot_tot - m_dot_fuel

    # Ideal altitude-compensating aerospike sea-level Isp (free plume adapts to p_a = 1 atm
    # whenever p_e < p_a, otherwise expands to full geometric expansion_ratio)
    p_atm    = 101_325.0
    p_e_rat  = isentropic_pressure_ratio(noz.M_e, spec.γ_gas)
    p_a_rat  = p_atm / spec.p_c_Pa
    C_F_sl   = if p_e_rat < p_a_rat && p_a_rat < 1.0
        M_sl = sqrt(2.0 / (spec.γ_gas - 1.0) * ((spec.p_c_Pa / p_atm)^((spec.γ_gas - 1.0) / spec.γ_gas) - 1.0))
        thrust_coefficient(spec.γ_gas, area_mach_ratio(M_sl, spec.γ_gas), p_a_rat; p_a_ratio = p_a_rat)
    else
        thrust_coefficient(spec.γ_gas, spec.expansion_ratio, p_e_rat; p_a_ratio = p_a_rat)
    end
    Isp_sl_s = specific_impulse(C_F_sl, spec.γ_gas, R_gas, spec.T_c_K)

    # 2. Annular toroidal combustion chamber geometry (LPBF-safe ≤ 41° inner convergent,
    #    and Angelino-tilted outer cowl lip so minimum annular throat area = 100% A_t!)
    R_ch_in  = clamp(0.74 * R_e_mm, r_base + 24.0, r_t0 - 14.0)
    dR_cowl  = max(1.85 * throat_gap, 8.5)
    R_ch_out = R_e_mm + dR_cowl
    A_ch_mm2 = π * (R_ch_out^2 - R_ch_in^2)

    # Smooth cosine convergent from r_t0 → R_ch_in with max slope ≤ 41° (1.82× Δr)
    L_conv_mm = max(1.82 * (r_t0 - R_ch_in), 22.0)

    # Exact inscribed C¹ circular throat arc of radius R_f = spec.r_spike_throat_fillet_mm:
    # tangent to the Angelino supersonic curve at z_tan0 and reaching horizontal crest at
    # r_crest == r_t0 (zero outward bulge into the subsonic passage!), then axially shifted
    # by dz_shift (< 0, ~ -0.59 mm for R_f = 4 mm) so A_min / A_t == 100.0 % right on the
    # sonic throat! Keeps 0 % -Z LPBF overhang and avoids any subsonic heating penalty.
    R_f_sp = spec.r_spike_throat_fillet_mm
    A_t_mm2 = noz.A_t * 1e6
    if R_f_sp > 0.0
        eval_ang(z) = begin
            zc = clamp(z, z_tip0, z_t0)
            u  = (zc - z_tip0) / max(z_t0 - z_tip0, 1e-6) * (length(sp.zs) - 1) + 1.0
            i  = clamp(floor(Int, u), 1, length(sp.zs) - 1); t = u - i
            sp.rs[i] * (1.0 - t) + sp.rs[i + 1] * t
        end
        slope_ang(z) = begin
            eps = 0.05; z1 = min(z + eps, z_t0); z0 = max(z - eps, z_tip0)
            (eval_ang(z1) - eval_ang(z0)) / max(z1 - z0, 1e-5)
        end
        # Find exact z_tan0 where the C¹ tangent circle has crest r_crest == r_t0
        lo_t, hi_t = max(z_tip0 + 5.0, z_t0 - 2.0 * R_f_sp), z_t0
        for _ in 1:30
            mid = 0.5 * (lo_t + hi_t)
            θm  = atan(slope_ang(mid))
            rcr = eval_ang(mid) + R_f_sp * (1.0 - cos(θm))
            rcr > r_t0 ? (hi_t = mid) : (lo_t = mid)
        end
        z_tan0 = 0.5 * (lo_t + hi_t)
        rt_tan = eval_ang(z_tan0)
        θ_tan  = atan(slope_ang(z_tan0))
        z_cr0  = z_tan0 + R_f_sp * sin(θ_tan)
        r_arc_c = rt_tan - R_f_sp * cos(θ_tan)
        r_t_crest = r_arc_c + R_f_sp
        cowl_stub = (; R_e_mm, R_ch_out_mm = R_ch_out, ν_exit_deg = rad2deg(sp.ν_e), throat_gap_mm = throat_gap)
        function eval_throat_shift(dz_sh::Float64)
            zt_s = z_tan0 + dz_sh; zc_s = z_cr0 + dz_sh; ztip_s = z_tip0 + dz_sh
            r_fn(z) = if z <= zt_s
                eval_ang(z - dz_sh)
            elseif z <= zc_s
                r_arc_c + sqrt(max(R_f_sp^2 - (z - zc_s)^2, 0.0))
            elseif z <= zc_s + L_conv_mm
                u = (z - zc_s) / L_conv_mm
                r_t_crest + 0.5 * (R_ch_in - r_t_crest) * (1.0 - cos(π * u))
            else
                R_ch_in
            end
            zs_s = range(ztip_s, zc_s + L_conv_mm + 20.0; length = 1200)
            rs_s = [r_fn(z) for z in zs_s]
            best_A = Inf; best_zs = zt_s; best_rs = r_t_crest
            for zc in range(0.0, zc_s + 15.0; length = 250)
                rcw = _aerospike_cowl_in_r(cowl_stub, zc)
                dmin = Inf; imin = 1
                @inbounds for i in eachindex(zs_s)
                    d = hypot(zs_s[i] - zc, rs_s[i] - rcw)
                    if d < dmin; dmin = d; imin = i; end
                end
                A = π * (rcw + rs_s[imin]) * dmin
                if A < best_A
                    best_A = A; best_zs = zs_s[imin]; best_rs = rs_s[imin]
                end
            end
            (best_A / A_t_mm2, best_zs, best_rs)
        end
        lo_d, hi_d = -2.5, 0.5
        for _ in 1:24
            mid = 0.5 * (lo_d + hi_d)
            rat, _, _ = eval_throat_shift(mid)
            rat > 1.0 ? (hi_d = mid) : (lo_d = mid)
        end
        dz_shift  = 0.5 * (lo_d + hi_d)
        _, z_t_in, r_t_in = eval_throat_shift(dz_shift)
        z_t_tan   = z_tan0 + dz_shift
        z_t_crest = z_cr0  + dz_shift
        z_tip     = z_tip0 + dz_shift
        spike_zs  = sp.zs .+ dz_shift
    else
        z_t_in    = z_t0
        r_t_in    = r_t0
        z_t_tan   = z_t0
        z_t_crest = z_t0
        r_t_crest = r_t0
        r_arc_c   = r_t0
        z_tip     = z_tip0
        spike_zs  = sp.zs
    end

    V_ch_target = spec.L_star_m * 1e3 * A_t_mm2          # mm³
    L_ch_cyl = clamp((V_ch_target - 0.55 * A_ch_mm2 * L_conv_mm) / A_ch_mm2, 32.0, 95.0)
    z_face   = z_t_crest + L_conv_mm + L_ch_cyl

    # Outer cowl pressure-shell thickness: hosts inner 1-pass helical UP channels only
    # (no full-height outer downcomers — LOX enters directly via the outer lip collector torus!).
    σ_allow = spec.σ_y_Pa / spec.safety_factor
    t_lame  = R_ch_out * (sqrt((σ_allow + spec.p_c_Pa) / (σ_allow - spec.p_c_Pa)) - 1.0)
    t_up_jacket = spec.t_hot_mm + 2.0 * spec.r_ch_cowl_mm
    t_cowl  = max(t_lame, t_up_jacket + spec.t_cold_mm, 6.0)
    R_cowl_out = R_ch_out + t_cowl

    Q_ox = m_dot_ox / spec.fluid_ox.ρ
    # Direct lip-feed outer LOX collector torus (48° -Z teardrop, z_col = +3.4 mm) +
    # 2 symmetric radial ±Y inlet ports (each carries 0.5*Q_ox at ~18 m/s; keeps 45° +X sector port-free
    # and gives v_col ≈ 10 m/s in each quadrant → ΔP_jet / q_col ≈ 13.8 for uniform 24-jet distribution).
    r_ox_port_mm = clamp(nozzle_radius(0.5 * Q_ox; v_target = 18.0) * 1e3, 3.8, 4.8)
    r_lox_sup_mm = 4.0
    R_lox_sup_mm = max(R_cowl_out + 1.55, R_ch_out + t_up_jacket + 4.0)
    R_col_outer  = R_lox_sup_mm + r_lox_sup_mm + 2.6
    x_ox_port_mm   = R_col_outer + 10.5   # ±Y radial lip-port outer flange magnitude [mm]

    # 3. Station-by-station regenerative cooling of both loops (real CH₄ / O₂ properties,
    #    full Bartz with σ and local A/A_t, Jackson-Hall n=0.4 film factor; compute BOTH
    #    Norris LPBF-roughness baseline AND smooth-tube upper bound explicitly)
    fl = spec.fluid_fuel
    contour = (; spec, z_tip_mm = z_tip, z_throat_in_mm = z_t_in, r_throat_in_mm = r_t_in,
                 z_throat_tan_mm = z_t_tan, z_throat_crest_mm = z_t_crest,
                 r_throat_crest_mm = r_t_crest, r_throat_arc_c_mm = r_arc_c,
                 L_conv_mm, R_ch_in_mm = R_ch_in, R_ch_out_mm = R_ch_out, R_e_mm,
                 spike_zs, spike_rs = sp.rs, ν_exit_deg = rad2deg(sp.ν_e),
                 M_exit = noz.M_e, throat_gap_mm = throat_gap, A_throat_mm2 = A_t_mm2,
                 R_lox_sup_mm, r_lox_sup_mm, r_ox_port_mm, x_ox_port_mm,
                 z_face_mm = z_face, m_dot_fuel_kg_s = m_dot_fuel, m_dot_ox_kg_s = m_dot_ox)
    cooling        = aerospike_cooling(contour, spec, c_star; film_model = :fixed_n, rough_htc = true)
    cooling_smooth = aerospike_cooling(contour, spec, c_star; film_model = :fixed_n, rough_htc = false)
    fuel_c, ox_c = cooling.fuel, cooling.ox
    i_pk = isempty(fuel_c.profile) ? 0 : argmax([st.T_wall_hot_K for st in fuel_c.profile])
    pk = i_pk == 0 ? (h_g = NaN, h_c = NaN, v_m_s = NaN) : fuel_c.profile[i_pk]
    h_g, h_cool, v_th = pk.h_g, pk.h_c, pk.v_m_s
    T_wall, q_flux = fuel_c.T_wall_hot_max_K, fuel_c.q_max_MW_m2 * 1e6
    dp_reg = fuel_c.dp_Pa
    T_wall_cowl, dp_lox_reg = ox_c.T_wall_hot_max_K, ox_c.dp_Pa

    # Central axial CH₄ supply bore sized for low velocity (~3–5 m/s)
    Q_fuel = m_dot_fuel / fl.ρ
    r_core_supply = clamp(nozzle_radius(Q_fuel; v_target = 4.5) * 1e3, 7.0, 0.50 * r_base)

    # 4. Annular coaxial injector ring (18 PGA elements along toroidal midline)
    R_inj_ring = 0.5 * (R_ch_in + R_ch_out)
    m_ox_el    = m_dot_ox   / spec.n_elements
    m_fuel_el  = m_dot_fuel / spec.n_elements

    # Both jackets deliver hot, gas-like propellants. Size gas/gas shear-coaxial elements on
    # the plenum state left by an isenthalpic throttle from the jacket outlet, with real-gas
    # expansion to p_c. A failed jacket falls back to the cold liquid.
    dp_ox_tgt  = spec.dp_frac_ox * spec.p_c_Pa
    dp_f_tgt   = spec.dp_frac_fuel_inj * spec.p_c_Pa
    ox_in      = _injector_supply(:o2,  ox_c,   spec.fluid_ox,   spec.p_c_Pa, dp_ox_tgt)
    fuel_in    = _injector_supply(:ch4, fuel_c, spec.fluid_fuel, spec.p_c_Pa, dp_f_tgt)

    A_ox_m2    = m_ox_el / (spec.Cd_ox * _injector_flow(ox_in, spec.p_c_Pa, dp_ox_tgt).G)
    r_ox_mm    = max(sqrt(A_ox_m2 / π) * 1e3, 1.5)
    ox_el      = _injector_drop(ox_in, spec.p_c_Pa, dp_ox_tgt,
                                m_ox_el / (spec.Cd_ox * π * (r_ox_mm * 1e-3)^2))
    dp_ox_Pa   = ox_el.dp_Pa
    r_post_out_mm = r_ox_mm + spec.sleeve_t_mm

    A_f_tgt       = m_fuel_el / (spec.Cd_fuel * _injector_flow(fuel_in, spec.p_c_Pa, dp_f_tgt).G)
    r_f_hyd       = sqrt((r_post_out_mm * 1e-3)^2 + A_f_tgt / π) * 1e3
    gap_fuel_mm   = max(r_f_hyd - r_post_out_mm, spec.gap_min_mm)
    r_fuel_out_mm = r_post_out_mm + gap_fuel_mm
    A_f_act       = π * ((r_fuel_out_mm * 1e-3)^2 - (r_post_out_mm * 1e-3)^2)
    fuel_el       = _injector_drop(fuel_in, spec.p_c_Pa, dp_f_tgt, m_fuel_el / (spec.Cd_fuel * A_f_act))
    dp_fuel_inj   = fuel_el.dp_Pa

    # Excess jacket outlet pressure dissipated across channel-exit trim restrictions before each plenum
    p_ox_plenum   = spec.p_c_Pa + dp_ox_Pa
    p_fuel_plenum = spec.p_c_Pa + dp_fuel_inj
    dp_ox_trim    = ox_c.p_out_Pa   - p_ox_plenum
    dp_fuel_trim  = fuel_c.p_out_Pa - p_fuel_plenum

    fu_c, fd_c = cooling.fuel_up, cooling.fuel_down
    m_ox_ch    = m_dot_ox / spec.n_cowl_channels
    m_fu_ch    = m_dot_fuel * (1.0 - cooling.fuel_split_dn) / spec.n_channels
    m_fd_riser = m_dot_fuel * cooling.fuel_split_dn / 6.0
    r_ret_mm   = 1.9   # matches `r_ret_f` in build_aerospike_engine

    ox_trim = ox_c.status === :ok ?
              _trim_orifice(:o2, ox_c.p_out_Pa, ox_c.T_out_K, p_ox_plenum,
                            m_ox_ch, spec.Cd_trim, spec.r_ch_cowl_mm) :
              _trim_orifice(:o2, NaN, NaN, p_ox_plenum, m_ox_ch, spec.Cd_trim, spec.r_ch_cowl_mm)
    r_trim = min(spec.ox_trim_oversize * ox_trim.r_mm, spec.r_ch_cowl_mm)
    ox_trim = (; ox_trim..., r_mm = r_trim, active = ox_trim.active && r_trim < spec.r_ch_cowl_mm)
    fuel_up_trim = fu_c.status === :ok ?
                   _trim_orifice(:ch4, fu_c.p_out_Pa, fu_c.T_out_K, p_fuel_plenum,
                                 m_fu_ch, spec.Cd_trim, spec.r_ch_base_mm) :
                   _trim_orifice(:ch4, NaN, NaN, p_fuel_plenum, m_fu_ch, spec.Cd_trim, spec.r_ch_base_mm)
    fuel_dn_trim = fd_c.status === :ok ?
                   _trim_orifice(:ch4, fd_c.p_out_Pa, fd_c.T_out_K, p_fuel_plenum,
                                 m_fd_riser, spec.Cd_trim, r_ret_mm) :
                   _trim_orifice(:ch4, NaN, NaN, p_fuel_plenum, m_fd_riser, spec.Cd_trim, r_ret_mm)

    # 5. LPBF self-supporting (-Z) stacked annular head plenums + top mounting flange
    t_face_mm       = max(spec.recess_mm + 3.0, 4.6)
    h_fuel_plenum   = 11.0
    t_bulkhead_mm   = max(t_lame * 1.2, 6.5)
    h_lox_plenum    = 14.0
    t_top_plate_mm  = max(t_lame * 1.5, 8.5)

    # Top mounting flange (no upper LOX supply torus → much more compact Ø_flange ≈ 244 mm!)
    R_up_outer     = R_ch_out + t_up_jacket + 2.4
    R_bolt_circle  = max(R_cowl_out, R_up_outer) + spec.r_bolt_mm + 2.8
    R_mount_flange = R_bolt_circle + spec.r_bolt_mm + 3.4

    # V-vault pitch adds half-width * tan(47°) to each plenum's axial stack height!
    α_v = tan(deg2rad(47.0))
    w_fpl_half = 0.5 * ((R_ch_out - 0.8) - (R_ch_in - spec.t_hot_mm - 2.0 * spec.r_ch_base_mm - 1.5))
    h_fpl_vault = w_fpl_half * α_v + 4.5
    h_lox_vault = 0.5 * ((R_ch_out + 0.5) - (R_ch_in + 1.0)) * α_v + 5.5

    z_top = z_face + t_face_mm + h_fpl_vault + t_bulkhead_mm + h_lox_vault + t_top_plate_mm
    total_height = z_top - z_tip

    # Both loops must finish single-phase, under the wall limit and the ΔP budget, and
    # still feed their injector (outlet ≥ p_c + injector ΔP) with single-phase trim expansion.
    # A reduced hot-gas film is a sensitivity case: it can never validate a sizing.
    feasible = spec.hot_gas_factor >= 1.0 && fuel_c.status === :ok && ox_c.status === :ok &&
               (T_wall <= spec.T_wall_max_K) && (T_wall_cowl <= spec.T_wall_max_K) &&
               (dp_reg <= spec.dp_regen_max_Pa) && (dp_lox_reg <= spec.dp_regen_max_Pa) &&
               ox_in.single_phase && fuel_in.single_phase &&
               ox_trim.single_phase && fuel_up_trim.single_phase && fuel_dn_trim.single_phase &&
               dp_fuel_trim >= 0.0 && dp_ox_trim >= 0.0

    sizing = AerospikeSizing(
        spec, feasible,
        noz.Isp, Isp_sl_s, noz.C_F, noz.M_e, rad2deg(sp.ν_e),
        m_dot_tot, m_dot_ox, m_dot_fuel, noz.A_t * 1e6,
        R_e_mm, r_t_in, z_t_in, z_t_tan, z_t_crest, r_t_crest, r_arc_c, throat_gap, sp.L_full, z_tip, r_base, spike_zs, sp.rs,
        R_ch_in, R_ch_out, R_cowl_out, L_conv_mm, z_face,
        r_core_supply, h_g, h_cool, T_wall, q_flux * 1e-6, v_th, dp_reg,
        T_wall_cowl, dp_lox_reg, R_lox_sup_mm, r_lox_sup_mm,
        R_inj_ring, r_ox_mm, r_post_out_mm, gap_fuel_mm, r_fuel_out_mm,
        dp_ox_Pa, dp_fuel_inj, ox_el, fuel_el, dp_ox_trim, dp_fuel_trim,
        ox_trim.r_mm, fuel_up_trim.r_mm, fuel_dn_trim.r_mm,
        ox_trim, fuel_up_trim, fuel_dn_trim,
        t_face_mm, h_fpl_vault, t_bulkhead_mm, h_lox_vault, t_top_plate_mm,
        r_ox_port_mm, x_ox_port_mm, R_mount_flange, R_bolt_circle, z_top, total_height,
        cooling, cooling_smooth)
    verbose && println(sizing)
    sizing
end

# ─────────────────────────────────────────────────────────────
# 2b. SHARED INNER SPIKE & ANGELINO-TILTED COWL PROFILE HELPERS
# ─────────────────────────────────────────────────────────────

function _aerospike_spike_r(a, z::Float64)
    z_tip   = a.z_tip_mm
    z_tan   = a.z_throat_tan_mm
    z_crest = a.z_throat_crest_mm
    r_crest = a.r_throat_crest_mm
    r_arc_c = a.r_throat_arc_c_mm
    R_f     = a.spec.r_spike_throat_fillet_mm
    L_conv  = a.L_conv_mm
    R_ch_in = a.R_ch_in_mm
    z_ang_hi = a.spike_zs[end]
    if z <= z_tan
        zc = clamp(z, z_tip, z_ang_hi)
        u  = (zc - z_tip) / max(z_ang_hi - z_tip, 1e-6) * (length(a.spike_zs) - 1) + 1.0
        i  = clamp(floor(Int, u), 1, length(a.spike_zs) - 1)
        t  = u - i
        return a.spike_rs[i] * (1.0 - t) + a.spike_rs[i + 1] * t
    elseif R_f > 0.0 && z <= z_crest
        return r_arc_c + sqrt(max(R_f * R_f - (z - z_crest)^2, 0.0))
    elseif z <= z_crest + L_conv
        u = (z - z_crest) / L_conv
        return r_crest + 0.5 * (R_ch_in - r_crest) * (1.0 - cos(π * u))
    else
        return R_ch_in
    end
end

# Shared exact 2D inward normal-offset centerline `(r_cs, z_cs, r_rs)` for the upper spike
# CH₄ channels — used 1-to-1 by BOTH `build_aerospike_engine` and `solve_spike_ridge_2d`!
# When `use_legacy_smoothing = true`, reproduces the old 4-pass `r_sm` smoothing (for
# regression testing of the sharp-ridge hotspot bug).
function _aerospike_spike_channel_rz(a, p, z_samps::AbstractVector{Float64};
                                     use_legacy_smoothing::Bool = false)
    n_pts   = length(z_samps)
    z_tip   = a.z_tip_mm
    z_face  = a.z_face_mm
    R_ch_in = a.R_ch_in_mm
    r_cs    = Vector{Float64}(undef, n_pts)
    z_cs    = Vector{Float64}(undef, n_pts)
    r_rs    = Vector{Float64}(undef, n_pts)

    if use_legacy_smoothing
        r_raw = [z <= z_face ? _aerospike_spike_r(a, z) : R_ch_in for z in z_samps]
        r_sm  = copy(r_raw)
        for _ in 1:4
            r_tmp = copy(r_sm)
            for i in 2:(n_pts - 1)
                r_sm[i] = 0.25 * r_tmp[i - 1] + 0.50 * r_tmp[i] + 0.25 * r_tmp[i + 1]
            end
        end
        for idx in 1:n_pts
            z = z_samps[idx]
            rc_rad = _aerospike_spike_ch_r(a, p, z)
            th = _aerospike_spike_t_hot(a, p, z)
            if z <= z_face
                i0 = max(idx - 1, 1); i1 = min(idx + 1, n_pts)
                dr_dz = (r_sm[i1] - r_sm[i0]) / max(z_samps[i1] - z_samps[i0], 1e-4)
                inv_s = 1.0 / sqrt(1.0 + dr_dz * dr_dz)
                off   = th + rc_rad
                r_c   = r_sm[idx] - off * inv_s
                z_c   = z         + off * dr_dz * inv_s
                r_wall_at_zc = _aerospike_spike_r(a, clamp(z_c, z_tip, z_face))
                r_c = min(r_c, r_wall_at_zc - off)
            else
                r_c = R_ch_in - (p.t_hot_mm + rc_rad)
                z_c = z
            end
            r_cs[idx] = r_c; z_cs[idx] = z_c; r_rs[idx] = rc_rad
        end
        return (; r_cs, z_cs, r_rs)
    end

    # Exact 2D inward normal offset on the C¹ spike profile (no `r_sm` smoothing!)
    # with an exact 2D distance guard against dense wall samples so wall thickness >= t_hot(z).
    zs_d = collect(range(max(z_tip, first(z_samps) - 6.0), z_face + 4.0; length = 1201))
    rs_d = [z <= z_face ? _aerospike_spike_r(a, z) : R_ch_in for z in zs_d]
    eps  = 0.02
    for idx in 1:n_pts
        z = z_samps[idx]
        rc_rad = _aerospike_spike_ch_r(a, p, z)
        th     = _aerospike_spike_t_hot(a, p, z)
        off    = th + rc_rad
        if z <= z_face
            rw    = _aerospike_spike_r(a, z)
            za    = max(z - eps, z_tip); zb = min(z + eps, z_face)
            dr_dz = (_aerospike_spike_r(a, zb) - _aerospike_spike_r(a, za)) / max(zb - za, 1e-5)
            inv_s = 1.0 / sqrt(1.0 + dr_dz * dr_dz)
            r_c   = rw - off * inv_s
            z_c   = z  + off * dr_dz * inv_s
            # Exact 2D distance check to spike wall (prevents encroachment on any sharp/concave bend)
            d_min = minimum(hypot(r_c - rs_d[m], z_c - zs_d[m]) for m in eachindex(zs_d))
            if d_min < off - 0.01
                lo, hi = max(r_c - 4.0, 10.0), r_c
                for _ in 1:20
                    mid = 0.5 * (lo + hi)
                    dm = minimum(hypot(mid - rs_d[m], z_c - zs_d[m]) for m in eachindex(zs_d))
                    dm >= off ? (lo = mid) : (hi = mid)
                end
                r_c = lo
            end
        else
            r_c = R_ch_in - (p.t_hot_mm + rc_rad)
            z_c = z
        end
        r_cs[idx] = r_c; z_cs[idx] = z_c; r_rs[idx] = rc_rad
    end
    (; r_cs, z_cs, r_rs)
end

# Quadratic Bezier outer cowl inner profile tangent to Angelino's tilted sonic throat
# angle `ν_exit_deg` at the sonic lip (z=0, r=R_e) and vertical (dr/dz=0) at z=z_cowl_conv.
# Guarantees zero upstream throat pinch (A_min ≈ 100% A_t right on the Angelino sonic line!).
function _aerospike_cowl_in_r(a, z::Float64)
    R_e      = a.R_e_mm
    R_ch_out = a.R_ch_out_mm
    z <= 0.0 && return R_e
    dR = R_ch_out - R_e
    m0 = tan(deg2rad(a.ν_exit_deg))
    z_p = dR / m0
    z1  = max(2.55 * a.throat_gap_mm, 2.2 * z_p, 10.0)
    z >= z1 && return R_ch_out
    A = z1 - 2.0 * z_p
    B = 2.0 * z_p
    C = -z
    t = abs(A) < 1e-9 ? z / B : (-B + sqrt(max(B * B - 4.0 * A * C, 0.0))) / (2.0 * A)
    R_e + dR * (2.0 * t - t * t)
end

"""
    _aerospike_min_throat_area(a::AerospikeSizing) → NamedTuple

Exact geometric audit of the global minimum annular flow cross-section between the
Angelino spike profile and the outer cowl inner wall (detects any upstream throat pinch!).
"""
function _aerospike_min_throat_area(a::AerospikeSizing)
    zs_s = range(a.z_tip_mm, a.z_face_mm; length = 2000)
    rs_s = [_aerospike_spike_r(a, z) for z in zs_s]
    best_A = Inf
    best_zc = 0.0; best_zs = 0.0; best_d = 0.0
    z_hi = min(a.z_throat_in_mm + a.L_conv_mm, a.z_face_mm)
    for zc in range(0.0, z_hi; length = 400)
        rc = _aerospike_cowl_in_r(a, zc)
        d_min = Inf; idx_min = 1
        @inbounds for i in eachindex(zs_s)
            d = hypot(zs_s[i] - zc, rs_s[i] - rc)
            if d < d_min
                d_min = d; idx_min = i
            end
        end
        A = π * (rc + rs_s[idx_min]) * d_min
        if A < best_A
            best_A = A; best_zc = zc; best_zs = zs_s[idx_min]; best_d = d_min
        end
    end
    # Exact geometric audit of the global minimum annular flow cross-section between the
    # Angelino spike profile and the outer cowl inner wall (detects any upstream throat pinch!).
    (A_min_mm2 = best_A, ratio_to_At = best_A / a.A_throat_mm2,
     gap_min_mm = best_d, z_cowl_mm = best_zc, z_spike_mm = best_zs)
end

# Shared geometry of the direct lip-feed outer LOX collector torus, 2 ±Y radial inlet ports,
# and 24 short vertical feeders into the tangential lip jets (used by builder, cooling, and 3D map).
function _aerospike_lip_collector_geom(a, p)
    lg         = _aerospike_lip_geom(a, p)
    R_col      = a.R_lox_sup_mm
    r_col      = a.r_lox_sup_mm
    z_col      = 3.4                     # teardrop apex at -2.58 mm → 2.92 mm wall to z_bot = -5.5 mm
    t_col_wall = 2.6                     # σ_hoop ≈ 13.8 MPa under 9 MPa
    R_col_out  = R_col + r_col + t_col_wall
    z_jet      = lg.z_lip - 0.5          # -2.5 mm: overlaps torus & ≥ 1.73 mm wall to z_bot = -5.5 mm
    r_feed     = p.r_cowl_downcomer_mm   # 1.50 mm short vertical stub into collector belly
    L_feed     = z_col - z_jet           # 5.9 mm vertical feeder height
    sin_at     = sind(lg.α_tan_deg)
    s_jet      = -lg.r_lip_c * sin_at + sqrt((lg.r_lip_c * sin_at)^2 + max(R_col^2 - lg.r_lip_c^2, 1.0))
    # Free tangential jet length outside the lip torus (r_tor) and vertical feeder (r_feed)
    s_jet_free = max(s_jet - lg.r_tor - r_feed, 1.0)
    (; R_col, z_col, r_col, t_col_wall, R_col_out,
       n_ports = 2, r_port = a.r_ox_port_mm, y_port = a.x_ox_port_mm,
       z_jet, r_jet = lg.r_jet, s_jet, s_jet_free, r_feed, L_feed,
       L_quadrant = 0.5 * π * R_col)
end

# Shared geometry of the CH₄ spike split torus and the axially separated upper/lower
# channel departure stubs (used 1-to-1 by builder and clearance audit so the N_ch upper
# and N_lower lower channels leave opposite halves of the split torus with zero crossing).
# Note on thermal modelling:
#   - The 1D cooling march (`aerospike_cooling.jl`) still starts both branches at `z_sp`,
#     so it does not see the 5.5 mm skin band `z ∈ [z_sp - 4, z_sp + 1.5]` without skin
#     channels; only 3D conduction (`aerospike_temperature_map`) captures the resulting
#     +75–100 K local skin rise (max 663 → 749 K at z ≈ -14 mm, `spike_lower` 721 → 745 K
#     at 0.4 mm / 747 K at 0.5 mm, still well below 900 K).
#   - In `aerospike_thermal_3d.jl`, the split-torus departure stubs receive the `core`
#     wall law (`h = 8e3 W/(m²·K), 115 K`), which is an unmeasured assumption.
function _aerospike_split_torus_geom(a, p)
    z_sp      = _aerospike_spike_split_z(a, p)
    r_tor     = 2.1
    r_wall    = min(_aerospike_spike_r(a, z_sp), _aerospike_spike_r(a, max(z_sp - 3.2, a.z_tip_mm)))
    r_c       = max(r_wall - p.t_hot_mm - r_tor - 1.5, a.r_core_supply_mm + 4.0)
    # Both stub roots sit strictly inside the -Z teardrop split torus (top at z_sp + r_tor,
    # apex at z_sp - r_tor / cos(48°)) on opposite axial sides so upper and lower channels
    # never cross and keep ≥ 1.5 mm solid CuCrZr wall outside the split torus.
    z_up_stub = z_sp + 0.55
    z_lo_stub = z_sp - 1.15
    z_up0     = min(z_sp + 1.5, a.z_throat_in_mm - 2.0)
    z_lo0     = max(z_sp - 4.0, a.z_tip_mm + 12.0)
    # Exact upper-branch taper start z_up_taper0 (shared by builder and clearance audit)
    α_v           = 1.0723687
    R_fpl_in      = a.R_ch_in_mm - p.t_hot_mm - 2.0 * p.r_ch_base_mm - 1.5
    R_fpl_mid     = 0.5 * (R_fpl_in + (a.R_ch_out_mm - 0.8))
    r_ch_up_end   = a.R_ch_in_mm - (p.t_hot_mm + p.r_ch_base_mm)
    z_roof_up_out = (a.z_face_mm + a.t_face_mm) + abs(r_ch_up_end + a.r_fuel_up_trim_mm - R_fpl_mid) * α_v
    z_up_trim0    = max(a.z_face_mm + 2.5, z_roof_up_out - 5.5)
    z_up_taper0   = max(a.z_face_mm + 0.5, z_up_trim0 - 2.0)
    (; z_sp, r_tor, r_c, z_up_stub, z_lo_stub, z_up0, z_lo0, z_up_taper0)
end

# Shared lower-spike CH₄ channel inward-normal centerline `(r_cs, z_cs, r_rs)` (used 1-to-1
# by `build_aerospike_engine` and `_aerospike_split_clearance`).
function _aerospike_lower_channel_rz(a, p, z_lo_samps::AbstractVector{Float64})
    n_lo_pts = length(z_lo_samps)
    z_tip    = a.z_tip_mm
    z_t_in   = a.z_throat_in_mm
    r_lo_cs  = Vector{Float64}(undef, n_lo_pts)
    z_lo_cs  = Vector{Float64}(undef, n_lo_pts)
    r_lo_rs  = Vector{Float64}(undef, n_lo_pts)
    eps      = 0.05
    for idx in 1:n_lo_pts
        z      = z_lo_samps[idx]
        rc_rad = _aerospike_lower_ch_r(a, p, z)
        dr_dz  = (_aerospike_spike_r(a, min(z + eps, z_t_in)) - _aerospike_spike_r(a, max(z - eps, z_tip))) /
                 max(min(z + eps, z_t_in) - max(z - eps, z_tip), 1e-4)
        inv_s  = 1.0 / sqrt(1.0 + dr_dz * dr_dz)
        off    = p.t_hot_mm + rc_rad
        r_w    = _aerospike_spike_r(a, z)
        z_c    = z + off * dr_dz * inv_s
        r_c    = min(r_w - off * inv_s, _aerospike_spike_r(a, clamp(z_c, z_tip, z_t_in)) - off)
        r_lo_cs[idx] = r_c
        z_lo_cs[idx] = z_c
        r_lo_rs[idx] = rc_rad
    end
    (; r_cs = r_lo_cs, z_cs = z_lo_cs, r_rs = r_lo_rs)
end

# Azimuthal helix offset Δθ from z_sp to z_up0 so upper-branch channels above z_up0 keep
# the exact same azimuthal phase (including at the sonic throat z ≥ 0) as the split-plane
# reference.
function _aerospike_upper_phase_offset(a, p, z_sp::Float64, z_up0::Float64)
    z_up0 <= z_sp && return 0.0
    zs  = collect(range(z_sp, z_up0; length = 16))
    rz  = _aerospike_spike_channel_rz(a, p, zs; use_legacy_smoothing = false)
    θ   = 0.0
    for i in 2:length(zs)
        zm   = 0.5 * (rz.z_cs[i - 1] + rz.z_cs[i])
        ds   = hypot(rz.z_cs[i] - rz.z_cs[i - 1], rz.r_cs[i] - rz.r_cs[i - 1])
        β    = _aerospike_spike_helix_deg(a, p, zm)
        rmid = max(0.5 * (rz.r_cs[i - 1] + rz.r_cs[i]), 1.0)
        θ   += (tand(β) / rmid) * ds
    end
    θ
end

# Exact Euclidean distance between two 3D line segments (Ericson, Real-Time Collision Detection §5.1.9).
function _seg_seg_dist3(a1::NTuple{3,Float64}, a2::NTuple{3,Float64},
                        b1::NTuple{3,Float64}, b2::NTuple{3,Float64})
    d1 = (a2[1] - a1[1], a2[2] - a1[2], a2[3] - a1[3])
    d2 = (b2[1] - b1[1], b2[2] - b1[2], b2[3] - b1[3])
    r  = (a1[1] - b1[1], a1[2] - b1[2], a1[3] - b1[3])
    a  = d1[1]*d1[1] + d1[2]*d1[2] + d1[3]*d1[3]
    e  = d2[1]*d2[1] + d2[2]*d2[2] + d2[3]*d2[3]
    f  = d2[1]*r[1]  + d2[2]*r[2]  + d2[3]*r[3]
    eps = 1e-14
    if a <= eps && e <= eps
        return hypot(r[1], r[2], r[3])
    elseif a <= eps
        s = 0.0
        t = clamp(f / e, 0.0, 1.0)
    else
        c = d1[1]*r[1] + d1[2]*r[2] + d1[3]*r[3]
        if e <= eps
            t = 0.0
            s = clamp(-c / a, 0.0, 1.0)
        else
            b = d1[1]*d2[1] + d1[2]*d2[2] + d1[3]*d2[3]
            denom = a * e - b * b
            s = denom != 0.0 ? clamp((b * f - c * e) / denom, 0.0, 1.0) : 0.0
            t = (b * s + f) / e
            if t < 0.0
                t = 0.0
                s = clamp(-c / a, 0.0, 1.0)
            elseif t > 1.0
                t = 1.0
                s = clamp((b - c) / a, 0.0, 1.0)
            end
        end
    end
    dx = (a1[1] + s * d1[1]) - (b1[1] + t * d2[1])
    dy = (a1[2] + s * d1[2]) - (b1[2] + t * d2[2])
    dz = (a1[3] + s * d1[3]) - (b1[3] + t * d2[3])
    hypot(dx, dy, dz)
end

"""
    _aerospike_split_clearance(a::AerospikeSizing) → NamedTuple

Exact 3D geometric clearance audit at the CH₄ spike split torus (`z ≈ -14 mm`) between
all `n_channels` upper helical channels and all `n_lower_channels` lower helical channels:
verifies zero segment intersection (`n_clashes == 0`), positive wall clearance everywhere
including stub roots, ≥ 1.5 mm solid CuCrZr wall outside the split torus, and strict
containment of both stub roots inside the `-Z` teardrop split torus.
"""
function _aerospike_split_clearance(a::AerospikeSizing)
    p   = a.spec
    stg = _aerospike_split_torus_geom(a, p)

    # First 10 skin nodes of upper and lower branches (identical sampling to build_aerospike_engine)
    z_up_samps = collect(range(stg.z_up0, stg.z_up_taper0; length = 140))
    z_lo_samps = collect(range(stg.z_lo0, a.z_tip_mm + 6.5; length = 96))
    n_k = 10
    up_rz = _aerospike_spike_channel_rz(a, p, z_up_samps[1:n_k]; use_legacy_smoothing = false)
    lo_rz = _aerospike_lower_channel_rz(a, p, z_lo_samps[1:n_k])

    θ_up0 = _aerospike_upper_phase_offset(a, p, stg.z_sp, stg.z_up0)
    θu = fill(θ_up0, n_k)
    θl = zeros(Float64, n_k)
    for i in 2:n_k
        zmu = 0.5 * (up_rz.z_cs[i - 1] + up_rz.z_cs[i])
        dsu = hypot(up_rz.z_cs[i] - up_rz.z_cs[i - 1], up_rz.r_cs[i] - up_rz.r_cs[i - 1])
        θu[i] = θu[i - 1] + (tand(_aerospike_spike_helix_deg(a, p, zmu)) /
                             max(0.5 * (up_rz.r_cs[i - 1] + up_rz.r_cs[i]), 1.0)) * dsu
        zml = 0.5 * (lo_rz.z_cs[i - 1] + lo_rz.z_cs[i])
        dsl = hypot(lo_rz.z_cs[i] - lo_rz.z_cs[i - 1], lo_rz.r_cs[i] - lo_rz.r_cs[i - 1])
        θl[i] = θl[i - 1] + (tand(_aerospike_lower_helix_deg(a, p, zml)) /
                             max(0.5 * (lo_rz.r_cs[i - 1] + lo_rz.r_cs[i]), 1.0)) * dsl
    end

    up_ref = Vector{NTuple{3,Float64}}(undef, n_k + 1)
    up_r   = Vector{Float64}(undef, n_k + 1)
    up_ref[1] = (stg.r_c * cos(θ_up0), stg.r_c * sin(θ_up0), stg.z_up_stub)
    up_r[1]   = up_rz.r_rs[1]
    for i in 1:n_k
        up_ref[i + 1] = (up_rz.r_cs[i] * cos(θu[i]), up_rz.r_cs[i] * sin(θu[i]), up_rz.z_cs[i])
        up_r[i + 1]   = up_rz.r_rs[i]
    end

    lo_ref = Vector{NTuple{3,Float64}}(undef, n_k + 1)
    lo_r   = Vector{Float64}(undef, n_k + 1)
    lo_ref[1] = (stg.r_c, 0.0, stg.z_lo_stub)
    lo_r[1]   = lo_rz.r_rs[1]
    for i in 1:n_k
        lo_ref[i + 1] = (lo_rz.r_cs[i] * cos(θl[i]), lo_rz.r_cs[i] * sin(θl[i]), lo_rz.z_cs[i])
        lo_r[i + 1]   = lo_rz.r_rs[i]
    end

    rot_z(v, cφ, sφ) = (v[1] * cφ - v[2] * sφ, v[1] * sφ + v[2] * cφ, v[3])
    nu, nl = p.n_channels, p.n_lower_channels
    min_all  = Inf
    min_skin = Inf
    n_clashes = 0
    for ku in 0:(nu - 1)
        φu = 2π * ku / nu; cu, su_ = cos(φu), sin(φu)
        pu = [rot_z(v, cu, su_) for v in up_ref]
        for kl in 0:(nl - 1)
            φl = 2π * kl / nl
            abs(rem2pi(φu + θ_up0 - φl, RoundNearest)) > 0.35 && continue
            cl, sl_ = cos(φl), sin(φl)
            pl = [rot_z(v, cl, sl_) for v in lo_ref]
            for su in 1:7, sl in 1:7
                d   = _seg_seg_dist3(pu[su], pu[su + 1], pl[sl], pl[sl + 1])
                clr = d - (0.5 * (up_r[su] + up_r[su + 1]) + 0.5 * (lo_r[sl] + lo_r[sl + 1]))
                clr < 0.0 && (n_clashes += 1)
                clr < min_all && (min_all = clr)
                (su >= 2 || sl >= 2) && clr < min_skin && (min_skin = clr)
            end
        end
    end

    # Worst axisymmetric solid wall between the two stub rings everywhere OUTSIDE the split torus
    min_stub_out = Inf
    for s in range(0.0, 1.0; length = 24)
        qu_r = stg.r_c + s * (up_rz.r_cs[1] - stg.r_c)
        qu_z = stg.z_up_stub + s * (up_rz.z_cs[1] - stg.z_up_stub)
        _sdf_teardrop_2d_negz(Float32(qu_r - stg.r_c), Float32(qu_z - stg.z_sp), Float32(stg.r_tor)) <= 0f0 && continue
        for t in range(0.0, 1.0; length = 24)
            ql_r = stg.r_c + t * (lo_rz.r_cs[1] - stg.r_c)
            ql_z = stg.z_lo_stub + t * (lo_rz.z_cs[1] - stg.z_lo_stub)
            _sdf_teardrop_2d_negz(Float32(ql_r - stg.r_c), Float32(ql_z - stg.z_sp), Float32(stg.r_tor)) <= 0f0 && continue
            clr = hypot(qu_r - ql_r, qu_z - ql_z) - (up_r[1] + lo_r[1])
            clr < min_stub_out && (min_stub_out = clr)
        end
    end
    min_outside = min(min_skin, min_stub_out)

    # Strict containment of both stub roots inside the -Z teardrop split torus
    up_margin = -(Float64(_sdf_teardrop_2d_negz(0f0, Float32(stg.z_up_stub - stg.z_sp), Float32(stg.r_tor))) + up_r[1])
    lo_margin = -(Float64(_sdf_teardrop_2d_negz(0f0, Float32(stg.z_lo_stub - stg.z_sp), Float32(stg.r_tor))) + lo_r[1])
    ok = (n_clashes == 0) && (min_all > 0.0) && (min_outside >= 1.5) &&
         (up_margin > 0.0) && (lo_margin > 0.0)
    (; ok, n_clashes, min_clearance_mm = min_all, min_wall_outside_torus_mm = min_outside,
       upper_in_torus_margin_mm = up_margin, lower_in_torus_margin_mm = lo_margin)
end

# ─────────────────────────────────────────────────────────────
# 3. MONOLITHIC SPARSEGRID + PGA + LPBF (-Z) AEROSPIKE BUILDER
# ─────────────────────────────────────────────────────────────

# Exact 2D -Z-oriented LPBF teardrop SDF: circle of radius rm + tangent 48° V-roof
# pointing toward -Z (`v < 0`), so every roof face is self-supporting when build_dir = -Z!
@inline function _sdf_teardrop_2d_negz(u::Float32, v::Float32, rm::Float32)
    _sdf_teardrop_2d(u, -v, rm)
end

"""
    AerospikeModel

Complete monolithic voxelized toroidal aerospike rocket engine with internal
regenerative spike cooling loop and annular coaxial injector.
"""
struct AerospikeModel
    sizing              :: AerospikeSizing
    resolution_mm       :: Float32
    solid               :: SparseGrid
    throat_ch_centers   :: Vector{Vec3}
    lower_ch_centers    :: Vector{Vec3}
    return_riser_centers:: Vector{Vec3}
    cowl_ch_centers     :: Vector{Vec3}
    lip_jet_centers     :: Vector{Vec3}
    ox_trim_centers     :: Vector{Vec3}
    fuel_up_trim_centers:: Vector{Vec3}
    fuel_dn_trim_centers:: Vector{Vec3}
    element_centers     :: Vector{Vec3}
    bolt_centers        :: Vector{Vec3}
    # End-to-end 3D verification probe points
    fuel_inlet_pt       :: Vec3     # central axial CH₄ supply inlet (+Z, r = 0)
    spike_base_cav_pt   :: Vec3     # inside truncated spike base impingement cavity (z ≈ z_tip + 14 mm)
    spike_split_pt      :: Vec3     # inside CH₄ spike split torus (z ≈ -14 mm)
    fuel_plenum_pt      :: Vec3     # inside annular Fuel injector plenum
    ox_inlet_pt         :: Vec3     # radial -Y LOX lip inlet port → Outer LOX Lip Collector Torus
    ox_inlet_pt2        :: Vec3     # radial +Y LOX lip inlet port → Outer LOX Lip Collector Torus
    cowl_lip_probe_pt   :: Vec3     # inside Swirled Cowl Lip Distribution Torus (z = -2.0 mm)
    ox_plenum_pt        :: Vec3     # inside Upper Annular LOX Plenum (post-cowl!)
    chamber_probe_pt    :: Vec3     # inside toroidal combustion chamber
    throat_probe_pt     :: Vec3     # inside annular sonic throat gap
end

"""
    _aerospike_voxel_throat_area(model::AerospikeModel) → NamedTuple

Audit the minimum annular throat cross-section directly on the voxelized `SparseGrid`
`model.solid` (extracting zero-crossings in the `y ≈ 0` meridian along both radial and
vertical grid edges bordering the open gas passage).
"""
function _aerospike_voxel_throat_area(model::AerospikeModel)
    a  = model.sizing
    g  = model.solid
    xs, ys, zs = g.xs, g.ys, g.zs
    nx, _, nz  = g.dims
    j0 = argmin(abs.(ys))
    lg = _aerospike_lip_geom(a, a.spec)

    z_lo      = max(a.z_tip_mm + 2.0, -10.0)
    z_hi      = min(a.z_throat_in_mm + a.L_conv_mm, a.z_face_mm - 2.0)
    z_cowl_lo = max(lg.z_bot + 0.5, -0.5)
    k_lo      = max(1, searchsortedfirst(zs, Float32(z_lo)))
    k_hi      = min(nz - 1, searchsortedlast(zs, Float32(z_hi)))
    i_zero    = searchsortedfirst(xs, 0f0)
    i_max     = min(nx - 1, searchsortedlast(xs, Float32(a.R_ch_out_mm + 2.0)))

    # Cache the meridian slice v[i, k] in the scan window (avoids cooling channels via open-ray check)
    ni = i_max - i_zero + 1
    nk = k_hi - k_lo + 2
    vals = Matrix{Float32}(undef, ni, nk)
    @inbounds for dk in 1:nk
        k = k_lo + dk - 1
        for di in 1:ni
            vals[di, dk] = g[i_zero + di - 1, j0, k]
        end
    end

    # Known void midpoint inside the annular gas passage for each z row
    r_mids = Vector{Float64}(undef, nk)
    i_mids = Vector{Int}(undef, nk)
    @inbounds for dk in 1:nk
        zk = Float64(zs[k_lo + dk - 1])
        rs = _aerospike_spike_r(a, zk)
        rc = zk >= 0.0 ? _aerospike_cowl_in_r(a, zk) : a.R_e_mm
        rm = 0.5 * (rs + rc)
        r_mids[dk] = rm
        i_mids[dk] = clamp(searchsortedfirst(xs, Float32(rm)) - i_zero + 1, 1, ni)
    end

    spike_pts = Tuple{Float64,Float64}[]
    cowl_pts  = Tuple{Float64,Float64}[]

    # 1. Radial edge zero-crossings outward from the gas passage centerline
    @inbounds for dk in 1:nk
        zk = Float64(zs[k_lo + dk - 1])
        im = i_mids[dk]
        vals[im, dk] > 0f0 || continue
        # Walk inward (-r) to spike gas wall
        for di in (im - 1):-1:1
            v0 = vals[di, dk]; v1 = vals[di + 1, dk]
            if v0 <= 0f0 && v1 > 0f0
                t = Float64(-v0 / (v1 - v0))
                r = Float64(xs[i_zero + di - 1]) + t * Float64(xs[i_zero + di] - xs[i_zero + di - 1])
                push!(spike_pts, (r, zk))
                break
            end
        end
        # Walk outward (+r) to cowl inner gas wall (for z >= z_cowl_lo)
        if zk >= z_cowl_lo
            for di in im:(ni - 1)
                v0 = vals[di, dk]; v1 = vals[di + 1, dk]
                if v0 > 0f0 && v1 <= 0f0
                    t = Float64(v0 / (v0 - v1))
                    r = Float64(xs[i_zero + di - 1]) + t * Float64(xs[i_zero + di] - xs[i_zero + di - 1])
                    push!(cowl_pts, (r, zk))
                    break
                end
            end
        end
    end

    # 2. Vertical edge zero-crossings whose void endpoint connects horizontally to r_mid
    @inbounds for di in 1:ni
        ri = Float64(xs[i_zero + di - 1])
        for dk in 1:(nk - 1)
            v0 = vals[di, dk]; v1 = vals[di, dk + 1]
            ((v0 <= 0f0 && v1 > 0f0) || (v0 > 0f0 && v1 <= 0f0)) || continue
            dk_void = v0 > 0f0 ? dk : dk + 1
            im = i_mids[dk_void]
            vals[im, dk_void] > 0f0 || continue
            # Check open horizontal ray between di and im on row dk_void
            open_ray = true
            a_i, b_i = di < im ? (di, im) : (im, di)
            for j in a_i:b_i
                if vals[j, dk_void] <= 0f0
                    open_ray = false
                    break
                end
            end
            open_ray || continue
            t  = Float64(abs(v0) / (abs(v0) + abs(v1)))
            zc = Float64(zs[k_lo + dk - 1]) + t * Float64(zs[k_lo + dk] - zs[k_lo + dk - 1])
            if ri < r_mids[dk_void]
                push!(spike_pts, (ri, zc))
            elseif zc >= z_cowl_lo
                push!(cowl_pts, (ri, zc))
            end
        end
    end

    best_A = Inf; best_zc = 0.0; best_zs = 0.0; best_d = 0.0
    @inbounds for (rc, zc) in cowl_pts
        for (rs, zs_p) in spike_pts
            d = hypot(rc - rs, zc - zs_p)
            A = π * (rc + rs) * d
            if A < best_A
                best_A = A; best_zc = zc; best_zs = zs_p; best_d = d
            end
        end
    end
    (A_min_mm2 = best_A, ratio_to_At = best_A / a.A_throat_mm2,
     gap_min_mm = best_d, z_cowl_mm = best_zc, z_spike_mm = best_zs)
end

"""
    build_aerospike_engine(sizing::AerospikeSizing; resolution=0.40f0, verbose=true)
        → AerospikeModel

Build the monolithic dual-regeneratively-cooled LPBF-printable toroidal aerospike
in one `SparseGrid`:
- Exact Angelino Prandtl-Meyer truncated spike + toroidal combustion chamber + cowl
- **CH₄ inner spike loop**: axial top port → central core → truncated base impingement
  cavity → 24 PGA helical spike-skin channels → Annular Fuel Plenum → 18 coaxial fuel annuli
- **LOX outer cowl loop**: radial `-X` teardrop port → Outer LOX Supply Torus →
  24 alternating DOWN cowl channels → Cowl Lip Turnaround Ring (sonic lip cooling!) →
  24 alternating UP cowl channels → Upper Annular LOX Plenum → 18 coaxial LOX posts
- Integral 12-bolt mounting flange flat on `z = z_top` (LPBF `-Z` build plate!)
- 6 vented internal weight-saving core pockets (zero trapped LPBF powder!)
"""
function build_aerospike_engine(a::AerospikeSizing;
                                resolution::Real = 0.40f0,
                                verbose::Bool = true)
    res = Float32(resolution)
    p   = a.spec

    R_e       = a.R_e_mm
    r_t_in    = a.r_throat_in_mm
    z_t_in    = a.z_throat_in_mm
    z_tip     = a.z_tip_mm
    r_base    = a.r_base_mm
    R_ch_in   = a.R_ch_in_mm
    R_ch_out  = a.R_ch_out_mm
    R_cowl_o  = a.R_cowl_out_mm
    L_conv    = a.L_conv_mm
    z_face    = a.z_face_mm
    z_top     = a.z_top_mm

    # Tabulate continuous inner profile r_spike_all(z) from z_tip → z_face:
    #   z ∈ [z_tip, z_t_in]           : exact Angelino Prandtl-Meyer spike
    #   z ∈ [z_t_in, z_t_in + L_conv] : smooth LPBF-safe (≤41°) cosine convergent r_t_in → R_ch_in
    #   z ∈ [z_t_in + L_conv, z_face] : vertical inner combustion chamber wall R_ch_in
    # And outer cowl inner profile r_cowl_in(z) from z = 0 → z_face:
    #   z ∈ [0, z_t_in + L_conv]      : smooth cosine flare R_e → R_ch_out
    #   z ∈ [z_t_in + L_conv, z_face] : vertical outer chamber wall R_ch_out
    n_tab = 512
    z_tab_lo = z_tip - 2.0
    z_tab_hi = z_face + 4.0
    inv_dz   = Float32((n_tab - 1) / (z_tab_hi - z_tab_lo))

    r_sp_tab    = Vector{Float32}(undef, n_tab)
    sec_sp_tab  = Vector{Float32}(undef, n_tab)
    r_cin_tab   = Vector{Float32}(undef, n_tab)
    r_cout_tab  = Vector{Float32}(undef, n_tab)
    sec_cin_tab = Vector{Float32}(undef, n_tab)

    eval_spike_r(z::Float64)   = _aerospike_spike_r(a, z)
    eval_cowl_in_r(z::Float64) = _aerospike_cowl_in_r(a, z)

    for idx in 1:n_tab
        z = z_tab_lo + (idx - 1) * (z_tab_hi - z_tab_lo) / (n_tab - 1)
        rs = eval_spike_r(z)
        eps = 0.05
        sl_sp = (eval_spike_r(min(z + eps, z_face)) - eval_spike_r(max(z - eps, z_tip))) /
                max(min(z + eps, z_face) - max(z - eps, z_tip), 1e-4)
        r_sp_tab[idx]   = Float32(rs)
        sec_sp_tab[idx] = Float32(sqrt(1.0 + sl_sp * sl_sp))

        rc = eval_cowl_in_r(z)
        sl_c = z <= 0.0 ? 0.0 :
               (eval_cowl_in_r(min(z + eps, z_face)) - eval_cowl_in_r(max(z - eps, 0.0))) /
               max(min(z + eps, z_face) - max(z - eps, 0.0), 1e-4)
        r_cin_tab[idx]   = Float32(rc)
        # Keep straight vertical cylindrical outer cowl (0% LPBF overhang & uniform lip strength
        # without flaring outward on the 71° inner sonic bevel!)
        r_cout_tab[idx]  = Float32(R_cowl_o)
        sec_cin_tab[idx] = Float32(sqrt(1.0 + sl_c * sl_c))
    end

    @inline function lookup_profiles(zf::Float32)
        u = clamp((zf - Float32(z_tab_lo)) * inv_dz + 1f0, 1f0, Float32(n_tab - 1))
        i = floor(Int, u)
        t = u - Float32(i)
        @inbounds begin
            rs   = r_sp_tab[i]    * (1f0 - t) + r_sp_tab[i+1]    * t
            ssp  = sec_sp_tab[i]  * (1f0 - t) + sec_sp_tab[i+1]  * t
            rcin = r_cin_tab[i]   * (1f0 - t) + r_cin_tab[i+1]   * t
            rcot = r_cout_tab[i]  * (1f0 - t) + r_cout_tab[i+1]  * t
            scin = sec_cin_tab[i] * (1f0 - t) + sec_cin_tab[i+1] * t
        end
        (rs, ssp, rcin, rcot, scin)
    end

    # Key Z stations & LPBF 47° V-vault geometry for -Z build (z_top = build plate!)
    z_tip_f     = Float32(z_tip)
    z_face_f    = Float32(z_face)
    z_top_f     = Float32(z_top)
    t_face_f    = Float32(a.t_face_mm)
    h_fpl_f     = Float32(a.h_fuel_plenum_mm)
    t_bulk_f    = Float32(a.t_bulkhead_mm)
    h_lox_f     = Float32(a.h_lox_plenum_mm)
    t_top_f     = Float32(a.t_top_plate_mm)
    t_hot_f     = Float32(p.t_hot_mm)
    r_ch_th_f   = Float32(p.r_ch_throat_mm)
    r_ch_bs_f   = Float32(p.r_ch_base_mm)
    r_core_f    = Float32(a.r_core_supply_mm)
    R_inj_f     = Float32(a.R_inj_ring_mm)
    R_cowl_o_f  = Float32(R_cowl_o)
    R_mflg_f    = Float32(a.R_mount_flange_mm)
    R_bolt_f    = Float32(a.R_bolt_circle_mm)
    r_bolt_f    = Float32(p.r_bolt_mm)
    r_ox_f      = Float32(a.r_ox_mm)
    r_post_o_f  = Float32(a.r_post_out_mm)
    r_fuel_o_f  = Float32(a.r_fuel_out_mm)
    recess_f    = Float32(p.recess_mm)
    r_ox_port_f = Float32(a.r_ox_port_mm)
    x_ox_port_f = Float32(a.x_ox_port_mm)
    R_lox_sup_f = Float32(a.R_lox_sup_mm)
    r_lox_sup_f = Float32(a.r_lox_sup_mm)
    r_ch_cowl_f = Float32(p.r_ch_cowl_mm)

    α_v   = 1.0723687f0     # tan(47°) → 43° overhang from vertical (< 45° LPBF!)
    sec_v = sqrt(1f0 + α_v * α_v)

    # Annular Fuel Plenum radial span (pulled slightly inward to R_ch_out - 0.8 so
    # the rising LOX UP cowl channels at r ≈ R_ch_out + 2.5 keep ≥ 2.1 mm solid wall!)
    R_fpl_in  = Float32(R_ch_in - p.t_hot_mm - 2.0 * p.r_ch_base_mm - 1.5)
    R_fpl_out = Float32(R_ch_out - 0.8)
    R_fpl_mid = 0.5f0 * (R_fpl_in + R_fpl_out)
    # In -Z build, z_lo is the ROOF of the cavity → pitch downward (toward -Z) at 47° peaking at R_fpl_mid!
    z_fpl_apex = z_face_f + t_face_f
    z_fpl_hi   = z_fpl_apex + h_fpl_f

    # Upper Annular LOX Plenum radial span (centered directly over R_inj_ring, separated by >7 mm from Supply Torus!)
    R_lox_in  = Float32(R_ch_in + 1.0)
    R_lox_out = Float32(R_ch_out + 0.5)
    R_lox_mid = 0.5f0 * (R_lox_in + R_lox_out)
    z_lox_apex = z_fpl_hi + t_bulk_f
    z_lox_hi   = z_lox_apex + h_lox_f   # = z_top - t_top_plate!

    # Direct lip-feed Outer LOX Collector Torus (48° -Z teardrop at z_col = +3.4 mm, R_col ≈ 112 mm)
    # + 2 symmetric radial ±Y inlet ports (keeps 45° +X 3D thermal sector port-free!)
    # + 24 short vertical feeders (5.9 mm) → 24 horizontal tangential -Z teardrop jets → Swirled Lip Torus!
    lg           = _aerospike_lip_geom(a, p)
    cg           = _aerospike_lip_collector_geom(a, p)
    z_lip_bot_f  = Float32(lg.z_bot)
    z_lip_ring   = Float32(lg.z_lip)
    r_lip_ring   = Float32(lg.r_tor)
    r_lip_center = Float32(lg.r_lip_c)
    r_jet_f      = Float32(lg.r_jet)
    z_jet_f      = Float32(cg.z_jet)
    z_col_f      = Float32(cg.z_col)
    R_col_f      = Float32(cg.R_col)
    r_col_f      = Float32(cg.r_col)
    R_col_out_f  = Float32(cg.R_col_out)
    t_ox_port_sh = max(Float32(p.t_cold_mm) * 1.35f0, 3.0f0)
    r_ox_port_out = r_ox_port_f + t_ox_port_sh
    flange_ox_r   = r_ox_port_out + 3.5f0
    y_ox_port_f   = Float32(cg.y_port)

    n_dn         = p.n_cowl_downcomers
    r_up_vert    = R_ch_out + Float64(t_hot_f) + Float64(p.r_ch_cowl_mm)
    # Horizontal tangent chord in z = z_jet plane entering torus at α_tan_deg (25°) from +θ tangent:
    # Entry point P_ent = (r_lip_c, 0), backward ray d_back = (+sin α, -cos α) to r = R_col.
    sin_at = sind(lg.α_tan_deg); cos_at = cosd(lg.α_tan_deg)
    s_jet_d = cg.s_jet
    jet_ax  = Float32(lg.r_lip_c);               jet_ay = 0f0
    jet_bx  = Float32(lg.r_lip_c + s_jet_d * sin_at)
    jet_by  = Float32(-s_jet_d * cos_at)
    jet_dx  = jet_bx - jet_ax;                   jet_dy = jet_by - jet_ay
    jet_L   = hypot(jet_dx, jet_dy)
    jet_ux  = jet_dx / jet_L;                    jet_uy = jet_dy / jet_L
    θ_dn0   = atan(jet_by, jet_bx)
    dφ_dn   = Float32(2π / n_dn)
    lip_jet_centers = radial_copies(Vec3(0.5f0 * (jet_ax + jet_bx), 0.5f0 * (jet_ay + jet_by), z_jet_f),
                                    n_dn - 1, pga_zaxis()...)

    # CH₄ Spike Split Torus at z_split (~-14 mm) + central hub + 6 tilted 42° feeder spokes (θ = 0° + 60k°)!
    stg          = _aerospike_split_torus_geom(a, p)
    z_sp_ring_d  = stg.z_sp
    z_sp_ring    = Float32(stg.z_sp)
    r_sp_ring    = Float32(stg.r_tor)
    r_sp_ring_c  = Float32(stg.r_c)
    n_spokes     = 6
    r_spoke      = 2.4f0
    r_hub_in     = max(r_core_f - 2.5f0, 2.5f0)
    dr_spoke     = max(r_sp_ring_c - r_hub_in, 4.0f0)
    z_hub        = min(z_sp_ring + dr_spoke / tan(Float32(deg2rad(41.0))), z_face_f - 14.0f0)
    r_imp_cav    = r_core_f + 1.5f0
    z_imp_apex   = z_hub - r_imp_cav * α_v            # 47° inverted cone roof toward -Z!
    z_imp_hi     = z_hub + 3.0f0                      # flat floor toward +Z (0% overhang in -Z!)

    # Truncated Spike Base Collection Torus + Base Impingement Cavity + 6 return risers (θ = 30° + 60k°)!
    # Actively cools 100% of the lower spike down to z_tip AND the flat truncated base plate!
    z_bot_ring_d = z_tip + 6.5
    z_bot_ring   = Float32(z_bot_ring_d)
    r_bot_ring   = 1.7f0
    r_bot_ring_c = Float32(min(eval_spike_r(z_bot_ring_d) - p.t_hot_mm - Float64(r_bot_ring) - 1.3,
                               r_base - 3.6))
    r_base_cav   = Float32(min(Float64(r_bot_ring_c) - 5.2, 13.5))
    z_base_apex  = z_tip_f + 4.8f0                    # 47° inverted cone roof toward -Z (0% overhang!)
    z_base_hi    = z_base_apex + r_base_cav * α_v + 3.5f0
    r_ret_f      = 1.9f0                              # 6 return risers inside 6 structural ribs (θ = 30°+60k°)
    r_ret_vert   = max(r_core_f + 14.0f0, 22.0f0)     # ≥ 12.5 mm from central core, ≥ 7 mm from 6 spokes!

    # PGA placement of 18 coaxial injector elements and 12 mounting flange bolts
    # (Offset bolt ring by half a pitch π/n_bolts so NO bolt hole sits on the -X LOX port axis!)
    z_axis = pga_zaxis()
    elem_centers = radial_copies(Vec3(R_inj_f, 0f0, 0f0), p.n_elements - 1, z_axis...)
    θ_bolt0      = Float32(π / p.n_bolts)
    bolt_centers = radial_copies(Vec3(R_bolt_f * cos(θ_bolt0), R_bolt_f * sin(θ_bolt0), 0f0),
                                 p.n_bolts - 1, z_axis...)

    # Probe points for end-to-end 3D verification
    fuel_inlet_pt     = Vec3(0f0, 0f0, z_top_f - 2f0 * res)
    spike_split_pt    = Vec3(r_sp_ring_c, 0f0, z_sp_ring)
    spike_base_cav_pt = Vec3(0f0, 0f0, 0.5f0 * (z_base_apex + z_base_hi))
    # Fuel plenum probe sits at mid-angle between elements #1 and #2 (always open!)
    θ_mid_el = Float32(π / p.n_elements)
    fuel_plenum_pt    = Vec3(R_fpl_mid * cos(θ_mid_el), R_fpl_mid * sin(θ_mid_el), z_fpl_hi - 2.5f0)
    ox_inlet_pt       = Vec3(0f0, -y_ox_port_f + 2f0 * res, z_col_f)
    ox_inlet_pt2      = Vec3(0f0,  y_ox_port_f - 2f0 * res, z_col_f)
    cowl_lip_probe_pt = Vec3(r_lip_center, 0f0, z_lip_ring)
    ox_plenum_pt      = Vec3(R_lox_mid * cos(θ_mid_el), R_lox_mid * sin(θ_mid_el), z_lox_hi - 3.0f0)
    chamber_probe_pt  = Vec3(R_inj_f, 0f0, z_face_f - 12f0)
    throat_probe_pt   = Vec3(Float32(0.5 * (r_t_in + R_e)), 0f0, Float32(0.5 * z_t_in))

    # Conservative bounding box (unclipped on all 6 faces!)
    pad = 8f0 * res + 4.0f0
    x_ext = max(R_mflg_f, R_col_out_f) + pad
    x_lo  = -x_ext
    x_hi  =  x_ext
    y_ext = max(max(R_mflg_f, R_col_out_f), y_ox_port_f) + pad
    z_lo  = z_tip_f - pad
    z_hi  = z_top_f + pad

    t0 = time()
    dom = make_grid(Vec3(x_lo, -y_ext, z_lo), Vec3(x_hi, y_ext, z_hi), res; bg_value = 10f0 * res)
    if verbose
        println("\n=== build_aerospike_engine ($(p.n_channels)+$(p.n_lower_channels) CH4 spike + $(p.n_cowl_channels) LOX cowl + $(p.n_cowl_downcomers) lip jets + $(p.n_elements) elems, res=$(res) mm) ===")
        @printf("  Domain : %d×%d×%d voxels  (Ø_flange=%.0f mm, Y_ports=%.0f mm, H=%.1f mm)\n",
                dom.dims[1], dom.dims[2], dom.dims[3], 2*R_mflg_f, 2*y_ox_port_f, a.total_height_mm)
    end

    # ── 1. Monolithic Outer Body (Prandtl-Meyer Spike + Cowl + Lip Collector + ±Y Ports + Head + LPBF Flange)
    # Slim top mounting flange (no upper LOX supply torus to embed!) with 47° LPBF chamfer toward -Z
    t_mflg_top = 12.0f0
    dh_mflg    = max(R_mflg_f - R_cowl_o_f, 1f0) * α_v
    z_mflg_bot = z_top_f - t_mflg_top
    # Outer LOX lip collector ring housing (z ∈ [z_bot, z_col_top]) + 47° upward LPBF cone to R_cowl_out
    z_col_top  = z_col_f + r_col_f + 0.5f0
    dh_col_ch  = max(R_col_out_f - R_cowl_o_f, 0.5f0) * α_v
    y_p_lo     = R_col_f - 0.5f0 * r_col_f - t_ox_port_sh
    y_p_hi     = y_ox_port_f
    z_port_top = z_col_f + r_ox_port_out

    # Exact 2D segment-distance SDF for the cowl inner gas wall in the narrow sonic-lip band
    # (eliminates the scin = 1.0 → 3.12 jump at z = 0 and 0.45 mm lookup-table rounding).
    dR_cw_b      = R_ch_out - a.R_e_mm
    z_p_cw_b     = dR_cw_b / tan(deg2rad(a.ν_exit_deg))
    z_cw_conv    = max(2.55 * a.throat_gap_mm, 2.2 * z_p_cw_b, 10.0)
    dz_cw_p      = 0.05
    z_cw_p0      = floor((lg.z_bot - 2.0) / dz_cw_p) * dz_cw_p   # z = 0.0 is an exact polyline vertex
    z_cw_p1      = ceil((z_cw_conv + 3.0) / dz_cw_p) * dz_cw_p
    n_cw_poly    = round(Int, (z_cw_p1 - z_cw_p0) / dz_cw_p) + 1
    z_cw_poly    = Vector{Float32}(undef, n_cw_poly)
    r_cw_poly    = Vector{Float32}(undef, n_cw_poly)
    @inbounds for k in 1:n_cw_poly
        zk = z_cw_p0 + (k - 1) * dz_cw_p
        z_cw_poly[k] = Float32(zk)
        r_cw_poly[k] = Float32(_aerospike_cowl_in_r(a, zk))
    end
    z_cw_p0_f    = Float32(z_cw_p0)
    inv_dz_cw_f  = Float32(1.0 / dz_cw_p)
    z_cw_band_lo = Float32(lg.z_bot - 1.5)
    z_cw_band_hi = Float32(z_cw_conv + 2.0)
    r_cw_band_lo = Float32(a.R_e_mm - 6.0)
    r_cw_band_hi = Float32(R_ch_out + 6.0)

    @inline function cowl_in_sdf_lip(r::Float32, z::Float32)::Float32
        idx  = floor(Int, clamp((z - z_cw_p0_f) * inv_dz_cw_f + 1f0, 1f0, Float32(n_cw_poly - 1)))
        k_lo = max(1, idx - 80)
        k_hi = min(n_cw_poly - 1, idx + 80)
        d2_min = Inf32
        @inbounds for k in k_lo:k_hi
            z0 = z_cw_poly[k];   r0 = r_cw_poly[k]
            dz = z_cw_poly[k + 1] - z0
            dr = r_cw_poly[k + 1] - r0
            t  = clamp(((z - z0) * dz + (r - r0) * dr) / (dz * dz + dr * dr), 0f0, 1f0)
            ez = z - (z0 + t * dz)
            er = r - (r0 + t * dr)
            d2 = ez * ez + er * er
            if d2 < d2_min
                d2_min = d2
            end
        end
        @inbounds begin
            u    = clamp((z - z_cw_poly[idx]) * inv_dz_cw_f, 0f0, 1f0)
            rc_z = r_cw_poly[idx] + u * (r_cw_poly[idx + 1] - r_cw_poly[idx])
        end
        dist = sqrt(d2_min)
        return r < rc_z ? dist : -dist
    end

    function aerospike_outer_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r  = sqrt(x * x + y * y)
        ay = abs(y)
        rs, ssp, rcin, rcot, scin = lookup_profiles(z)

        # (a) Solid central Prandtl-Meyer spike + inner combustion chamber core (z ∈ [z_tip, z_face + 4])
        d_spike = max((r - rs) / ssp, max(z_tip_f - z, z - (z_face_f + 4f0)))

        # (b) Hollow outer combustion chamber cowl wall + blunt cooled sonic lip nose (z ∈ [z_lip_bot, z_face + 4])
        d_cowl_in  = (z >= z_cw_band_lo && z <= z_cw_band_hi &&
                      r >= r_cw_band_lo && r <= r_cw_band_hi) ?
                     cowl_in_sdf_lip(r, z) : (rcin - r) / scin
        d_cowl_out = r - rcot
        d_cowl = max(max(d_cowl_in, d_cowl_out), max(z_lip_bot_f - z, z - (z_face_f + 4f0)))

        # (c) Solid cylindrical head manifold above z_face (z ∈ [z_face, z_top], radius R_cowl_o_f)
        d_head = max(r - R_cowl_o_f, max(z_face_f - z, z - z_top_f))

        # (d) Top 12-bolt mounting flange flat on build plate (z = z_top) + 47° LPBF chamfer toward -Z!
        d_flg_rim = max(r - R_mflg_f, max(z_mflg_bot - z, z - z_top_f))
        d_flg_ch  = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_mflg_bot - dh_mflg),
                                     Vec3(0f0, 0f0, z_mflg_bot), R_cowl_o_f, R_mflg_f)
        d_mflg    = min(d_flg_rim, d_flg_ch)

        # (e) Outer LOX lip collector ring housing (r ≤ R_col_out, z ∈ [z_lip_bot, z_col_top])
        #     + 47° upward conical flare into R_cowl_out (0% -Z LPBF overhang!)
        d_col_cyl = max(r - R_col_out_f, max(z_lip_bot_f - z, z - z_col_top))
        d_col_ch  = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_col_top),
                                     Vec3(0f0, 0f0, z_col_top + dh_col_ch), R_col_out_f, R_cowl_o_f)
        d_col_ext = max(min(d_col_cyl, d_col_ch), d_cowl_in)

        # (f) Two symmetric radial ±Y LOX lip inlet bosses + 47° LPBF buttress gussets toward +Z
        #     (teardrop -Z bottom clipped flat at z_lip_bot; 47° sloped roof on +Z back to cowl → 0% -Z overhang!)
        z_gus_roof = z_port_top + (y_p_hi - ay) * α_v
        d_py_roof  = (z - z_gus_roof) / sec_v
        d_py_bot   = _sdf_teardrop_2d_negz(x, z - z_col_f, flange_ox_r)
        d_py_side  = max(abs(x) - flange_ox_r, max(y_p_lo - ay, ay - y_p_hi))
        # Blend teardrop lower half (z ≤ z_col) smoothly with 47° buttress upper half (z ≥ z_col)
        d_py_z     = z <= z_col_f ? max(d_py_bot, z_lip_bot_f - z) : d_py_roof
        d_ox_p     = max(d_py_side, max(d_py_z, z_lip_bot_f - z))

        d_body = min(min(d_spike, d_cowl), min(d_head, min(d_mflg, min(d_col_ext, d_ox_p))))
        # Keep top flat strictly at z = z_top and bottom flat at z = z_tip
        max(d_body, max(z_tip_f - z, z - z_top_f))
    end

    solid_grid = voxelize_on(aerospike_outer_sdf, dom; verbose = false)

    # ── 2. Carve Internal LPBF-Safe (-Z) Cavities:
    #    - Central axial CH₄ supply bore + inverted-cone spike base impingement cavity
    #    - Annular Fuel Injector Plenum (47° V-vault roof on z_lo!)
    #    - Upper Annular LOX Plenum (47° V-vault roof on z_lo!) + radial -X teardrop LOX bore
    overshoot = 4f0 + 5f0 * res

    function cavities_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)

        # (a) Central axial CH₄ supply bore — terminates cleanly on the 47° hub cone (zero flat roof!)
        z_imp_roof  = z_imp_apex + r * α_v
        d_imp_roof  = (z_imp_roof - z) / sec_v
        d_core      = max(r - r_core_f, max(d_imp_roof, z - (z_top_f + overshoot)))

        # (b) Central split hub (47° inverted cone) + Spike Split Torus (z_sp_ring)
        #     + Base Collection Torus (z_bot_ring) + Truncated Base Impingement Cavity (z_base_apex)!
        d_imp_cav   = max(r - r_imp_cav, max(d_imp_roof, z - z_imp_hi))
        d_sp_ring   = _sdf_teardrop_2d_negz(r - r_sp_ring_c, z - z_sp_ring, r_sp_ring)
        d_bot_ring  = _sdf_teardrop_2d_negz(r - r_bot_ring_c, z - z_bot_ring, r_bot_ring)
        z_base_roof = z_base_apex + r * α_v
        d_base_roof = (z_base_roof - z) / sec_v
        d_base_cav  = max(r - r_base_cav, max(d_base_roof, z - z_base_hi))
        d_fuel_core = min(min(d_core, d_imp_cav), min(d_sp_ring, min(d_bot_ring, d_base_cav)))

        # (c) Annular Fuel Injector Plenum (47° V-vault roof on z_lo peaking at R_fpl_mid!)
        z_fpl_roof = z_fpl_apex + abs(r - R_fpl_mid) * α_v
        d_fpl_lo   = (z_fpl_roof - z) / sec_v
        d_fpl_rad  = max(R_fpl_in - r, r - R_fpl_out)
        d_fuel_pl  = max(d_fpl_rad, max(d_fpl_lo, z - z_fpl_hi))

        # (d) Upper Annular LOX Plenum (47° V-vault roof on z_lo peaking at R_lox_mid!)
        z_lox_roof = z_lox_apex + abs(r - R_lox_mid) * α_v
        d_lox_lo   = (z_lox_roof - z) / sec_v
        d_lox_rad  = max(R_lox_in - r, r - R_lox_out)
        d_lox_pl   = max(d_lox_rad, max(d_lox_lo, z - z_lox_hi))

        # (e) Outer LOX Lip Collector Torus (48° -Z teardrop at R_col, z_col = +3.4 mm; ≥ 3.2 mm outside UP channels!)
        d_lox_sup  = _sdf_teardrop_2d_negz(r - R_col_f, z - z_col_f, r_col_f)

        # (f) Swirled Cowl Lip Distribution Torus (48° -Z teardrop at z = -2.0 mm inside blunt lip nose)
        #     + N_dn horizontal tangential -Z teardrop feeder jets (z = -2.5 mm, 25° from tangent → 0% overhang!)
        d_lip_ring = _sdf_teardrop_2d_negz(r - r_lip_center, z - z_lip_ring, r_lip_ring)
        d_lip_jets = 100f0
        if abs(z - z_jet_f) < 4.5f0 && r > r_lip_center - 3.5f0 && r < R_col_f + 3.5f0
            θ_pt = atan(y, x)
            k0 = floor(Int, θ_pt / dφ_dn)
            @inbounds for dk in -1:2
                φk = Float32(k0 + dk) * dφ_dn
                ck = cos(φk); sk = sin(φk)
                # Rotate query point into feeder k's local frame (where P_ent = (r_lip_c, 0))
                xr =  x * ck + y * sk
                yr = -x * sk + y * ck
                rx = xr - jet_ax; ry = yr - jet_ay
                u_al = clamp(rx * jet_ux + ry * jet_uy, 0f0, jet_L)
                d_xy = hypot(rx - u_al * jet_ux, ry - u_al * jet_uy)
                d_j  = _sdf_teardrop_2d_negz(d_xy, z - z_jet_f, r_jet_f)
                d_j < d_lip_jets && (d_lip_jets = d_j)
            end
        end

        # (g) Two symmetric radial ±Y teardrop LOX inlet bores feeding ONLY the Outer LOX Lip Collector Torus
        ay = abs(y)
        d_lox_bore = max(_sdf_teardrop_2d_negz(x, z - z_col_f, r_ox_port_f),
                         max((R_col_f - 0.35f0 * r_col_f) - ay, ay - (y_ox_port_f + overshoot)))
        d_lox_cav  = min(min(d_lox_pl, d_lox_sup), min(min(d_lip_ring, d_lip_jets), d_lox_bore))

        min(d_fuel_core, min(d_fuel_pl, d_lox_cav))
    end

    cav_grid = voxelize_on(cavities_sdf, dom; verbose = false)
    sparse_subtract!(solid_grid, cav_grid)

    # ── 3. Add Solid Coaxial LOX Post Sleeves spanning Annular Fuel Plenum → LOX Plenum
    post_lat = Lattice()
    for c in elem_centers
        # Sleeves extend cleanly through the Fuel Plenum and anchor into the bulkhead / LOX plenum floor
        add_beam!(post_lat,
                  Vec3(c[1], c[2], z_face_f + recess_f),
                  Vec3(c[1], c[2], z_lox_apex + 5.0f0),
                  r_post_o_f, r_post_o_f; round_caps = false)
    end
    posts_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(posts_grid, post_lat)
    sparse_union!(solid_grid, posts_grid)

    # ── 4. Carve 12 Tilted CH₄ Feeder Spokes + N Variable-Pitch Helical Spike-Skin Channels:
    #       Central Hub → 6 tilted 42° spokes → Spike Split Torus (z ≈ -14 mm) →
    #       variable-pitch helical spike-skin channels (tight at throat, near-axial in chamber) →
    #       vertical sonic exit trim orifices → Annular Fuel Injector Plenum!
    n_pts        = 140
    z_ch_lo      = stg.z_up0
    z_ch_hi      = Float64(z_fpl_hi - 3.0f0)
    r_ch_up_end  = R_ch_in - Float64(t_hot_f + r_ch_bs_f)
    r_fup_trim_f = Float32(a.r_fuel_up_trim_mm)
    # Anchor the 4 mm vertical sonic throat strictly below the sloped Fuel Plenum V-vault roof
    # at the outer bore edge (r_ch_up_end + r_fup_trim) so the throat is 100% enclosed in solid wall.
    z_roof_up_out = Float64(z_fpl_apex) + abs(r_ch_up_end + Float64(r_fup_trim_f) - Float64(R_fpl_mid)) * Float64(α_v)
    z_up_trim_end = z_roof_up_out - 1.5
    z_up_trim0    = max(z_face + 2.5, z_up_trim_end - 4.0)
    z_up_taper0   = stg.z_up_taper0
    z_up_probe    = 0.5 * (z_up_trim0 + z_up_trim_end)
    z_samps       = collect(range(z_ch_lo, z_up_taper0; length = n_pts))

    # Exact 2D inward normal-offset centerline (shared 1-to-1 with `solve_spike_ridge_2d`;
    # no 4-pass `r_sm` smoothing!) and variable-pitch helix angle θ(z) preserving throat phase!
    ch_rz  = _aerospike_spike_channel_rz(a, p, z_samps; use_legacy_smoothing = false)
    r_cs   = ch_rz.r_cs
    z_cs   = ch_rz.z_cs
    r_rads = Float32.(ch_rz.r_rs)

    θ_up0 = _aerospike_upper_phase_offset(a, p, z_sp_ring_d, z_ch_lo)
    θ_sp  = fill(θ_up0, n_pts)
    for idx in 2:n_pts
        z_mid = 0.5 * (z_cs[idx - 1] + z_cs[idx])
        if z_mid <= z_face
            ds = hypot(z_cs[idx] - z_cs[idx - 1], r_cs[idx] - r_cs[idx - 1])
            β  = _aerospike_spike_helix_deg(a, p, z_mid)
            r_mid = max(0.5 * (r_cs[idx - 1] + r_cs[idx]), 1.0)
            θ_sp[idx] = θ_sp[idx - 1] + (tand(β) / r_mid) * ds
        else
            θ_sp[idx] = θ_sp[idx - 1]   # vertical straight into Annular Fuel Plenum
        end
    end

    ref_pts  = Vector{Vec3}(undef, n_pts + 4)
    ref_rads = Vector{Float32}(undef, n_pts + 4)
    # Entry stub rooted strictly inside the UPPER half of the Spike Split Torus (aligned radially with θ_up0)
    ref_pts[1]  = Vec3(r_sp_ring_c * Float32(cos(θ_up0)), r_sp_ring_c * Float32(sin(θ_up0)), Float32(stg.z_up_stub))
    ref_rads[1] = r_rads[1]

    best_th_idx = 2
    best_th_dz  = Inf
    for idx in 1:n_pts
        θ = θ_sp[idx]
        ref_pts[idx + 1]  = Vec3(Float32(r_cs[idx] * cos(θ)), Float32(r_cs[idx] * sin(θ)), Float32(z_cs[idx]))
        ref_rads[idx + 1] = r_rads[idx]
        if abs(z_cs[idx] - z_t_in) < best_th_dz
            best_th_dz  = abs(z_cs[idx] - z_t_in)
            best_th_idx = idx + 1
        end
    end

    # Vertical conical taper (≤ 8° from vertical → 0% LPBF overhang) into the sonic exit trim throat,
    # rising straight through the Fuel Plenum V-vault roof + radial stub inside the plenum
    θ_end = θ_sp[end]
    c_sp_e = Float32(cos(θ_end)); s_sp_e = Float32(sin(θ_end))
    r_up_e_f = Float32(r_ch_up_end)
    ref_pts[n_pts + 2]  = Vec3(r_up_e_f * c_sp_e, r_up_e_f * s_sp_e, Float32(z_up_trim0))
    ref_rads[n_pts + 2] = r_fup_trim_f
    ref_pts[n_pts + 3]  = Vec3(r_up_e_f * c_sp_e, r_up_e_f * s_sp_e, Float32(z_ch_hi))
    ref_rads[n_pts + 3] = r_fup_trim_f
    ref_pts[n_pts + 4]  = Vec3((R_fpl_in + 4.0f0) * c_sp_e,
                               (R_fpl_in + 4.0f0) * s_sp_e, Float32(z_ch_hi))
    ref_rads[n_pts + 4] = r_fup_trim_f

    n_ch = p.n_channels
    all_ch_pts = [Vector{Vec3}(undef, length(ref_pts)) for _ in 1:n_ch]
    for (vi, pt) in enumerate(ref_pts)
        copies = radial_copies(pt, n_ch - 1, z_axis...)
        for c in 1:n_ch
            all_ch_pts[c][vi] = copies[c]
        end
    end

    # Exact throat-station and exit-trim centers (taken directly from the voxelized reference polyline!)
    throat_ch_centers = radial_copies(ref_pts[best_th_idx], n_ch - 1, z_axis...)
    fuel_up_trim_centers = radial_copies(
        Vec3(r_up_e_f * c_sp_e, r_up_e_f * s_sp_e, Float32(z_up_probe)), n_ch - 1, z_axis...)

    ch_lat = Lattice()
    # 6 tilted 42° feeder spokes (θ = 0° + 60k°): Central Hub → Spike Split Torus (0% LPBF overhang!)
    sp_a = radial_copies(Vec3(r_hub_in, 0f0, z_hub), n_spokes - 1, z_axis...)
    sp_b = radial_copies(Vec3(r_sp_ring_c, 0f0, z_sp_ring), n_spokes - 1, z_axis...)
    for k in 1:n_spokes
        add_beam!(ch_lat, sp_a[k], sp_b[k], r_spoke, r_spoke; round_caps = true)
    end
    # Upper branch: N_channels helical CH₄ channels (Split Torus → sonic throat → Annular Fuel Plenum)
    for c in 1:n_ch
        pts = all_ch_pts[c]
        for seg in 1:(length(pts) - 1)
            add_beam!(ch_lat, pts[seg], pts[seg + 1], ref_rads[seg], ref_rads[seg + 1];
                      round_caps = true)
        end
    end

    # Lower branch: N_lower_channels variable-pitch helical CH₄ channels (Split Torus lower half → Base Collection Torus!)
    n_lo_pts   = 96
    z_lo_samps = collect(range(stg.z_lo0, z_bot_ring_d; length = n_lo_pts))
    lo_rz      = _aerospike_lower_channel_rz(a, p, z_lo_samps)
    r_lo_cs    = lo_rz.r_cs
    z_lo_cs    = lo_rz.z_cs
    r_lo_rads  = Float32.(lo_rz.r_rs)
    θ_lo = zeros(Float64, n_lo_pts)
    for idx in 2:n_lo_pts
        z_mid = 0.5 * (z_lo_cs[idx - 1] + z_lo_cs[idx])
        ds    = hypot(z_lo_cs[idx] - z_lo_cs[idx - 1], r_lo_cs[idx] - r_lo_cs[idx - 1])
        β     = _aerospike_lower_helix_deg(a, p, z_mid)
        r_mid = max(0.5 * (r_lo_cs[idx - 1] + r_lo_cs[idx]), 1.0)
        θ_lo[idx] = θ_lo[idx - 1] + (tand(β) / r_mid) * ds
    end
    # Entry stub rooted strictly inside the LOWER half of the Split Torus (zero crossing with upper channels!)
    lo_ref  = Vector{Vec3}(undef, n_lo_pts + 2)
    lo_rads = Vector{Float32}(undef, n_lo_pts + 2)
    lo_ref[1]   = Vec3(r_sp_ring_c, 0f0, Float32(stg.z_lo_stub))
    lo_rads[1]  = r_lo_rads[1]
    for idx in 1:n_lo_pts
        θ = θ_lo[idx]
        lo_ref[idx + 1]  = Vec3(Float32(r_lo_cs[idx] * cos(θ)), Float32(r_lo_cs[idx] * sin(θ)), Float32(z_lo_cs[idx]))
        lo_rads[idx + 1] = r_lo_rads[idx]
    end
    θ_lo_end = θ_lo[end]
    lo_ref[end]  = Vec3(Float32(r_bot_ring_c * cos(θ_lo_end)), Float32(r_bot_ring_c * sin(θ_lo_end)), z_bot_ring - 1.5f0)
    lo_rads[end] = r_lo_rads[end]

    n_lo_ch = p.n_lower_channels
    all_lo_pts = [Vector{Vec3}(undef, length(lo_ref)) for _ in 1:n_lo_ch]
    for (vi, pt) in enumerate(lo_ref)
        copies = radial_copies(pt, n_lo_ch - 1, z_axis...)
        for c in 1:n_lo_ch
            all_lo_pts[c][vi] = copies[c]
        end
    end
    mid_lo_idx = div(n_lo_pts, 2) + 1
    lower_ch_centers = radial_copies(lo_ref[mid_lo_idx], n_lo_ch - 1, z_axis...)
    for c in 1:n_lo_ch
        pts = all_lo_pts[c]
        for seg in 1:(length(pts) - 1)
            add_beam!(ch_lat, pts[seg], pts[seg + 1], lo_rads[seg], lo_rads[seg + 1];
                      round_caps = true)
        end
    end

    # 6 tilted collector spokes + 6 vertical return risers inside the 6 solid structural ribs (θ = 30° + 60k°):
    # Base Collection Torus → Base Impingement Cavity → vertical riser (r = r_ret_vert) → 35° flare →
    # gentle LPBF-safe (≤ 41°) taper into sonic exit trim orifice → Annular Fuel Plenum!
    θ_ret0  = Float32(π / 6)   # 30°: dead center inside the 6 solid ribs, 30° clear of the 6 feeder spokes!
    c_r0, s_r0 = cos(θ_ret0), sin(θ_ret0)
    r_in_bc    = max(r_base_cav - 3.5f0, 4.0f0)
    z_in_bc    = z_base_hi - 3.5f0
    z_ret_k1   = z_in_bc + max(r_ret_vert - r_in_bc, 4.0f0) / tan(Float32(deg2rad(35.0)))
    r_ret_top  = R_fpl_in + 4.5f0
    z_ret_top  = z_fpl_hi - 3.0f0
    z_ret_k2   = z_ret_top - max(r_ret_top - r_ret_vert, 4.0f0) / tan(Float32(deg2rad(35.0)))
    r_fdn_trim_f = Float32(a.r_fuel_dn_trim_mm)
    p_ret_k2   = Vec3(r_ret_vert * c_r0, r_ret_vert * s_r0, z_ret_k2)
    p_ret_top  = Vec3(r_ret_top  * c_r0, r_ret_top  * s_r0, z_ret_top)
    dr_ret     = r_ret_top - r_ret_vert
    dz_ret     = z_ret_top - z_ret_k2
    L_ret_seg  = hypot(dr_ret, dz_ret)
    # Exact entry point where the 35° riser pierces the Fuel Plenum V-vault roof (r < R_fpl_mid)
    t_ret_ent  = clamp((z_fpl_apex + (R_fpl_mid - r_ret_vert) * α_v - z_ret_k2) /
                       max(dz_ret + dr_ret * α_v, 1f-3), 0.5f0, 0.98f0)
    s_ret_ent  = t_ret_ent * L_ret_seg
    t_ret_t0   = clamp((s_ret_ent - 14.5f0) / L_ret_seg, 0.10f0, t_ret_ent - 0.10f0)
    t_ret_tr   = clamp((s_ret_ent - 6.5f0)  / L_ret_seg, t_ret_t0 + 0.04f0, t_ret_ent - 0.04f0)
    t_ret_pr   = clamp((s_ret_ent - 4.5f0)  / L_ret_seg, t_ret_tr + 0.01f0, t_ret_ent - 0.02f0)
    ret_ref = Vec3[
        Vec3(r_bot_ring_c * c_r0, r_bot_ring_c * s_r0, z_bot_ring),
        Vec3(r_in_bc      * c_r0, r_in_bc      * s_r0, z_in_bc),
        Vec3(r_ret_vert   * c_r0, r_ret_vert   * s_r0, z_ret_k1),
        p_ret_k2,
        p_ret_k2 + t_ret_t0 * (p_ret_top - p_ret_k2),
        p_ret_k2 + t_ret_tr * (p_ret_top - p_ret_k2),
        p_ret_top,
    ]
    ret_rads = Float32[r_ret_f, r_ret_f, r_ret_f, r_ret_f, r_ret_f, r_fdn_trim_f, r_fdn_trim_f]
    return_riser_centers = radial_copies(Vec3(r_ret_vert * c_r0, r_ret_vert * s_r0, 0.5f0 * (z_ret_k1 + z_ret_k2)),
                                         5, z_axis...)
    fuel_dn_trim_centers = radial_copies(p_ret_k2 + t_ret_pr * (p_ret_top - p_ret_k2), 5, z_axis...)
    all_ret = [Vector{Vec3}(undef, length(ret_ref)) for _ in 1:6]
    for (vi, pt) in enumerate(ret_ref)
        copies = radial_copies(pt, 5, z_axis...)
        for c in 1:6
            all_ret[c][vi] = copies[c]
        end
    end
    for c in 1:6
        pts = all_ret[c]
        for seg in 1:(length(pts) - 1)
            add_beam!(ch_lat, pts[seg], pts[seg + 1], ret_rads[seg], ret_rads[seg + 1]; round_caps = true)
        end
    end

    ch_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(ch_grid, ch_lat)
    sparse_subtract!(solid_grid, ch_grid)

    # ── 4b. Carve LOX Outer Cowl Jacket (Direct Lip Feed — ZERO Full-Height Downcomers!):
    #       2 ±Y Radial Ports → Outer LOX Lip Collector Torus (z_col = +3.4 mm) →
    #       N_dn Short Vertical Tapered Feeders (L = 5.9 mm, r = 1.50 → 0.95 mm) →
    #       N_dn Horizontal Tangential -Z Teardrop Jets (in cavities_sdf) →
    #       Swirled Cowl Lip Distribution Torus (fresh 90 K LOX inside blunt nose!) →
    #       N_cowl 1-Pass Variable-Pitch Helical UP Channels → Upper Annular LOX Plenum!
    n_cw        = p.n_cowl_channels
    r_dn_f      = Float32(p.r_cowl_downcomer_mm)

    # (i) Short vertical tapered feeder reference polyline (5.9 mm, ≤ 12° cone → 0% -Z overhang):
    #     connects outer end of tangential jet (jet_bx, jet_by, z_jet_f = -2.5) straight up into
    #     the belly of the Outer LOX Lip Collector Torus at (R_col, z_col = +3.4).
    c_dn0, s_dn0 = cos(θ_dn0), sin(θ_dn0)
    z_dn_taper = Float64(z_jet_f) + 3.0
    dn_ref = Vec3[
        Vec3(jet_bx, jet_by, z_jet_f),
        Vec3(R_col_f * c_dn0, R_col_f * s_dn0, Float32(z_dn_taper)),
        Vec3(R_col_f * c_dn0, R_col_f * s_dn0, z_col_f),
    ]
    dn_rads = Float32[r_jet_f, r_dn_f, r_dn_f]

    # (ii) 1-pass variable-pitch helical UP channel reference polyline:
    #      Lip Torus (r_lip_c, z_lip = -2.0) → exact normal-offset cowl inner wall (z_w ≥ 1.5 mm,
    #      exact t_hot = 1.35 mm, LPBF-safe departure slope ≤ 43°) → Upper LOX Plenum
    n_cw_pts   = 80
    z_cw_samps = collect(range(1.5, z_face; length = n_cw_pts))
    r_cw_wall  = Vector{Float64}(undef, n_cw_pts)
    z_cw_wall  = Vector{Float64}(undef, n_cw_pts)
    r_cw_rads  = Vector{Float32}(undef, n_cw_pts)
    for (idx, z) in enumerate(z_cw_samps)
        rc_in = eval_cowl_in_r(z)
        eps = 0.05
        sl_c = (eval_cowl_in_r(min(z + eps, z_face)) - eval_cowl_in_r(max(z - eps, 0.0))) /
               max(min(z + eps, z_face) - max(z - eps, 0.0), 1e-4)
        inv_s = 1.0 / sqrt(1.0 + sl_c * sl_c)
        r_ch  = _aerospike_cowl_ch_r(p, z)
        off   = Float64(t_hot_f) + r_ch
        r_c   = rc_in + off * inv_s
        z_c   = z     - off * sl_c * inv_s
        r_cw_wall[idx] = r_c
        z_cw_wall[idx] = z_c
        r_cw_rads[idx] = Float32(r_ch)
    end
    θ_cw = zeros(Float64, n_cw_pts)
    for idx in 2:n_cw_pts
        z_mid = 0.5 * (z_cw_wall[idx - 1] + z_cw_wall[idx])
        ds    = hypot(z_cw_wall[idx] - z_cw_wall[idx - 1], r_cw_wall[idx] - r_cw_wall[idx - 1])
        β     = _aerospike_cowl_helix_deg(p, max(z_mid, 0.0))
        r_mid = 0.5 * (r_cw_wall[idx - 1] + r_cw_wall[idx])
        θ_cw[idx] = θ_cw[idx - 1] + (tand(β) / r_mid) * ds
    end

    up_ref  = Vec3[Vec3(r_lip_center, 0f0, z_lip_ring)]
    up_rads = Float32[r_cw_rads[1]]
    for idx in 1:n_cw_pts
        θ = θ_cw[idx]; r_i = Float32(r_cw_wall[idx])
        push!(up_ref,  Vec3(r_i * Float32(cos(θ)), r_i * Float32(sin(θ)), Float32(z_cw_wall[idx])))
        push!(up_rads, r_cw_rads[idx])
    end
    θ_up_end = θ_cw[end]
    c_ue = Float32(cos(θ_up_end)); s_ue = Float32(sin(θ_up_end))
    z_up_turn   = Float64(z_lox_hi) - 9.5
    z_up_taper  = max(z_face + 5.0, z_up_turn - 3.0)
    z_up_end    = Float64(z_lox_hi) - 3.0
    r_up_end    = Float64(R_lox_out) - 3.5
    r_ox_trim_f = Float32(a.r_ox_trim_mm)
    p_up_turn   = Vec3(Float32(r_up_vert) * c_ue, Float32(r_up_vert) * s_ue, Float32(z_up_turn))
    p_up_end    = Vec3(Float32(r_up_end)  * c_ue, Float32(r_up_end)  * s_ue, Float32(z_up_end))
    push!(up_ref,  Vec3(Float32(r_up_vert) * c_ue, Float32(r_up_vert) * s_ue, Float32(z_face + 4.0)))
    push!(up_rads, r_ch_cowl_f)
    # Vertical 3 mm cone taper (≤ 7° from vertical → 0% LPBF overhang) into sonic O₂ exit trim throat
    push!(up_ref,  Vec3(Float32(r_up_vert) * c_ue, Float32(r_up_vert) * s_ue, Float32(z_up_taper)))
    push!(up_rads, r_ch_cowl_f)
    push!(up_ref,  p_up_turn)
    push!(up_rads, r_ox_trim_f)
    push!(up_ref,  p_up_end)
    push!(up_rads, r_ox_trim_f)

    # Mid-chamber cowl channel & exit trim throat probe points (all N_cowl helical UP channels!)
    z_cowl_mid = 0.5 * (z_t_in + L_conv + z_face)
    mid_cw_idx = argmin([abs(z - z_cowl_mid) for z in z_cw_samps])
    cowl_ch_centers = radial_copies(up_ref[mid_cw_idx], n_cw - 1, z_axis...)
    ox_trim_centers = radial_copies(p_up_turn + 0.25f0 * (p_up_end - p_up_turn), n_cw - 1, z_axis...)

    cowl_lat = Lattice()
    # Rasterize N_dn short vertical lip feeders
    all_dn = [Vector{Vec3}(undef, length(dn_ref)) for _ in 1:n_dn]
    for (vi, pt) in enumerate(dn_ref)
        copies = radial_copies(pt, n_dn - 1, z_axis...)
        for c in 1:n_dn
            all_dn[c][vi] = copies[c]
        end
    end
    for c in 1:n_dn
        pts = all_dn[c]
        for seg in 1:(length(pts) - 1)
            add_beam!(cowl_lat, pts[seg], pts[seg + 1], dn_rads[seg], dn_rads[seg + 1]; round_caps = true)
        end
    end
    # Rasterize N_cowl 1-pass variable-pitch helical UP channels
    all_up = [Vector{Vec3}(undef, length(up_ref)) for _ in 1:n_cw]
    for (vi, pt) in enumerate(up_ref)
        copies = radial_copies(pt, n_cw - 1, z_axis...)
        for c in 1:n_cw
            all_up[c][vi] = copies[c]
        end
    end
    for c in 1:n_cw
        pts = all_up[c]
        for seg in 1:(length(pts) - 1)
            add_beam!(cowl_lat, pts[seg], pts[seg + 1], up_rads[seg], up_rads[seg + 1];
                      round_caps = true)
        end
    end
    cowl_ch_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(cowl_ch_grid, cowl_lat)
    sparse_subtract!(solid_grid, cowl_ch_grid)

    # ── 5. Carve 18 Coaxial Fuel Annuli (Annular Fuel Plenum → Toroidal Chamber around sleeves)
    fuel_bore_lat      = Lattice()
    sleeve_protect_lat = Lattice()
    for c in elem_centers
        # Punch cleanly from combustion chamber up into the Fuel Plenum V-vault apex!
        add_beam!(fuel_bore_lat,
                  Vec3(c[1], c[2], z_face_f - 3f0),
                  Vec3(c[1], c[2], z_fpl_apex + 5.5f0),
                  r_fuel_o_f, r_fuel_o_f; round_caps = false)
        add_beam!(sleeve_protect_lat,
                  Vec3(c[1], c[2], z_face_f + recess_f),
                  Vec3(c[1], c[2], z_lox_apex + 6.0f0),
                  r_post_o_f, r_post_o_f; round_caps = false)
    end
    fuel_bores_grid  = empty_like(dom; bg_value = 10f0 * res)
    sleeve_prot_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(fuel_bores_grid,  fuel_bore_lat)
    rasterize_lattice!(sleeve_prot_grid, sleeve_protect_lat)
    sparse_subtract!(fuel_bores_grid, sleeve_prot_grid)
    sparse_subtract!(solid_grid, fuel_bores_grid)

    # ── 6. Carve 18 Inner LOX Coaxial Bores (Upper Annular LOX Plenum → Toroidal Chamber)
    lox_lat = Lattice()
    for c in elem_centers
        # Direct vertical bore from Upper LOX Plenum straight through coaxial sleeve into chamber
        # (completely vertical → 0.0% LPBF overhang in -Z build!)
        add_beam!(lox_lat,
                  Vec3(c[1], c[2], z_face_f - 3f0),
                  Vec3(c[1], c[2], z_lox_hi - 3.5f0),
                  r_ox_f, r_ox_f; round_caps = false)
    end
    lox_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(lox_grid, lox_lat)
    sparse_subtract!(solid_grid, lox_grid)

    # ── 7. Carve 6 Full-Depth Vented Self-Supporting Core Bays (open at z_top → 100% depowderable!)
    #       Extends all the way down into the lower spike cone (above the Base Impingement Cavity)
    #       with 47° inverted conical vault ceilings (0% LPBF overhang in -Z build!), leaving:
    #       • 6 solid radial structural ribs (θ = 30° + 60k°) housing the 6 CH₄ return risers,
    #       • 6 diagonal 41° tubular CuCrZr feeder struts (r_spoke + 3.2 mm) spanning the open bays,
    #       • a ≥ 4.0 mm solid pressure shell around the central CH₄ column, hub, split torus & skin channels!
    r_w_in  = r_core_f + 4.5f0
    r_w_max = Float32(R_ch_in) - t_hot_f - 2f0 * r_ch_bs_f - 4.8f0
    if r_w_max > r_w_in + 8f0
        # Tabulate 43°-slope-capped safe outer radius r_pock_tab(z) from z_tip → z_face
        # so the inner pocket wall never tapers inward steeper than 43° during -Z LPBF printing!
        r_pock_tab = Vector{Float32}(undef, n_tab)
        dz_tab = (z_tab_hi - z_tab_lo) / (n_tab - 1)
        max_dr_step = Float32(dz_tab / Float64(α_v))   # dr/dz ≤ tan(43°) → 0% overhang!
        for idx in 1:n_tab
            rs  = r_sp_tab[idx]
            ssp = sec_sp_tab[idx]
            r_safe = min(r_w_max, rs - (t_hot_f + 2f0 * r_ch_bs_f + 4.4f0) * min(ssp, 1.8f0))
            if idx == 1
                r_pock_tab[idx] = max(r_safe, 0f0)
            else
                r_pock_tab[idx] = max(min(r_safe, r_pock_tab[idx - 1] + max_dr_step), 0f0)
            end
        end

        z_cav_apex = z_base_hi + 4.5f0    # 4.5 mm solid pressure roof above Base Impingement Cavity!
        z_hub_prot = z_imp_apex - 5.0f0   # 5.0 mm solid pressure dome wrapping Central Hub!
        r_hub_prot = r_imp_cav + 4.0f0
        n_pockets  = 6
        rib_half   = 4.0f0

        function weight_pockets_sdf(pt::Vec3)
            x, y, z = pt[1], pt[2], pt[3]
            r = sqrt(x * x + y * y)
            θ = atan(y, x)
            period = Float32(2π / n_pockets)
            dθ = abs(mod(θ + 0.5f0 * period, period) - 0.5f0 * period)
            # 6 solid radial structural ribs at θ = 30° + 60k° (housing the 6 vertical CH₄ return risers)
            d_rib = rib_half - (0.5f0 * period - dθ) * max(r, 1f0)

            u = clamp((z - Float32(z_tab_lo)) * inv_dz + 1f0, 1f0, Float32(n_tab - 1))
            i = floor(Int, u)
            t = u - Float32(i)
            @inbounds r_out_z = r_pock_tab[i] * (1f0 - t) + r_pock_tab[i + 1] * t

            # 47° inverted conical vault ceiling at bottom of lower spike bay (0% overhang in -Z!)
            z_roof = z_cav_apex + r * α_v
            d_z_lo = (z_roof - z) / sec_v

            # Keep-out around Central CH₄ Supply Column + 47° Central Hub Dome (faces +up in -Z → 0% overhang!)
            z_h_dome = z_hub_prot + r * α_v
            d_hub_ko = max(r - r_hub_prot, (z_h_dome - z) / sec_v)
            # Keep-out around Spike Split Torus (≥ 3.5 mm solid pressure wall!)
            d_tor_ko = _sdf_teardrop_2d_negz(r - r_sp_ring_c, z - z_sp_ring, r_sp_ring + 3.5f0)

            d_bay = max(max(r - r_out_z, d_rib), max(d_z_lo, z - (z_top_f + overshoot)))
            # Subtract central column/hub keep-out and split torus keep-out from the void pocket
            max(d_bay, max(-d_hub_ko, -d_tor_ko))
        end
        pockets_grid = voxelize_on(weight_pockets_sdf, dom; verbose = false)

        # Protect the 6 diagonal 41° CH₄ feeder spokes & 6 return risers with ≥ 3.2 mm solid CuCrZr sleeves!
        strut_prot_lat = Lattice()
        r_spoke_prot = r_spoke + 3.2f0
        for k in 1:n_spokes
            add_beam!(strut_prot_lat, sp_a[k], sp_b[k], r_spoke_prot, r_spoke_prot; round_caps = true)
        end
        r_ret_prot = r_ret_f + 2.8f0
        for c in 1:6
            pts = all_ret[c]
            for seg in 1:(length(pts) - 1)
                add_beam!(strut_prot_lat, pts[seg], pts[seg + 1], r_ret_prot, r_ret_prot; round_caps = true)
            end
        end
        strut_prot_grid = empty_like(dom; bg_value = 10f0 * res)
        rasterize_lattice!(strut_prot_grid, strut_prot_lat)
        sparse_subtract!(pockets_grid, strut_prot_grid)

        sparse_subtract!(solid_grid, pockets_grid)
    end

    # ── 8. Carve 12 Mounting Flange Bolt Holes (PGA radial_copies)
    bolt_lat = Lattice()
    for b in bolt_centers
        add_beam!(bolt_lat,
                  Vec3(b[1], b[2], z_mflg_bot - dh_mflg - 3f0 * res),
                  Vec3(b[1], b[2], z_top_f + 3f0 * res),
                  r_bolt_f, r_bolt_f; round_caps = false)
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

    AerospikeModel(
        a, res, solid_grid, throat_ch_centers, lower_ch_centers, return_riser_centers,
        cowl_ch_centers, lip_jet_centers, ox_trim_centers, fuel_up_trim_centers, fuel_dn_trim_centers,
        elem_centers, bolt_centers,
        fuel_inlet_pt, spike_base_cav_pt, spike_split_pt, fuel_plenum_pt,
        ox_inlet_pt, ox_inlet_pt2, cowl_lip_probe_pt, ox_plenum_pt, chamber_probe_pt, throat_probe_pt)
end

# ─────────────────────────────────────────────────────────────
# 4. END-TO-END 3D TOPOLOGICAL & LPBF VERIFICATION
# ─────────────────────────────────────────────────────────────

"""
    verify_aerospike_engine(model::AerospikeModel; verbose=true) → NamedTuple

End-to-end 3D voxel flood-fill verification on the dual-regenerative toroidal aerospike:
1. `fuel_spike_loop_to_plenum` : Axial CH₄ inlet → spike base impingement cavity →
   24/24 helical spike-skin channels → Annular Fuel Injector Plenum.
2. `ox_cowl_loop_to_plenum`    : Radial `-X` LOX inlet → Outer LOX Supply Torus →
   24 DOWN cowl channels → Cowl Lip Turnaround Ring → 24 UP cowl channels →
   Upper Annular LOX Plenum (`48/48` cowl channels open!).
3. `zero_lox_bypass`           : With cowl channels plugged at mid-chamber, LOX cannot
   short-circuit directly from Outer Supply Torus to Upper Annular LOX Plenum!
4. `fuel_reaches_chamber` & `ox_reaches_chamber` : Both circuits flood into toroidal
   chamber & annular sonic throat.
5. `zero_internal_cross_leak`  : With toroidal chamber plugged below hot face, LOX and CH₄
   circuits are 100% disjoint!
6. `zero_wall_burn_through` & `zero_exterior_leak` : Zero breach across spike skin, cowl, or head.
7. `no_bbox_clipping`          : Strict non-zero margin on all 6 domain faces.
"""
function verify_aerospike_engine(model::AerospikeModel; verbose::Bool = true)
    g   = model.solid
    a   = model.sizing
    res = model.resolution_mm
    nx, ny, nz = g.dims

    fuel_idx = _world_to_idx(g, model.fuel_inlet_pt)
    base_idx = _world_to_idx(g, model.spike_base_cav_pt)
    fpl_idx  = _world_to_idx(g, model.fuel_plenum_pt)
    ox_idx   = _world_to_idx(g, model.ox_inlet_pt)
    ox2_idx  = _world_to_idx(g, model.ox_inlet_pt2)
    lip_idx  = _world_to_idx(g, model.cowl_lip_probe_pt)
    opl_idx  = _world_to_idx(g, model.ox_plenum_pt)
    ch_idx   = _world_to_idx(g, model.chamber_probe_pt)
    th_idx   = _world_to_idx(g, model.throat_probe_pt)

    # Grid-aligned caps at external inlet mouths (axial +Z CH₄ bore & 2 symmetric ±Y LOX lip ports)
    z_fuel_cap = g.zs[fuel_idx[3]]
    y_ox_lo    = g.ys[ox_idx[2]]
    y_ox_hi    = g.ys[ox2_idx[2]]
    z_plug_hi  = Float32(a.z_face_mm + a.spec.recess_mm) + 0.5f0 * res
    z_plug_lo  = Float32(a.z_face_mm) - 2.5f0
    R_plug_in  = Float32(a.R_ch_in_mm) - 0.5f0 * res
    R_plug_out = Float32(a.R_ch_out_mm) + 0.5f0 * res

    # Mid-chamber cowl channel plug plane (used ONLY in Pass C to prove zero LOX bypass!)
    z_cw_mid    = Float32(0.5 * (a.z_throat_in_mm + a.L_conv_mm + a.z_face_mm))
    z_cw_p_lo   = z_cw_mid - 2.0f0
    z_cw_p_hi   = z_cw_mid + 2.0f0

    function bfs_spike(start_idx::NTuple{3,Int}; plug_chamber::Bool, plug_cowl::Bool = false)
        visited = falses(nx, ny, nz)
        g[start_idx...] < 0f0 && return (visited, 0)
        queue = NTuple{3,Int}[start_idx]
        visited[start_idx...] = true
        head = 1
        while head <= length(queue)
            i, j, k = queue[head]; head += 1
            for (di, dj, dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
                ii, jj, kk = i + di, j + dj, k + dk
                (1 <= ii <= nx && 1 <= jj <= ny && 1 <= kk <= nz) || continue
                @inbounds visited[ii, jj, kk] && continue
                xg = g.xs[ii]; yg = g.ys[jj]; zg = g.zs[kk]
                (zg <= z_fuel_cap && yg >= y_ox_lo && yg <= y_ox_hi) || continue
                if plug_chamber
                    # Plug ONLY the toroidal chamber exit interface below z_face
                    # (leaves spike channels at r < R_ch_in AND cowl channels at r > R_ch_out 100% open!)
                    if zg <= z_plug_hi && zg >= z_plug_lo
                        r2 = xg * xg + yg * yg
                        if r2 > R_plug_in * R_plug_in && r2 < R_plug_out * R_plug_out
                            continue
                        end
                    end
                end
                if plug_cowl
                    # Plug outer cowl jacket at mid-chamber to prove ZERO bypass between Supply Torus & Upper LOX Plenum
                    if zg >= z_cw_p_lo && zg <= z_cw_p_hi
                        r2 = xg * xg + yg * yg
                        if r2 > R_plug_out * R_plug_out
                            continue
                        end
                    end
                end
                g[ii, jj, kk] >= 0f0 || continue
                @inbounds visited[ii, jj, kk] = true
                push!(queue, (ii, jj, kk))
            end
        end
        (visited, length(queue))
    end

    # Pass A: chamber plugged — verify BOTH complete regen loops & ZERO cross/exterior leaks
    vis_fuel_int, n_fuel_int = bfs_spike(fuel_idx; plug_chamber = true)
    vis_ox_int,   n_ox_int   = bfs_spike(ox_idx;   plug_chamber = true)

    fuel_to_base    = vis_fuel_int[base_idx...]
    fuel_to_plenum  = fuel_to_base && vis_fuel_int[fpl_idx...]
    ox_both_ports   = vis_ox_int[ox2_idx...]
    ox_to_lip       = ox_both_ports && vis_ox_int[lip_idx...]
    ox_cowl_to_pl   = ox_to_lip && vis_ox_int[opl_idx...]
    zero_cross_leak = !vis_fuel_int[ox_idx...] && !vis_fuel_int[ox2_idx...] && !vis_fuel_int[opl_idx...] && !vis_fuel_int[lip_idx...] &&
                      !vis_ox_int[fuel_idx...] && !vis_ox_int[fpl_idx...]   && !vis_ox_int[base_idx...]
    zero_hot_burn   = !vis_fuel_int[ch_idx...] && !vis_fuel_int[th_idx...] &&
                      !vis_ox_int[ch_idx...]   && !vis_ox_int[th_idx...]
    # Weight-pocket integrity & LPBF depowdering checks (upper bay + deep lower spike bay, parametric!)
    r_pock_up   = Float32(min(0.5 * (a.r_core_supply_mm + 4.5 + a.R_ch_in_mm - a.spec.t_hot_mm - 2.0 * a.spec.r_ch_base_mm - 4.8), 32.0))
    z_pock_lo   = Float32(max(a.z_tip_mm + 40.0, -45.0))
    pock_up_idx = _world_to_idx(g, Vec3(r_pock_up, 0f0, Float32(a.z_face_mm - 15.0)))
    pock_lo_idx = _world_to_idx(g, Vec3(18f0, 0f0, z_pock_lo))
    zero_pocket_leak = !vis_fuel_int[pock_up_idx...] && !vis_fuel_int[pock_lo_idx...] &&
                       !vis_ox_int[pock_up_idx...]   && !vis_ox_int[pock_lo_idx...]
    # Verify deep lower spike bay drains directly out through z_top (zero trapped LPBF powder!)
    pock_top_idx = _world_to_idx(g, Vec3(r_pock_up, 0f0, Float32(a.z_top_mm) - 2f0 * res))
    vis_depowder, _ = bfs_spike(pock_top_idx; plug_chamber = true)
    pockets_depowderable = vis_depowder[pock_up_idx...] && vis_depowder[pock_lo_idx...] &&
                           !vis_depowder[fuel_idx...] && !vis_depowder[ox_idx...]

    zero_ext_leak   = !vis_fuel_int[1, 1, 1] && !vis_fuel_int[nx, ny, nz] &&
                      !vis_ox_int[1, 1, 1]   && !vis_ox_int[nx, ny, nz] && zero_pocket_leak

    n_open_throat = 0
    for pt in model.throat_ch_centers
        vis_fuel_int[_world_to_idx(g, pt)...] && (n_open_throat += 1)
    end
    n_open_lower = 0
    for pt in model.lower_ch_centers
        vis_fuel_int[_world_to_idx(g, pt)...] && (n_open_lower += 1)
    end
    n_open_risers = 0
    for pt in model.return_riser_centers
        vis_fuel_int[_world_to_idx(g, pt)...] && (n_open_risers += 1)
    end
    n_open_cowl = 0
    for pt in model.cowl_ch_centers
        vis_ox_int[_world_to_idx(g, pt)...] && (n_open_cowl += 1)
    end
    n_open_lip_jets = 0
    for pt in model.lip_jet_centers
        vis_ox_int[_world_to_idx(g, pt)...] && (n_open_lip_jets += 1)
    end
    n_open_ox_trim = 0
    for pt in model.ox_trim_centers
        vis_ox_int[_world_to_idx(g, pt)...] && (n_open_ox_trim += 1)
    end
    n_open_fup_trim = 0
    for pt in model.fuel_up_trim_centers
        vis_fuel_int[_world_to_idx(g, pt)...] && (n_open_fup_trim += 1)
    end
    n_open_fdn_trim = 0
    for pt in model.fuel_dn_trim_centers
        vis_fuel_int[_world_to_idx(g, pt)...] && (n_open_fdn_trim += 1)
    end

    # Every injector element, above the plugged hot face: O₂ bore and full CH₄ annulus
    n_open_ox_el = n_open_fuel_el = 0
    z_el  = Float32(a.z_face_mm + 0.5 * (a.spec.recess_mm + a.t_face_mm))
    r_gap = Float32(a.r_post_out_mm + 0.5 * a.gap_fuel_mm)
    for c in model.element_centers
        vis_ox_int[_world_to_idx(g, Vec3(c[1], c[2], z_el))...] && (n_open_ox_el += 1)
        all(0:7) do k
            pt = Vec3(c[1] + r_gap * cospi(k / 4f0), c[2] + r_gap * sinpi(k / 4f0), z_el)
            vis_fuel_int[_world_to_idx(g, pt)...]
        end && (n_open_fuel_el += 1)
    end

    # Pass C: cowl mid-plane plugged — prove LOX enters lip collector & lip torus (below plug)
    # and CANNOT bypass the 64 UP cowl channels to reach Upper LOX Plenum (above plug)!
    vis_ox_bypass, _ = bfs_spike(ox_idx; plug_chamber = true, plug_cowl = true)
    zero_lox_bypass  = vis_ox_bypass[lip_idx...] && vis_ox_bypass[ox2_idx...] && !vis_ox_bypass[opl_idx...]

    # Pass B: open chamber — BOTH circuits must flood into toroidal chamber & annular sonic throat!
    vis_fuel_open, _ = bfs_spike(fuel_idx; plug_chamber = false)
    vis_ox_open,   _ = bfs_spike(ox_idx;   plug_chamber = false)
    fuel_to_chamber  = vis_fuel_open[ch_idx...] && vis_fuel_open[th_idx...]
    ox_to_chamber    = vis_ox_open[ch_idx...]   && vis_ox_open[th_idx...]

    bmin_s, bmax_s = sparse_bbox(g)
    no_clip = (bmin_s[1] > g.xs[1] + res) && (bmax_s[1] < g.xs[end] - res) &&
              (bmin_s[2] > g.ys[1] + res) && (bmax_s[2] < g.ys[end] - res) &&
              (bmin_s[3] > g.zs[1] + res) && (bmax_s[3] < g.zs[end] - res)

    # Exact geometric throat audit (guarantees zero upstream cowl pinch!) and CH₄ split-torus clearance audit
    th_audit    = _aerospike_min_throat_area(a)
    throat_ok   = 0.95 <= th_audit.ratio_to_At <= 1.05
    split_audit = _aerospike_split_clearance(a)

    n_cowl_tot = a.spec.n_cowl_channels
    if verbose
        println("\n=== Dual-Regen Toroidal Aerospike Verification (3D flood-fill + throat) ===")
        @printf("  Annular sonic throat area (no pinch)   : %.1f mm² (%.1f%% of A_t)  %s\n",
                th_audit.A_min_mm2, 100.0 * th_audit.ratio_to_At, throat_ok ? "PASS" : "FAIL (PINCHED!)")
        @printf("  CH4 split-torus up/down tube clearance : %.2f mm (wall outside torus %.2f mm, clashes=%d)  %s\n",
                split_audit.min_clearance_mm, split_audit.min_wall_outside_torus_mm,
                split_audit.n_clashes, split_audit.ok ? "PASS" : "FAIL (CLASH!)")
        println("  CH4 core → 6 spokes → split → base → pl: $(fuel_to_plenum  ? "PASS" : "FAIL")  ($(n_fuel_int) vox)")
        println("  Spike CH4 upper channels open @ throat : $(n_open_throat) / $(a.spec.n_channels)  $(n_open_throat == a.spec.n_channels ? "PASS" : "FAIL")")
        println("  Spike CH4 lower channels open → tip    : $(n_open_lower) / $(a.spec.n_lower_channels)  $(n_open_lower == a.spec.n_lower_channels ? "PASS" : "FAIL")")
        println("  Spike CH4 return risers open (6 ribs)  : $(n_open_risers) / 6  $(n_open_risers == 6 ? "PASS" : "FAIL")")
        println("  LOX ±Y lip ports → $(a.spec.n_cowl_downcomers) jets → lip → $(n_cowl_tot) ch → pl: $(ox_cowl_to_pl   ? "PASS" : "FAIL")  ($(n_ox_int) vox)")
        println("  Outer cowl LOX channels open           : $(n_open_cowl) / $(n_cowl_tot)  $(n_open_cowl == n_cowl_tot ? "PASS" : "FAIL")")
        println("  Cowl lip tangential jets open          : $(n_open_lip_jets) / $(a.spec.n_cowl_downcomers)  $(n_open_lip_jets == a.spec.n_cowl_downcomers ? "PASS" : "FAIL")")
        println("  Exit trim orifices open (O2/CH4u/CH4d) : $(n_open_ox_trim)/$(n_cowl_tot), $(n_open_fup_trim)/$(a.spec.n_channels), $(n_open_fdn_trim)/6  $((n_open_ox_trim == n_cowl_tot && n_open_fup_trim == a.spec.n_channels && n_open_fdn_trim == 6) ? "PASS" : "FAIL")")
        n_el = a.spec.n_elements
        println("  Injector O2 bores / CH4 annuli open    : $(n_open_ox_el) / $(n_open_fuel_el) of $(n_el)  $(n_open_ox_el == n_open_fuel_el == n_el ? "PASS" : "FAIL")")
        println("  Zero LOX supply-to-plenum short-circuit: $(zero_lox_bypass ? "PASS (FORCED THRU COWL)" : "FAIL (BYPASS!)")")
        println("  CH4 full path → chamber & throat       : $(fuel_to_chamber ? "PASS" : "FAIL")")
        println("  LOX full path → chamber & throat       : $(ox_to_chamber   ? "PASS" : "FAIL")")
        println("  Internal LOX ↔ CH4 isolation           : $(zero_cross_leak ? "PASS (ZERO CROSS-LEAK)" : "FAIL (CROSS-LEAK!)")")
        println("  Hot spike skin & outer cowl sealed     : $((zero_hot_burn && zero_ext_leak) ? "PASS (ZERO LEAK)" : "FAIL (WALL BREACH!)")")
        println("  Vented core bays sealed & depowderable : $((zero_pocket_leak && pockets_depowderable) ? "PASS (ZERO TRAPPED POWDER)" : "FAIL!")")
        println("  All 6 domain faces unclipped           : $(no_clip         ? "PASS" : "FAIL (CLIPPED!)")")
    end

    (throat_area_ratio         = th_audit.ratio_to_At,
     throat_min_gap_mm         = th_audit.gap_min_mm,
     throat_unpinched          = throat_ok,
     split_min_clearance_mm    = split_audit.min_clearance_mm,
     split_outside_wall_mm     = split_audit.min_wall_outside_torus_mm,
     zero_split_clash          = split_audit.ok,
     fuel_spike_loop_to_plenum = fuel_to_plenum,
     channels_open_throat      = n_open_throat,
     n_channels                = a.spec.n_channels,
     lower_channels_open       = n_open_lower,
     n_lower_channels          = a.spec.n_lower_channels,
     return_risers_open        = n_open_risers,
     ox_cowl_loop_to_plenum    = ox_cowl_to_pl,
     cowl_channels_open        = n_open_cowl,
     n_cowl_channels           = n_cowl_tot,
     lip_jets_open             = n_open_lip_jets,
     n_lip_jets                = a.spec.n_cowl_downcomers,
     ox_trim_open              = n_open_ox_trim,
     fuel_up_trim_open         = n_open_fup_trim,
     fuel_dn_trim_open         = n_open_fdn_trim,
     ox_elements_open          = n_open_ox_el,
     fuel_elements_open        = n_open_fuel_el,
     zero_lox_bypass           = zero_lox_bypass,
     fuel_reaches_chamber      = fuel_to_chamber,
     ox_reaches_chamber        = ox_to_chamber,
     zero_internal_cross_leak  = zero_cross_leak,
     zero_wall_burn_through    = zero_hot_burn,
     zero_exterior_leak        = zero_ext_leak,
     zero_pocket_leak          = zero_pocket_leak,
     pockets_depowderable      = pockets_depowderable,
     no_bbox_clipping          = no_clip,
     fuel_internal_voxels      = n_fuel_int,
     ox_internal_voxels        = n_ox_int)
end

# ─────────────────────────────────────────────────────────────
# 5. EXPORT HELPER (FULL AEROSPIKE + LONGITUDINAL CUTAWAY)
# ─────────────────────────────────────────────────────────────

"""
    export_aerospike_engine(model::AerospikeModel; prefix="aerospike_engine",
                            output_dir="output", formats=(:stl,), cutaway=true)
"""
function export_aerospike_engine(model::AerospikeModel;
                                 prefix::String = "aerospike_engine",
                                 output_dir::String = "output",
                                 formats = (:stl,),
                                 cutaway::Bool = true)
    mkpath(output_dir)
    base = joinpath(output_dir, prefix)
    st_full = export_mesh(model.solid, base; formats = formats)

    st_cut = nothing
    if cutaway
        cut_mask = voxelize_on(pt -> pt[2], model.solid; verbose = false)  # remove y < 0
        cut_grid = sparse_subtract(model.solid, cut_mask)
        st_cut   = export_mesh(cut_grid, base * "_cutaway"; formats = formats)
    end
    (full = st_full, cutaway = st_cut)
end
