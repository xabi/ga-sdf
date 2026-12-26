# ============================================================
#  models/rocket_engine.jl — Monolithic Regeneratively-Cooled
#  Rocket Thrust Chamber + Coaxial Swirl Injector Assembly
# ============================================================
#
#  LEAP 71 / Noyron-style integrated Methalox (LOX/CH4) rocket engine:
#    RocketEngineSpec → size_rocket_engine(spec)
#                     → build_rocket_engine(sizing; resolution)
#                     → verify_rocket_engine(model)
#                     → export_rocket_engine(model)
#
#  Closed-loop internal propellant routing (single printable piece):
#    1. Liquid Methane (Fuel) enters radial port (+X) on nozzle skirt →
#       bottom annular torus → N tapered helical channels inside the Rao
#       bell & chamber wall → feeds DIRECTLY into the Injector Fuel Plenum →
#       7 coaxial fuel annuli → combustion chamber!
#    2. Liquid Oxygen (LOX) enters axial port (+Z) on ellipsoidal dome →
#       flows around 6 internal Lattice structural ribs → 21 GA-rotated
#       tangential swirl slots → 7 recessed coaxial swirl posts → chamber!
#    3. Single monolithic pressure shell with integral test-stand mounting
#       flange (12 PGA-placed bolt holes) at the chamber-injector junction.

# ─────────────────────────────────────────────────────────────
# 1. SPECIFICATION & SIZING TYPES
# ─────────────────────────────────────────────────────────────

"""
    RocketEngineSpec(; kwargs...)

Top-level specification for an integrated monolithic Methalox rocket engine
combining a regeneratively-cooled Rao bell nozzle and coaxial swirl injector.
"""
struct RocketEngineSpec
    thrust_N           :: Float64
    p_c_Pa             :: Float64
    OF_ratio           :: Float64
    fluid_ox           :: FluidProps
    fluid_fuel         :: FluidProps    # liquid at the pump and inlet port
    coolant            :: Symbol        # real-fluid table of the same fuel (:ch4)
    p_fuel_cool_in_Pa  :: Float64       # fuel pressure at the regen inlet manifold
    roughness_um       :: Float64       # channel roughness (LPBF) [µm]
    γ_gas              :: Float64
    T_c_K              :: Float64
    M_mol              :: Float64
    mu_g               :: Float64
    cp_g               :: Float64
    Pr_g               :: Float64
    expansion_ratio    :: Float64
    contraction_ratio  :: Float64
    L_star_m           :: Float64
    bell_frac          :: Float64
    # Cooling & thermal limits
    T_fuel_in_K        :: Float64
    dp_regen_max_Pa    :: Float64
    T_wall_max_K       :: Float64
    λ_wall_W_mK        :: Float64
    σ_y_Pa             :: Float64
    safety_factor      :: Float64
    t_hot_mm           :: Float64
    t_cold_mm          :: Float64
    rib_min_mm         :: Float64
    rib_max_mm         :: Float64
    r_ch_min_mm        :: Float64
    r_ch_max_mm        :: Float64
    spiral_turns       :: Float64
    # Injector parameters
    dp_frac_ox         :: Float64
    dp_frac_fuel_inj   :: Float64
    Cd_ox              :: Float64
    Cd_fuel            :: Float64
    Cd_trim            :: Float64       # channel-exit trim orifice Cd (unmeasured assumption)
    n_elements         :: Int
    n_swirl_slots      :: Int
    sleeve_t_mm        :: Float64
    gap_min_mm         :: Float64
    recess_mm          :: Float64
    # External test-stand mounting ring
    n_bolts              :: Int
    r_bolt_mm            :: Float64
    # Additive manufacturing (LPBF metal 3D printing)
    lpbf_self_supporting :: Bool
end

function RocketEngineSpec(;
        thrust_N          = 10_000.0,
        p_c_Pa            = 3.0e6,
        OF_ratio          = 3.2,
        fluid_ox          = fluid(:lox),
        fluid_fuel        = fluid(:lch4),    # liquid CH₄ @ 114 K (pump and inlet port)
        coolant           = :ch4,
        p_fuel_cool_in_Pa = 6.0e6,           # supercritical along the whole jacket
        roughness_um      = 15.0,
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
        T_fuel_in_K       = 115.0,
        dp_regen_max_Pa   = 800_000.0,
        T_wall_max_K      = 900.0,
        λ_wall_W_mK       = 320.0,           # CuCrZr
        σ_y_Pa            = 300e6,
        safety_factor     = 1.8,
        t_hot_mm          = 1.4,
        t_cold_mm         = 1.8,
        rib_min_mm        = 1.3,
        rib_max_mm        = 4.5,
        r_ch_min_mm       = 0.85,
        r_ch_max_mm       = 2.2,
        spiral_turns      = 0.45,
        dp_frac_ox        = 0.20,
        dp_frac_fuel_inj  = 0.15,
        Cd_ox             = 0.58,
        Cd_fuel           = 0.65,
        Cd_trim           = 0.70,
        n_elements        = 7,
        n_swirl_slots     = 3,
        sleeve_t_mm       = 1.6,
        gap_min_mm        = 1.2,
        recess_mm         = 1.6,
        n_bolts           = 12,
        r_bolt_mm         = 2.4,
        lpbf_self_supporting = true)
    n_elements ∈ (7, 19) || error("RocketEngineSpec: n_elements must be 7 or 19")
    RocketEngineSpec(
        Float64(thrust_N), Float64(p_c_Pa), Float64(OF_ratio),
        fluid_ox, fluid_fuel, coolant, Float64(p_fuel_cool_in_Pa), Float64(roughness_um),
        Float64(γ_gas), Float64(T_c_K), Float64(M_mol),
        Float64(mu_g), Float64(cp_g), Float64(Pr_g),
        Float64(expansion_ratio), Float64(contraction_ratio),
        Float64(L_star_m), Float64(bell_frac),
        Float64(T_fuel_in_K), Float64(dp_regen_max_Pa), Float64(T_wall_max_K),
        Float64(λ_wall_W_mK), Float64(σ_y_Pa), Float64(safety_factor),
        Float64(t_hot_mm), Float64(t_cold_mm), Float64(rib_min_mm), Float64(rib_max_mm),
        Float64(r_ch_min_mm), Float64(r_ch_max_mm), Float64(spiral_turns),
        Float64(dp_frac_ox), Float64(dp_frac_fuel_inj),
        Float64(Cd_ox), Float64(Cd_fuel), Float64(Cd_trim),
        Int(n_elements), Int(n_swirl_slots),
        Float64(sleeve_t_mm), Float64(gap_min_mm), Float64(recess_mm),
        Int(n_bolts), Float64(r_bolt_mm), Bool(lpbf_self_supporting))
end

"""
    RocketEngineSizing

Unified propulsion, regenerative-cooling, and coaxial-injector sizing sharing
the exact same chamber radius `R_chamber_mm`, mass flows, and axial interface
plane `z_face_mm = nozzle.z_top_mm`.
"""
struct RocketEngineSizing
    spec             :: RocketEngineSpec
    feasible         :: Bool      # nozzle feasible and enough pressure left for the injector
    nozzle           :: RegenNozzleSizing
    # Coupled injector dimensions (matched exactly to nozzle.R_chamber_mm)
    m_dot_ox_kg_s    :: Float64
    m_dot_fuel_kg_s  :: Float64
    r_ox_mm          :: Float64
    r_slot_mm        :: Float64
    r_post_out_mm    :: Float64
    gap_fuel_mm      :: Float64
    r_fuel_out_mm    :: Float64
    element_rings    :: Vector{Tuple{Float64, Int}}
    dp_ox_Pa         :: Float64
    dp_fuel_inj_Pa   :: Float64
    dp_fuel_trim_Pa  :: Float64   # excess jacket outlet pressure dissipated across the channel-exit trim
    r_fuel_trim_mm   :: Float64   # printable trim throat radius at the exit of each regen channel [mm]
    fuel_trim        :: NamedTuple # `_trim_orifice` state (r_req, G, v, ρ_exit, T_exit, choked, ...)
    dp_fuel_total_Pa :: Float64   # regen jacket + trim + injector fuel annulus
    T_fuel_inj_K     :: Float64   # CH₄ temperature delivered by the regen jacket
    ρ_fuel_inj_kg_m3 :: Float64   # its density in the injector plenum
    v_ox_m_s         :: Float64
    v_fuel_inj_m_s   :: Float64
    swirl_number     :: Float64
    # Integrated head geometry [mm] (anchored at z_face_mm = nozzle.z_top_mm)
    z_face_mm        :: Float64
    t_face_mm        :: Float64
    h_fuel_plenum_mm :: Float64
    t_bulkhead_mm    :: Float64
    H_dome_mm        :: Float64
    h_swirl_cup_mm   :: Float64
    t_head_shell_mm  :: Float64
    r_ox_inlet_mm    :: Float64
    R_fuel_plenum_mm :: Float64   # outer radius of injector fuel plenum (receives the regen channels)
    R_mount_flange_mm:: Float64
    R_bolt_circle_mm :: Float64
    t_mount_flange_mm:: Float64
    total_height_mm  :: Float64
end

function Base.show(io::IO, e::RocketEngineSizing)
    n = e.nozzle
    p = e.spec
    println(io, "RocketEngineSizing — Monolithic $(round(p.thrust_N/1e3,digits=1)) kN Methalox Thruster (feasible=$(e.feasible))")
    @printf(io, "  Propulsion : Pc=%.2f MPa  O/F=%.2f  Isp=%.0f s  ṁ=%.2f kg/s (LOX=%.2f, CH4=%.2f)\n",
            p.p_c_Pa/1e6, p.OF_ratio, n.Isp_s, n.m_dot_tot_kg_s, e.m_dot_ox_kg_s, e.m_dot_fuel_kg_s)
    @printf(io, "  Envelope   : R_c=%.1f → R_t=%.1f → R_e=%.1f mm   H_total=%.1f mm\n",
            n.R_chamber_mm, n.R_throat_mm, n.R_exit_mm, e.total_height_mm)
    @printf(io, "  Regen Bell : %d helical channels (r=%.2f→%.2f mm)  T_wall=%.0f K  ΔP_regen=%.0f kPa\n",
            n.n_channels, n.r_ch_throat_mm, n.r_ch_max_mm, n.T_wall_hot_K, n.dp_Pa/1e3)
    @printf(io, "  Injector   : %d coaxial swirl elems (%d slots, S=%.2f)  r_ox=%.2f  gap_fuel=%.2f mm\n",
            p.n_elements, p.n_swirl_slots, e.swirl_number, e.r_ox_mm, e.gap_fuel_mm)
    @printf(io, "  Feed ΔP    : ΔP_ox=%.0f kPa   ΔP_fuel_total=%.0f kPa (regen %.0f + trim %.0f + inj %.0f)\n",
            e.dp_ox_Pa/1e3, e.dp_fuel_total_Pa/1e3, n.dp_Pa/1e3, e.dp_fuel_trim_Pa/1e3, e.dp_fuel_inj_Pa/1e3)
    ft = e.fuel_trim
    @printf(io, "  CH4 Trim   : %d exit orifices r=%.2f mm (v=%.0f m/s, %s, Cd=%.2f)\n",
            n.n_channels, e.r_fuel_trim_mm, ft.v_m_s, ft.choked ? "CHOKED" : "subsonic", p.Cd_trim)
    @printf(io, "  Fuel state : CH4 injected at %.0f K, %.1f kg/m³, %.0f m/s\n",
            e.T_fuel_inj_K, e.ρ_fuel_inj_kg_m3, e.v_fuel_inj_m_s)
end

# ─────────────────────────────────────────────────────────────
# 2. COUPLED ENGINE SIZING
# ─────────────────────────────────────────────────────────────

"""
    size_rocket_engine(spec::RocketEngineSpec; verbose=true) → RocketEngineSizing

Size the regeneratively-cooled Rao bell nozzle and coaxial swirl injector
jointly from the same propulsion point, aligning chamber radius, mass flows,
and direct internal regen-channel-to-fuel-plenum transfer.
"""
function size_rocket_engine(spec::RocketEngineSpec; verbose::Bool = true)
    # 1. Size the regeneratively-cooled nozzle & chamber first
    noz_spec = RegenNozzleSpec(
        thrust_N          = spec.thrust_N,
        p_c_Pa            = spec.p_c_Pa,
        OF_ratio          = spec.OF_ratio,
        γ_gas             = spec.γ_gas,
        T_c_K             = spec.T_c_K,
        M_mol             = spec.M_mol,
        mu_g              = spec.mu_g,
        cp_g              = spec.cp_g,
        Pr_g              = spec.Pr_g,
        expansion_ratio   = spec.expansion_ratio,
        contraction_ratio = spec.contraction_ratio,
        L_star_m          = spec.L_star_m,
        bell_frac         = spec.bell_frac,
        coolant           = spec.coolant,
        p_cool_in_Pa      = spec.p_fuel_cool_in_Pa,
        roughness_um      = spec.roughness_um,
        T_cool_in_K       = spec.T_fuel_in_K,
        dp_max_Pa         = spec.dp_regen_max_Pa,
        T_wall_max_K      = spec.T_wall_max_K,
        λ_wall_W_mK       = spec.λ_wall_W_mK,
        σ_y_Pa            = spec.σ_y_Pa,
        safety_factor     = spec.safety_factor,
        t_hot_mm          = spec.t_hot_mm,
        t_cold_mm         = spec.t_cold_mm,
        rib_min_mm        = spec.rib_min_mm,
        rib_max_mm        = spec.rib_max_mm,
        r_ch_min_mm       = spec.r_ch_min_mm,
        r_ch_max_mm       = spec.r_ch_max_mm,
        spiral_turns      = spec.spiral_turns,
        n_bolts           = spec.n_bolts,
        r_bolt_mm         = spec.r_bolt_mm,
    )
    noz = size_regen_nozzle(noz_spec; verbose=false)

    # 2. Size the coaxial swirl injector directly onto `noz.R_chamber_mm`
    R_c = noz.R_chamber_mm
    m_dot_fuel = noz.m_dot_cool_kg_s
    m_dot_ox   = noz.m_dot_tot_kg_s - m_dot_fuel
    m_ox_el    = m_dot_ox   / spec.n_elements
    m_fuel_el  = m_dot_fuel / spec.n_elements

    dp_ox_target = spec.dp_frac_ox * spec.p_c_Pa
    A_ox_m2 = m_ox_el / (spec.Cd_ox * sqrt(2.0 * spec.fluid_ox.ρ * dp_ox_target))
    r_ox_mm = max(sqrt(A_ox_m2 / π) * 1e3, 1.8)
    A_ox_act = π * (r_ox_mm * 1e-3)^2
    dp_ox_Pa = (m_ox_el / (spec.Cd_ox * A_ox_act))^2 / (2.0 * spec.fluid_ox.ρ)
    v_ox = m_ox_el / (spec.fluid_ox.ρ * A_ox_act)

    A_slot_each = 0.85 * A_ox_act / spec.n_swirl_slots
    r_slot_mm   = clamp(sqrt(A_slot_each / π) * 1e3, 1.0, 0.56 * r_ox_mm)
    r_arm_mm    = max(r_ox_mm - r_slot_mm, 0.4)
    swirl_S     = (r_arm_mm * r_ox_mm) / (spec.n_swirl_slots * r_slot_mm^2)

    r_post_out_mm = r_ox_mm + spec.sleeve_t_mm
    dp_f_target   = spec.dp_frac_fuel_inj * spec.p_c_Pa
    # The jacket delivers hot, gas-like CH₄: size the annulus on that state, not on the
    # liquid. T is kept across the trim throttle (Joule-Thomson cooling neglected).
    # An infeasible jacket has no outlet state; fall back to the liquid density.
    T_f_inj = noz.T_cool_out_K
    ρ_f_inj = isnan(T_f_inj) ? spec.fluid_fuel.ρ :
              cryo_props(spec.coolant, spec.p_c_Pa + dp_f_target, T_f_inj).ρ
    A_f_target    = m_fuel_el / (spec.Cd_fuel * sqrt(2.0 * ρ_f_inj * dp_f_target))
    r_f_out_hyd   = sqrt((r_post_out_mm * 1e-3)^2 + A_f_target / π) * 1e3
    gap_fuel_mm   = max(r_f_out_hyd - r_post_out_mm, spec.gap_min_mm)
    r_fuel_out_mm = r_post_out_mm + gap_fuel_mm
    A_f_act       = π * ((r_fuel_out_mm * 1e-3)^2 - (r_post_out_mm * 1e-3)^2)
    dp_fuel_inj   = (m_fuel_el / (spec.Cd_fuel * A_f_act))^2 / (2.0 * ρ_f_inj)
    v_fuel_inj    = m_fuel_el / (ρ_f_inj * A_f_act)
    p_fuel_plenum = spec.p_c_Pa + dp_fuel_inj
    dp_fuel_trim  = noz.cooling.p_out_Pa - p_fuel_plenum
    m_fuel_ch     = m_dot_fuel / noz.n_channels
    fuel_trim     = noz.cooling.status === :ok ?
                    _trim_orifice(spec.coolant, noz.cooling.p_out_Pa, noz.cooling.T_out_K,
                                  p_fuel_plenum, m_fuel_ch, spec.Cd_trim, noz.r_ch_max_mm) :
                    _trim_orifice(spec.coolant, NaN, NaN,
                                  p_fuel_plenum, m_fuel_ch, spec.Cd_trim, noz.r_ch_max_mm)
    feasible      = noz.feasible && dp_fuel_trim >= 0.0 && fuel_trim.single_phase

    # Ring placement strictly inside R_c with safe wall margin
    if spec.n_elements == 7
        r_ring1 = clamp(0.56 * R_c, 2.0 * r_fuel_out_mm + 3.5, R_c - r_fuel_out_mm - 4.0)
        rings = [(0.0, 1), (r_ring1, 6)]
    else
        r_ring2 = R_c - r_fuel_out_mm - 3.5
        r_ring1 = 0.5 * r_ring2
        rings = [(0.0, 1), (r_ring1, 6), (r_ring2, 12)]
    end

    # 3. Seamless hydraulic interface: Fuel plenum radius matches outer edge of regen channels!
    R_ch_top       = R_c + spec.t_hot_mm + noz.r_ch_max_mm
    R_fuel_plenum  = R_ch_top + noz.r_ch_max_mm + 0.8   # envelopes all rising channels cleanly
    p_head_max     = max(spec.p_c_Pa + dp_ox_Pa, noz.cooling.p_out_Pa)
    σ_allow        = spec.σ_y_Pa / spec.safety_factor
    t_lame         = R_fuel_plenum * (sqrt((σ_allow + p_head_max) / (σ_allow - p_head_max)) - 1.0)
    t_head_shell   = max(t_lame, spec.t_cold_mm + 1.2, 3.0)

    t_face_mm      = max(spec.recess_mm + 3.0, 4.6)
    h_fuel_plenum  = spec.lpbf_self_supporting ? 8.5 : 11.0
    t_bulkhead_mm  = max(1.3 * t_head_shell, 4.2)
    h_swirl_cup    = max(2.8 * r_slot_mm + 2.4, 6.2)

    Q_ox_m3s       = m_dot_ox / spec.fluid_ox.ρ
    r_ox_inlet_mm  = clamp(nozzle_radius(Q_ox_m3s; v_target=8.0) * 1e3, 5.5, 0.36 * R_c)

    # Integral test-stand mounting ring at chamber/injector junction
    R_head_outer   = R_fuel_plenum + t_head_shell
    R_bolt_circle  = R_head_outer + spec.r_bolt_mm + 4.5
    R_mount_flange = R_bolt_circle + spec.r_bolt_mm + 4.5
    t_mount_flange = max(2.0 * t_head_shell, 7.0)

    z_face_mm      = noz.z_top_mm
    L_ox_noz       = spec.lpbf_self_supporting ? 8.5 : 11.0
    if spec.lpbf_self_supporting
        # Self-supporting 46° nested conical injector vault + 47° conical ogive LOX dome
        # (total height ~320 mm — fits cleanly inside a standard EOS M290 250×250×325 mm!)
        α_vault  = tan(deg2rad(46.0))
        α_dome   = tan(deg2rad(47.0))
        vault_h  = α_vault * max(R_fuel_plenum - r_fuel_out_mm, 0.0)
        cup_cap  = r_post_out_mm * α_dome
        H_dome_mm = vault_h + h_swirl_cup + cup_cap + 5.5
    else
        H_dome_mm = max(0.72 * R_c, h_swirl_cup + 10.0)
    end
    z_top_total    = z_face_mm + t_face_mm + h_fuel_plenum + t_bulkhead_mm + H_dome_mm + L_ox_noz
    total_height   = z_top_total - noz.z_exit_mm

    sizing = RocketEngineSizing(
        spec, feasible, noz,
        m_dot_ox, m_dot_fuel,
        r_ox_mm, r_slot_mm, r_post_out_mm, gap_fuel_mm, r_fuel_out_mm, rings,
        dp_ox_Pa, dp_fuel_inj, dp_fuel_trim, fuel_trim.r_mm, fuel_trim, spec.p_fuel_cool_in_Pa - spec.p_c_Pa,
        T_f_inj, ρ_f_inj,
        v_ox, v_fuel_inj, swirl_S,
        z_face_mm, t_face_mm, h_fuel_plenum, t_bulkhead_mm, H_dome_mm, h_swirl_cup,
        t_head_shell, r_ox_inlet_mm, R_fuel_plenum,
        R_mount_flange, R_bolt_circle, t_mount_flange, total_height)
    verbose && println(sizing)
    sizing
end

# ─────────────────────────────────────────────────────────────
# 3. MONOLITHIC SPARSEGRID + PGA + LATTICE ENGINE BUILDER
# ─────────────────────────────────────────────────────────────

"""
    RocketEngineModel

Complete monolithic voxelized rocket thrust chamber + coaxial swirl injector.
"""
struct RocketEngineModel
    sizing              :: RocketEngineSizing
    resolution_mm       :: Float32
    solid               :: SparseGrid
    throat_ch_centers   :: Vector{Vec3}
    trim_ch_centers     :: Vector{Vec3}
    element_centers     :: Vector{Vec3}
    bolt_centers        :: Vector{Vec3}
    # Probe points for end-to-end 3D flood-fill verification
    fuel_inlet_pt       :: Vec3     # bottom skirt radial Methane inlet (+X)
    ox_inlet_pt         :: Vec3     # top dome axial LOX inlet (+Z)
    fuel_plenum_pt      :: Vec3     # inside injector fuel plenum (verifies regen → injector handoff!)
    chamber_probe_pt    :: Vec3     # inside combustion chamber below hot face
    throat_probe_pt     :: Vec3     # center of nozzle throat (z = 0)
end

# Exact 2D LPBF teardrop SDF (circle of radius rm + tangent 48° V-roof ridge strictly above v >= rm*cosθ).
# Every down-facing roof face has angle 48° from horizontal (42° < 45° overhang!) with zero side wings.
@inline function _sdf_teardrop_2d(u::Float32, v::Float32, rm::Float32)
    sinθ = 0.7431448f0   # sin(48°)
    cosθ = 0.6691306f0   # cos(48°)
    d_circ = hypot(u, v) - rm
    d_roof = max(abs(u) * sinθ + v * cosθ - rm, rm * cosθ - v)
    min(d_circ, d_roof)
end

# Conical self-supporting injector vault elevation z_vault(r) for LPBF mode (flat z_face otherwise).
@inline function _engine_vault_z(e::RocketEngineSizing, r::Float32)
    if e.spec.lpbf_self_supporting
        α_v = 1.0355303f0   # tan(46°) → 44° overhang from vertical (< 45°!)
        Float32(e.z_face_mm) + α_v * max(Float32(e.R_fuel_plenum_mm) - max(r, Float32(e.r_fuel_out_mm)), 0f0)
    else
        Float32(e.z_face_mm)
    end
end

function _rocket_engine_geometry_params(e::RocketEngineSizing)
    n = e.nozzle
    p = e.spec
    R_t    = n.R_throat_mm
    R_c    = n.R_chamber_mm
    R_e    = n.R_exit_mm
    L_conv = n.L_conv_mm
    L_div  = n.L_div_mm
    z_exit = n.z_exit_mm
    z_face = e.z_face_mm

    t_hot  = p.t_hot_mm
    t_cold = max(p.t_cold_mm, n.wall_t_total_mm - p.t_hot_mm - 2.0 * n.r_ch_throat_mm)
    r_ch_t = n.r_ch_throat_mm
    r_ch_w = n.r_ch_max_mm

    r_ch_at(z::Float64) = _nozzle_channel_radius(z, r_ch_t, r_ch_w, R_t)
    function ch_center_r(z::Float64)
        slope = _nozzle_inner_slope(z, R_t, R_c, R_e, L_conv, L_div)
        sec_α = sqrt(1.0 + slope * slope)
        _nozzle_inner_radius(z, R_t, R_c, R_e, L_conv, L_div) + (t_hot + r_ch_at(z)) * sec_α
    end

    z_fuel_lo  = z_face + e.t_face_mm
    z_fuel_hi  = z_fuel_lo + e.h_fuel_plenum_mm
    z_fuel_mid = 0.5 * (z_fuel_lo + z_fuel_hi)
    z_bulk_hi  = z_fuel_hi + e.t_bulkhead_mm
    z_dome_top = z_bulk_hi + e.H_dome_mm
    L_ox_noz   = p.lpbf_self_supporting ? 8.5 : 11.0
    z_ox_top   = z_dome_top + L_ox_noz
    α_dome     = tan(deg2rad(47.0))
    z_dome_base = p.lpbf_self_supporting ?
                  (z_dome_top - α_dome * max(R_c - e.r_ox_inlet_mm, 1.0)) : z_bulk_hi

    r_mani    = n.r_mani_tube_mm
    r_port    = n.r_port_mm
    t_mani_sh = max(t_cold * 1.15, 2.2)
    z_mani_lo = z_exit + r_mani + t_mani_sh + 2.0
    r_in_band_lo = maximum(_nozzle_inner_radius(clamp(z, z_exit, z_face), R_t, R_c, R_e, L_conv, L_div)
                           for z in range(z_mani_lo - r_mani, z_mani_lo + r_mani; length=11))
    R_torus_lo = max(ch_center_r(z_mani_lo) + 0.85 * r_mani,
                     r_in_band_lo + t_hot + 1.5 * r_ch_w + r_mani)
    L_port    = 11.0
    x_port_lo = R_torus_lo + r_mani + t_mani_sh + L_port

    t_hsh         = Float32(e.t_head_shell_mm)
    r_ox_in       = Float32(e.r_ox_inlet_mm)
    flange_ox_r   = r_ox_in + t_hsh + 4.5f0
    flange_port_r = Float32(r_port + t_mani_sh + 3.5)
    flange_port_t = max(Float32(t_mani_sh * 1.2), 3.0f0)

    (z_fuel_lo=z_fuel_lo, z_fuel_hi=z_fuel_hi, z_fuel_mid=z_fuel_mid,
     z_bulk_hi=z_bulk_hi, z_dome_base=z_dome_base, z_dome_top=z_dome_top, z_ox_top=z_ox_top,
     t_cold=t_cold, r_mani=r_mani, r_port=r_port, t_mani_sh=t_mani_sh,
     z_mani_lo=z_mani_lo, R_torus_lo=R_torus_lo, x_port_lo=x_port_lo,
     flange_ox_r=flange_ox_r, flange_port_r=flange_port_r, flange_port_t=flange_port_t)
end

"""
    rocket_engine_ports(e::RocketEngineSizing) → NamedTuple

Return the PGA `PortFrame`s of the monolithic rocket engine in its local frame:
- `ox_inlet`   : axial `+Z` LOX dome inlet flange
- `fuel_inlet` : radial `+X` bottom-skirt Fuel inlet flange
"""
function rocket_engine_ports(e::RocketEngineSizing)
    gp = _rocket_engine_geometry_params(e)
    ox_inlet = PortFrame(
        motor_from_frame(Vec3(0f0, 0f0, Float32(gp.z_ox_top)), Vec3(0f0, 0f0, 1f0)),
        Float32(e.r_ox_inlet_mm), gp.flange_ox_r, :ox_inlet)
    fuel_inlet = PortFrame(
        motor_from_frame(Vec3(Float32(gp.x_port_lo), 0f0, Float32(gp.z_mani_lo)), Vec3(1f0, 0f0, 0f0)),
        Float32(gp.r_port), gp.flange_port_r, :fuel_inlet)
    (ox_inlet = ox_inlet, fuel_inlet = fuel_inlet)
end

"""
    build_rocket_engine(sizing::RocketEngineSizing; resolution=0.35f0,
                        add_dome_truss=true, dom=nothing, verbose=true) → RocketEngineModel

Build the complete monolithic 3D Methalox rocket engine in a single `SparseGrid`:
- Converging-diverging Rao bell + cylindrical combustion chamber
- `n_channels` PGA-replicated tapered helical cooling channels feeding DIRECTLY from the
  bottom skirt torus into the Injector's Lower Fuel Plenum
- Coaxial Swirl Injector Head (7 PGA-placed coaxial elements, 21 GA-rotated
  tangential swirl slots, internal `Lattice` dome ribs, axial LOX dome)
- Integral test-stand mounting flange (12 PGA bolt holes)
"""
function build_rocket_engine(e::RocketEngineSizing;
                             resolution::Real = 0.35f0,
                             add_dome_truss::Bool = true,
                             dom::Union{Nothing, SparseGrid} = nothing,
                             verbose::Bool = true)
    res = Float32(resolution)
    n   = e.nozzle
    p   = e.spec

    R_t    = n.R_throat_mm
    R_c    = n.R_chamber_mm
    R_e    = n.R_exit_mm
    L_conv = n.L_conv_mm
    L_div  = n.L_div_mm
    z_exit = n.z_exit_mm
    z_face = e.z_face_mm

    t_hot  = p.t_hot_mm
    gp     = _rocket_engine_geometry_params(e)
    t_cold = gp.t_cold
    r_ch_t = n.r_ch_throat_mm
    r_ch_w = n.r_ch_max_mm

    @inline function r_ch_at(z::Float64)
        w = 1.0 - exp(-(z / max(0.85 * R_t, 12.0))^2)
        r_ch_t + (r_ch_w - r_ch_t) * w
    end

    @inline function wall_rad_offset(z::Float64)
        slope = _nozzle_inner_slope(z, R_t, R_c, R_e, L_conv, L_div)
        sec_α = sqrt(1.0 + slope * slope)
        (t_hot + 2.0 * r_ch_at(z) + t_cold) * sec_α
    end

    @inline function ch_center_r(z::Float64)
        slope = _nozzle_inner_slope(z, R_t, R_c, R_e, L_conv, L_div)
        sec_α = sqrt(1.0 + slope * slope)
        _nozzle_inner_radius(z, R_t, R_c, R_e, L_conv, L_div) + (t_hot + r_ch_at(z)) * sec_α
    end

    # Key Z stations (z = 0 is throat; z_face is injector hot face)
    z_fuel_lo  = gp.z_fuel_lo
    z_fuel_hi  = gp.z_fuel_hi
    z_fuel_mid = gp.z_fuel_mid
    z_bulk_hi  = gp.z_bulk_hi
    z_dome_top = gp.z_dome_top
    z_ox_top   = gp.z_ox_top

    # Bottom skirt annular Fuel inlet manifold (safe clearance from hot liner)
    r_mani    = gp.r_mani
    r_port    = gp.r_port
    t_mani_sh = gp.t_mani_sh
    z_mani_lo = gp.z_mani_lo
    R_torus_lo = gp.R_torus_lo
    x_port_lo = gp.x_port_lo

    # Injector radii
    R_fuel_pl  = Float32(e.R_fuel_plenum_mm)
    t_hsh      = Float32(e.t_head_shell_mm)
    R_head_out = R_fuel_pl + t_hsh
    R_c_f      = Float32(R_c)
    H_dome_f   = Float32(e.H_dome_mm)
    H_dome_out = H_dome_f + t_hsh
    r_ox       = Float32(e.r_ox_mm)
    r_slot     = Float32(e.r_slot_mm)
    r_post_out = Float32(e.r_post_out_mm)
    r_fuel_out = Float32(e.r_fuel_out_mm)
    r_ox_in    = Float32(e.r_ox_inlet_mm)
    recess     = Float32(p.recess_mm)

    # PGA placement of coaxial elements and mounting flange bolts
    z_axis = pga_zaxis()
    elem_centers = Vec3[]
    for (r_ring, n_el) in e.element_rings
        if r_ring <= 1e-6 || n_el == 1
            push!(elem_centers, Vec3(0f0, 0f0, 0f0))
        else
            append!(elem_centers, radial_copies(Vec3(Float32(r_ring), 0f0, 0f0), n_el - 1, z_axis...))
        end
    end
    R_bolt   = Float32(e.R_bolt_circle_mm)
    R_mflg   = Float32(e.R_mount_flange_mm)
    t_mflg   = Float32(e.t_mount_flange_mm)
    r_bolt   = Float32(p.r_bolt_mm)
    bolt_centers = radial_copies(Vec3(R_bolt, 0f0, 0f0), p.n_bolts - 1, z_axis...)

    # Probe points for end-to-end verification
    lpbf             = p.lpbf_self_supporting
    fuel_inlet_pt    = Vec3(Float32(x_port_lo) - 2f0 * res, 0f0, Float32(z_mani_lo))
    ox_inlet_pt      = Vec3(0f0, 0f0, Float32(z_ox_top) - 2f0 * res)
    # Fuel plenum probe sits halfway between center post and ring posts (follows conical vault!)
    r_fpl_probe      = length(e.element_rings) >= 2 ? Float32(0.5 * e.element_rings[2][1]) : 12f0
    z_fpl_probe      = _engine_vault_z(e, r_fpl_probe) + Float32(e.t_face_mm + 0.5 * e.h_fuel_plenum_mm)
    fuel_plenum_pt   = Vec3(r_fpl_probe, 0f0, z_fpl_probe)
    chamber_probe_pt = Vec3(0f0, 0f0, Float32(z_face) - 10f0)
    throat_probe_pt  = Vec3(0f0, 0f0, 0f0)

    # Bounding box
    flange_ox_r   = gp.flange_ox_r
    flange_port_r = gp.flange_port_r
    flange_port_t = gp.flange_port_t
    pad = Float32(t_hsh) + 6f0 * res

    x_lo = -max(R_mflg + pad, Float32(R_torus_lo + r_mani + t_mani_sh) + pad)
    x_hi =  max(R_mflg + pad, Float32(x_port_lo) + pad)
    y_ext = max(R_mflg + pad, Float32(R_torus_lo + r_mani + t_mani_sh) + pad)
    z_lo = Float32(z_exit) - 4f0 * res
    z_hi = Float32(z_ox_top) + pad

    t0 = time()
    if dom === nothing
        dom = make_grid(Vec3(x_lo, -y_ext, z_lo), Vec3(x_hi, y_ext, z_hi), res; bg_value = 10f0 * res)
    else
        res = voxel_size(dom)
    end
    verbose && println("\n=== build_rocket_engine ($(n.n_channels) regen ch + $(p.n_elements) swirl elems, res=$(res) mm) ===")
    verbose && println("  Domain : $(dom.dims[1])×$(dom.dims[2])×$(dom.dims[3]) voxels  (H=$(round(e.total_height_mm,digits=1)) mm)")

    # Pre-tabulate bell wall inner/outer radii along Z
    n_tab = 512
    z_tab_lo = z_exit - 4.0
    z_tab_hi = z_face + 4.0
    inv_dz   = Float32((n_tab - 1) / (z_tab_hi - z_tab_lo))
    r_in_tab  = Vector{Float32}(undef, n_tab)
    r_out_tab = Vector{Float32}(undef, n_tab)
    sec_tab   = Vector{Float32}(undef, n_tab)
    for idx in 1:n_tab
        z = z_tab_lo + (idx - 1) * (z_tab_hi - z_tab_lo) / (n_tab - 1)
        zc = clamp(z, z_exit, z_face)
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

    # Float32 constants for inner SDF closures
    z_exit_f      = Float32(z_exit)
    z_face_f      = Float32(z_face)
    t_face_f      = Float32(e.t_face_mm)
    h_fpl_f       = Float32(e.h_fuel_plenum_mm)
    t_bulk_f      = Float32(e.t_bulkhead_mm)
    z_fuel_lo_f   = Float32(z_fuel_lo)
    z_fuel_hi_f   = Float32(z_fuel_hi)
    z_bulk_hi_f   = Float32(z_bulk_hi)
    z_dome_base_f = Float32(gp.z_dome_base)
    z_dome_top_f  = Float32(z_dome_top)
    z_ox_top_f    = Float32(z_ox_top)
    z_mani_lo_f   = Float32(z_mani_lo)
    R_tor_lo_f    = Float32(R_torus_lo)
    r_mani_f      = Float32(r_mani)
    r_mani_out    = Float32(r_mani + t_mani_sh)
    r_port_f      = Float32(r_port)
    r_port_out    = Float32(r_port + t_mani_sh)
    x_port_lo_f   = Float32(x_port_lo)
    α_vault_f     = 1.0355303f0   # tan(46°)
    sec_vault_f   = sqrt(1f0 + α_vault_f * α_vault_f)
    α_dome_f      = 1.0723687f0   # tan(47°)
    sec_dome_f    = sqrt(1f0 + α_dome_f * α_dome_f)
    R_ch_wall_out = Float32(R_c + wall_rad_offset(z_face))

    # ── 1. Monolithic Outer Body (Nozzle Wall + Injector Head + LOX Dome + Skirt Torus + Mount Ring)
    function engine_outer_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        ri, ro, sc = lookup_wall(z)

        # (a) Hollow Rao bell & chamber wall (z ∈ [z_exit, z_face + 1.5])
        d_in   = (ri - r) / sc
        d_out  = (r - ro) / sc
        d_wall = max(max(d_in, d_out), max(z_exit_f - z, z - (z_face_f + 4.0f0)))

        if lpbf
            # (b)+(c) LPBF self-supporting injector head cylinder + 48° conical ogive LOX dome
            d_head_cyl = max(r - R_head_out, max(z_face_f - z, z - z_dome_base_f))
            z_dome_out_apex = z_dome_base_f + α_dome_f * (R_head_out - (r_ox_in + t_hsh))
            d_dome_cone = _sdf_capped_cone(pt,
                                           Vec3(0f0, 0f0, z_dome_base_f),
                                           Vec3(0f0, 0f0, z_dome_out_apex),
                                           R_head_out, r_ox_in + t_hsh)
            d_head = min(d_head_cyl, d_dome_cone)

            # (d) Axial LOX feed pipe + 48° self-supporting chamfered top flange
            d_ox_neck  = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_dome_out_apex - 4f0),
                                          Vec3(0f0, 0f0, z_ox_top_f), r_ox_in + t_hsh, r_ox_in + t_hsh)
            d_ox_flg   = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_ox_top_f - flange_port_t),
                                          Vec3(0f0, 0f0, z_ox_top_f), flange_ox_r, flange_ox_r)
            dh_ox_ch   = (flange_ox_r - (r_ox_in + t_hsh)) * α_dome_f
            d_ox_chamf = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_ox_top_f - flange_port_t - dh_ox_ch),
                                          Vec3(0f0, 0f0, z_ox_top_f - flange_port_t),
                                          r_ox_in + t_hsh, flange_ox_r)
            d_head = _smin(d_head, min(d_ox_neck, min(d_ox_flg, d_ox_chamf)), 1.5f0)

            # (e) External 12-bolt mounting ring with 48° self-supporting lower chamfer skirt
            z_mflg_lo  = z_face_f - 0.5f0 * t_mflg
            z_mflg_hi  = z_face_f + 0.5f0 * t_mflg
            dh_mflg    = max(R_mflg - R_ch_wall_out, 1f0) * α_dome_f
            d_mflg_rim = max(r - R_mflg, max(z_mflg_lo - z, z - z_mflg_hi))
            d_mflg_sk  = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_mflg_lo - dh_mflg),
                                          Vec3(0f0, 0f0, z_mflg_lo), R_ch_wall_out, R_mflg)
            d_mflg     = min(d_mflg_rim, d_mflg_sk)

            # (f) LPBF bottom skirt manifold: flat on build plate (z = z_exit) with 48° teardrop roof
            #     + teardrop radial Fuel port (+X) supported down to build plate!
            d_tor_td   = _sdf_teardrop_2d(r - R_tor_lo_f, z - z_mani_lo_f, r_mani_out)
            d_tor_base = max(r - (R_tor_lo_f + r_mani_out), max(z_exit_f - z, z - z_mani_lo_f))
            d_tor_lo   = min(d_tor_td, d_tor_base)

            # Radial +X port body & flange with 48° top teardrop roof + vertical pedestal to z_exit
            # Start outer port shell inward of torus center so it fully encloses the taller port bore!
            x_p_in     = R_tor_lo_f - 0.5f0 * r_mani_f - Float32(t_mani_sh)
            d_p_td     = max(_sdf_teardrop_2d(y, z - z_mani_lo_f, r_port_out),
                             max(x_p_in - x, x - x_port_lo_f))
            d_p_ped    = max(abs(y) - r_port_out,
                             max(max(x_p_in - x, x - x_port_lo_f), max(z_exit_f - z, z - z_mani_lo_f)))
            d_pf_td    = max(_sdf_teardrop_2d(y, z - z_mani_lo_f, flange_port_r),
                             max((x_port_lo_f - flange_port_t) - x, x - x_port_lo_f))
            d_pf_ped   = max(abs(y) - flange_port_r,
                             max(max((x_port_lo_f - flange_port_t) - x, x - x_port_lo_f),
                                 max(z_exit_f - z, z - z_mani_lo_f)))
            d_mani     = min(d_tor_lo, min(min(d_p_td, d_p_ped), min(d_pf_td, d_pf_ped)))

            d_body = min(d_wall, min(d_head, min(d_mflg, d_mani)))
            # Keep combustion chamber open up to the 47° self-supporting conical hot face!
            zv = _engine_vault_z(e, r)
            d_ch_void = min(d_in, (zv - z) / sec_vault_f)
            max(max(d_body, d_ch_void), z_exit_f - z)
        else
            # Classic flat-head / ellipsoidal-dome geometry
            d_head_cyl = max(r - R_head_out, max(z_face_f - z, z - z_bulk_hi_f))
            dz = z - z_bulk_hi_f
            k0 = sqrt((r / R_head_out)^2 + (max(dz, 0f0) / H_dome_out)^2)
            k1 = sqrt((r / R_head_out^2)^2 + (max(dz, 0f0) / H_dome_out^2)^2)
            d_ell  = k1 > 1f-8 ? k0 * (k0 - 1f0) / k1 : -min(R_head_out, H_dome_out)
            d_dome = max(d_ell, -dz)
            d_head = min(d_head_cyl, d_dome)

            d_ox_neck = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_dome_top_f - 3f0),
                                         Vec3(0f0, 0f0, z_ox_top_f), r_ox_in + t_hsh, r_ox_in + t_hsh)
            d_ox_flg  = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_ox_top_f - flange_port_t),
                                         Vec3(0f0, 0f0, z_ox_top_f), flange_ox_r, flange_ox_r)
            d_head = _smin(d_head, min(d_ox_neck, d_ox_flg), 2.5f0)

            d_mflg = max(r - R_mflg, max((z_face_f - 0.5f0 * t_mflg) - z, z - (z_face_f + 0.5f0 * t_mflg)))

            d_tor_lo = hypot(r - R_tor_lo_f, z - z_mani_lo_f) - r_mani_out
            d_p_lo   = _sdf_capped_cone(pt, Vec3(R_tor_lo_f, 0f0, z_mani_lo_f),
                                        Vec3(x_port_lo_f, 0f0, z_mani_lo_f), r_port_out, r_port_out)
            d_pf_lo  = _sdf_capped_cone(pt, Vec3(x_port_lo_f - flange_port_t, 0f0, z_mani_lo_f),
                                        Vec3(x_port_lo_f, 0f0, z_mani_lo_f), flange_port_r, flange_port_r)
            d_mani   = _smin(d_tor_lo, min(d_p_lo, d_pf_lo), 2.0f0)

            d_body = _smin(d_wall, d_head, 2.0f0)
            d_body = _smin(d_body, d_mflg, 2.0f0)
            d_body = _smin(d_body, d_mani, 2.0f0)

            z < z_face_f ? max(d_body, d_in) : d_body
        end
    end

    solid_grid = voxelize_on(engine_outer_sdf, dom; verbose=false)

    # ── 2. Carve Bottom Fuel Inlet Torus, Injector Fuel Plenum, and Upper LOX Dome Plenum
    overshoot = t_hsh + 5f0 * res
    t_hot_f   = Float32(t_hot)

    function cavities_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        ri, _, sc = lookup_wall(z)

        if lpbf
            # LPBF 48° teardrop skirt torus + teardrop radial +X bore (protected from inner hot liner)
            d_t_lo = _sdf_teardrop_2d(r - R_tor_lo_f, z - z_mani_lo_f, r_mani_f)
            d_b_lo = max(_sdf_teardrop_2d(y, z - z_mani_lo_f, r_port_f),
                         max((R_tor_lo_f - 0.5f0 * r_mani_f) - x, x - (x_port_lo_f + overshoot)))
            d_skirt_cav = max(min(d_t_lo, d_b_lo), (ri + t_hot_f * sc) - r)

            # Nested 47° self-supporting conical Lower Fuel Plenum (zero horizontal roof!)
            zv = _engine_vault_z(e, r)
            d_fpl_lo  = ((zv + t_face_f) - z) / sec_vault_f
            d_fpl_hi  = (z - (zv + t_face_f + h_fpl_f)) / sec_vault_f
            d_fuel_pl = max(r - R_fuel_pl, max(d_fpl_lo, d_fpl_hi))

            # 48° self-supporting conical ogive Upper LOX Dome Plenum + axial LOX inlet bore
            z_bhi_r  = zv + t_face_f + h_fpl_f + t_bulk_f
            d_ox_bot = (z_bhi_r - z) / sec_vault_f
            z_dome_r = z_dome_base_f + α_dome_f * max(R_c_f - r, 0f0)
            d_ox_top = (z - z_dome_r) / sec_dome_f
            d_ox_dome = max(r - R_c_f, max(d_ox_bot, d_ox_top))
            d_ox_in   = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_dome_top_f - 5f0),
                                         Vec3(0f0, 0f0, z_ox_top_f + overshoot), r_ox_in, r_ox_in)
            d_ox_cav  = min(d_ox_dome, d_ox_in)

            min(d_skirt_cav, min(d_fuel_pl, d_ox_cav))
        else
            d_t_lo = hypot(r - R_tor_lo_f, z - z_mani_lo_f) - r_mani_f
            d_b_lo = _sdf_capped_cone(pt, Vec3(R_tor_lo_f - 0.5f0 * r_mani_f, 0f0, z_mani_lo_f),
                                      Vec3(x_port_lo_f + overshoot, 0f0, z_mani_lo_f), r_port_f, r_port_f)
            d_skirt_cav = max(_smin(d_t_lo, d_b_lo, 1.5f0), (ri + t_hot_f * sc) - r)

            d_fuel_pl = max(r - R_fuel_pl, max(z_fuel_lo_f - z, z - z_fuel_hi_f))

            dz = z - z_bulk_hi_f
            k0 = sqrt((r / R_c_f)^2 + (max(dz, 0f0) / H_dome_f)^2)
            k1 = sqrt((r / R_c_f^2)^2 + (max(dz, 0f0) / H_dome_f^2)^2)
            d_ell = k1 > 1f-8 ? k0 * (k0 - 1f0) / k1 : -min(R_c_f, H_dome_f)
            d_ox_dome = max(d_ell, -dz)
            d_ox_in   = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_dome_top_f - 4f0),
                                         Vec3(0f0, 0f0, z_ox_top_f + overshoot), r_ox_in, r_ox_in)
            d_ox_cav  = _smin(d_ox_dome, d_ox_in, 2.0f0)

            min(d_skirt_cav, min(d_fuel_pl, d_ox_cav))
        end
    end
    cav_grid = voxelize_on(cavities_sdf, dom; verbose=false)
    sparse_subtract!(solid_grid, cav_grid)

    # ── 3. Add Solid Coaxial LOX Post Sleeves + Internal LOX Dome Lattice Truss
    post_lat = Lattice()
    h_cup_f  = Float32(e.h_swirl_cup_mm)
    for c in elem_centers
        rc = hypot(c[1], c[2])
        if lpbf
            # Sleeve follows local conical vault elevation and ends in a 48° conical cap (0% overhang!)
            z_bot_el  = _engine_vault_z(e, rc + r_post_out) + recess
            z_bhi_el  = _engine_vault_z(e, max(rc - r_post_out, 0f0)) + t_face_f + h_fpl_f + t_bulk_f
            z_ctop_el = z_bhi_el + h_cup_f
            add_beam!(post_lat,
                      Vec3(c[1], c[2], z_bot_el),
                      Vec3(c[1], c[2], z_ctop_el),
                      r_post_out, r_post_out; round_caps=false)
            add_beam!(post_lat,
                      Vec3(c[1], c[2], z_ctop_el),
                      Vec3(c[1], c[2], z_ctop_el + r_post_out * α_dome_f),
                      r_post_out, 0.25f0; round_caps=false)
        else
            z_cup_top = z_bulk_hi_f + h_cup_f
            add_beam!(post_lat,
                      Vec3(c[1], c[2], z_face_f + recess),
                      Vec3(c[1], c[2], z_cup_top),
                      r_post_out, r_post_out; round_caps=false)
        end
    end

    if add_dome_truss && length(e.element_rings) >= 2
        r_truss_base = Float32(e.element_rings[2][1])
        n_ribs = 6
        z_plane = Bivec3(1f0, 0f0, 0f0)
        r_rib = max(1.4f0, 0.45f0 * t_hsh)
        for k in 0:(n_ribs - 1)
            θ = Float32((k + 0.5) * 2π / n_ribs)
            R_rot = make_rotor(z_plane, θ)
            if lpbf
                # 6 steep (>50°) self-supporting arched dome ribs from bulkhead up to LOX inlet neck
                r_b = 0.84f0 * R_c_f
                z_b = _engine_vault_z(e, r_b) + t_face_f + h_fpl_f + t_bulk_f - 0.5f0
                p_base = apply_rotor(R_rot, Vec3(r_b, 0f0, z_b))
                p_apex = apply_rotor(R_rot, Vec3(r_ox_in + 2.2f0, 0f0, z_dome_top_f - 1.5f0))
                add_beam!(post_lat, p_base, p_apex, r_rib, r_rib * 0.85f0)
            else
                p_base = apply_rotor(R_rot, Vec3(0.84f0 * R_c_f, 0f0, z_bulk_hi_f - 0.5f0))
                p_mid  = apply_rotor(R_rot, Vec3(0.54f0 * R_c_f, 0f0, z_bulk_hi_f + 0.72f0 * H_dome_f))
                p_apex = apply_rotor(R_rot, Vec3(r_ox_in + 2.2f0, 0f0, z_dome_top_f - 1.5f0))
                p_hub  = apply_rotor(R_rot, Vec3(0.42f0 * r_truss_base, 0f0, z_bulk_hi_f + 0.35f0 * H_dome_f))
                add_beam!(post_lat, p_base, p_mid,  r_rib, r_rib * 0.9f0)
                add_beam!(post_lat, p_mid,  p_apex, r_rib * 0.9f0, r_rib * 0.8f0)
                add_beam!(post_lat, p_mid,  p_hub,  r_rib * 0.75f0, r_rib * 0.75f0)
            end
        end
    end

    posts_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(posts_grid, post_lat)
    outer_clip = voxelize_on(engine_outer_sdf, dom; verbose=false)
    sparse_intersect!(posts_grid, outer_clip)
    sparse_union!(solid_grid, posts_grid)

    # ── 4. Carve PGA Helical Regen Channels (Bottom Torus → Exit Trim Orifices → Fuel Plenum!)
    n_pts = 104
    r_ch_top      = R_c + t_hot + r_ch_w
    r_ch_top_f    = Float32(r_ch_top)
    r_trim_f      = Float32(e.r_fuel_trim_mm)
    z_pl_lo       = Float64(_engine_vault_z(e, r_ch_top_f)) + e.t_face_mm
    # Anchor the trim throat below the sloped plenum floor at the outer bore edge (r_ch_top + r_trim)
    # so the full throat circumference is enclosed in solid CuCrZr before opening into the plenum.
    z_pl_lo_out   = Float64(_engine_vault_z(e, r_ch_top_f + r_trim_f)) + e.t_face_mm
    z_ch_end      = z_pl_lo + 0.5 * e.h_fuel_plenum_mm
    z_trim_start  = z_pl_lo_out - 2.6
    z_taper_start = max(z_face, z_trim_start - 1.8)
    z_trim_probe  = 0.5 * (z_trim_start + z_pl_lo_out)

    z_samples = range(z_mani_lo, z_taper_start; length=n_pts)
    ref_pts  = Vector{Vec3}(undef, n_pts + 3)
    ref_rads = Vector{Float32}(undef, n_pts + 3)

    # Radial feeder stub from inside bottom skirt torus into channel start
    ref_pts[1]  = Vec3(Float32(R_torus_lo), 0f0, Float32(z_mani_lo))
    ref_rads[1] = Float32(r_ch_at(z_mani_lo))

    for (idx, z) in enumerate(z_samples)
        zc = clamp(z, z_exit, z_face)
        u  = clamp((z - z_mani_lo) / (z_face - z_mani_lo), 0.0, 1.0)
        θ  = 2π * n.spiral_turns * u
        # Above z_face, channel rises vertically straight toward the outer rim of Fuel Plenum
        rc = z <= z_face ? ch_center_r(zc) : r_ch_top
        ref_pts[idx + 1]  = Vec3(Float32(rc * cos(θ)), Float32(rc * sin(θ)), Float32(z))
        ref_rads[idx + 1] = Float32(r_ch_at(zc))
    end

    # Vertical conical taper (≤ 12° from vertical → 0% LPBF overhang) into the exit trim throat
    θ_top = 2π * n.spiral_turns
    c_top = Float32(cos(θ_top)); s_top = Float32(sin(θ_top))
    ref_pts[n_pts + 2]  = Vec3(r_ch_top_f * c_top, r_ch_top_f * s_top, Float32(z_trim_start))
    ref_rads[n_pts + 2] = r_trim_f
    ref_pts[n_pts + 3]  = Vec3(r_ch_top_f * c_top, r_ch_top_f * s_top, Float32(z_ch_end))
    ref_rads[n_pts + 3] = r_trim_f

    n_ch = n.n_channels
    all_ch_pts = [Vector{Vec3}(undef, length(ref_pts)) for _ in 1:n_ch]
    for (vi, pt) in enumerate(ref_pts)
        copies = radial_copies(pt, n_ch - 1, z_axis...)
        for c in 1:n_ch
            all_ch_pts[c][vi] = copies[c]
        end
    end

    u_throat = (0.0 - z_mani_lo) / (z_face - z_mani_lo)
    θ_throat = 2π * n.spiral_turns * u_throat
    rc_throat = ch_center_r(0.0)
    throat_ch_centers = radial_copies(
        Vec3(Float32(rc_throat * cos(θ_throat)), Float32(rc_throat * sin(θ_throat)), 0f0),
        n_ch - 1, z_axis...)
    trim_ch_centers = radial_copies(
        Vec3(r_ch_top_f * c_top, r_ch_top_f * s_top, Float32(z_trim_probe)),
        n_ch - 1, z_axis...)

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

    # ── 5. Carve Coaxial Fuel Annuli (Injector Fuel Plenum → Combustion Chamber around each sleeve)
    fuel_bore_lat      = Lattice()
    sleeve_protect_lat = Lattice()
    for c in elem_centers
        rc = hypot(c[1], c[2])
        if lpbf
            z_b_lo  = _engine_vault_z(e, rc + r_fuel_out) - 4f0
            z_b_hi  = _engine_vault_z(e, max(rc - r_fuel_out, 0f0)) + t_face_f + 0.5f0 * h_fpl_f
            z_s_lo  = _engine_vault_z(e, rc + r_post_out) + recess
            z_bhi_e = _engine_vault_z(e, max(rc - r_post_out, 0f0)) + t_face_f + h_fpl_f + t_bulk_f
            z_s_hi  = z_bhi_e + h_cup_f + r_post_out * α_dome_f
            add_beam!(fuel_bore_lat, Vec3(c[1], c[2], z_b_lo), Vec3(c[1], c[2], z_b_hi),
                      r_fuel_out, r_fuel_out; round_caps=false)
            add_beam!(sleeve_protect_lat, Vec3(c[1], c[2], z_s_lo), Vec3(c[1], c[2], z_s_hi),
                      r_post_out, r_post_out; round_caps=false)
        else
            z_cup_top = z_bulk_hi_f + h_cup_f
            add_beam!(fuel_bore_lat,
                      Vec3(c[1], c[2], z_face_f - 3f0),
                      Vec3(c[1], c[2], z_fuel_lo_f + 1.5f0),
                      r_fuel_out, r_fuel_out; round_caps=false)
            add_beam!(sleeve_protect_lat,
                      Vec3(c[1], c[2], z_face_f + recess),
                      Vec3(c[1], c[2], z_cup_top),
                      r_post_out, r_post_out; round_caps=false)
        end
    end
    fuel_bores_grid  = empty_like(dom; bg_value = 10f0 * res)
    sleeve_prot_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(fuel_bores_grid,  fuel_bore_lat)
    rasterize_lattice!(sleeve_prot_grid, sleeve_protect_lat)
    if lpbf
        # Clip Fuel annulus bores strictly below the conical Fuel Plenum midline so
        # off-center elements never encroach into the sloped bulkhead!
        fpl_mid_clip = voxelize_on(pt -> (pt[3] - (_engine_vault_z(e, hypot(pt[1], pt[2])) +
                                          t_face_f + 0.5f0 * h_fpl_f)) / sec_vault_f,
                                   dom; verbose=false)
        sparse_intersect!(fuel_bores_grid, fpl_mid_clip)
    end
    sparse_subtract!(fuel_bores_grid, sleeve_prot_grid)
    sparse_subtract!(solid_grid, fuel_bores_grid)

    # ── 6. Carve Inner LOX Swirl Chambers + 21 GA-Rotated Tangential Swirl Slots
    lox_lat = Lattice()
    z_plane = Bivec3(1f0, 0f0, 0f0)
    t_cup_cap = max(1.5f0, 0.85f0 * Float32(p.sleeve_t_mm))
    r_tang_off = max(r_ox - r_slot, 0.35f0)

    for c in elem_centers
        rc = hypot(c[1], c[2])
        if lpbf
            z_l_lo  = _engine_vault_z(e, rc + r_ox) - 4f0
            z_bhi_e = _engine_vault_z(e, max(rc - r_post_out, 0f0)) + t_face_f + h_fpl_f + t_bulk_f
            z_ct_e  = z_bhi_e + h_cup_f
            z_bt_e  = z_ct_e - t_cup_cap
            z_sl_e  = z_bhi_e + 0.5f0 * (z_bt_e - z_bhi_e)
            add_beam!(lox_lat, Vec3(c[1], c[2], z_l_lo), Vec3(c[1], c[2], z_bt_e),
                      r_ox, r_ox; round_caps=false)
            # 48° conical ceiling inside each swirl cup (eliminates internal flat roofs!)
            add_beam!(lox_lat, Vec3(c[1], c[2], z_bt_e), Vec3(c[1], c[2], z_bt_e + r_ox * α_dome_f),
                      r_ox, 0.25f0; round_caps=false)
            for k in 0:(p.n_swirl_slots - 1)
                θ = Float32(k * 2π / p.n_swirl_slots)
                R_rot = make_rotor(z_plane, θ)
                p_in  = Vec3(c[1], c[2], z_sl_e) + apply_rotor(R_rot, Vec3(r_tang_off, -0.35f0 * r_ox, 0f0))
                p_out = Vec3(c[1], c[2], z_sl_e) + apply_rotor(R_rot, Vec3(r_tang_off,  r_post_out + 2.5f0, 0f0))
                add_beam!(lox_lat, p_in, p_out, r_slot, r_slot; round_caps=true)
            end
        else
            z_cup_top  = z_bulk_hi_f + h_cup_f
            z_bore_top = z_cup_top - t_cup_cap
            z_slot     = z_bulk_hi_f + 0.5f0 * (z_bore_top - z_bulk_hi_f)
            add_beam!(lox_lat,
                      Vec3(c[1], c[2], z_face_f - 3f0),
                      Vec3(c[1], c[2], z_bore_top),
                      r_ox, r_ox; round_caps=false)
            for k in 0:(p.n_swirl_slots - 1)
                θ = Float32(k * 2π / p.n_swirl_slots)
                R_rot = make_rotor(z_plane, θ)
                p_in  = Vec3(c[1], c[2], z_slot) + apply_rotor(R_rot, Vec3(r_tang_off, -0.35f0 * r_ox, 0f0))
                p_out = Vec3(c[1], c[2], z_slot) + apply_rotor(R_rot, Vec3(r_tang_off,  r_post_out + 2.5f0, 0f0))
                add_beam!(lox_lat, p_in, p_out, r_slot, r_slot; round_caps=true)
            end
        end
    end
    lox_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(lox_grid, lox_lat)
    sparse_subtract!(solid_grid, lox_grid)

    # ── 7. Carve Test-Stand Mounting Flange Bolt Holes (PGA radial_copies)
    bolt_lat = Lattice()
    dh_bolt_ext = lpbf ? max(R_mflg - R_ch_wall_out, 1f0) * α_dome_f : 0f0
    for b in bolt_centers
        add_beam!(bolt_lat,
                  Vec3(b[1], b[2], z_face_f - 0.5f0 * t_mflg - dh_bolt_ext - 3f0 * res),
                  Vec3(b[1], b[2], z_face_f + 0.5f0 * t_mflg + 3f0 * res),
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

    RocketEngineModel(
        e, res, solid_grid, throat_ch_centers, trim_ch_centers, elem_centers, bolt_centers,
        fuel_inlet_pt, ox_inlet_pt, fuel_plenum_pt, chamber_probe_pt, throat_probe_pt)
end

# ─────────────────────────────────────────────────────────────
# 4. END-TO-END ROCKET ENGINE TOPOLOGICAL VERIFICATION
# ─────────────────────────────────────────────────────────────

"""
    verify_rocket_engine(model::RocketEngineModel; verbose=true) → NamedTuple

End-to-end 3D voxel flood-fill verification on the monolithic engine:
1. `fuel_regen_to_plenum`     : Fuel skirt inlet → every throat channel → Injector Fuel Plenum.
2. `fuel_reaches_chamber`     : Fuel skirt inlet → combustion chamber & throat (full path).
3. `ox_reaches_chamber`       : LOX dome inlet → 21 swirl slots → 7 coaxial posts → chamber.
4. `zero_internal_cross_leak` : With chamber plugged below injector face, LOX and Fuel
   circuits are 100% topologically disjoint — zero internal cross-leak, zero wall burn-through,
   zero exterior leak!
"""
function verify_rocket_engine(model::RocketEngineModel; verbose::Bool = true)
    g   = model.solid
    e   = model.sizing
    n   = e.nozzle
    res = model.resolution_mm
    nx, ny, nz = g.dims

    fuel_idx = _world_to_idx(g, model.fuel_inlet_pt)
    ox_idx   = _world_to_idx(g, model.ox_inlet_pt)
    fpl_idx  = _world_to_idx(g, model.fuel_plenum_pt)
    ch_idx   = _world_to_idx(g, model.chamber_probe_pt)
    th_idx   = _world_to_idx(g, model.throat_probe_pt)

    # Grid-aligned caps at both external inlet mouths (blocks wrapping through exterior air)
    x_fuel_cap = g.xs[fuel_idx[1]]
    z_ox_cap   = g.zs[ox_idx[3]]
    z_plug     = Float32(e.z_face_mm + e.spec.recess_mm) + 0.5f0 * res
    R_plug_lim = Float32(n.R_chamber_mm) - 0.5f0 * res

    function bfs_engine(start_idx::NTuple{3,Int}; plug_chamber::Bool)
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
                (xg <= x_fuel_cap && zg <= z_ox_cap) || continue
                if plug_chamber
                    # Block ONLY the injector exit interface surface (follows conical vault in LPBF mode!)
                    # so Fuel & LOX cannot meet via the chamber; nozzle wall channels at r > R_c stay free!
                    r2 = xg * xg + yg * yg
                    if r2 < R_plug_lim * R_plug_lim
                        zv = _engine_vault_z(e, sqrt(r2))
                        if zg <= zv + Float32(e.spec.recess_mm) + 0.5f0 * res && zg >= zv - 2.5f0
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

    # Pass A: plug hot face (z ∈ [z_face-2, z_plug] inside chamber)
    vis_fuel_int, n_fuel_int = bfs_engine(fuel_idx; plug_chamber=true)
    vis_ox_int,   n_ox_int   = bfs_engine(ox_idx;   plug_chamber=true)

    fuel_to_plenum  = vis_fuel_int[fpl_idx...]
    zero_cross_leak = !vis_fuel_int[ox_idx...] && !vis_ox_int[fuel_idx...] && !vis_ox_int[fpl_idx...]
    zero_hot_burn   = !vis_fuel_int[th_idx...] && !vis_fuel_int[ch_idx...]
    zero_ext_leak   = !vis_fuel_int[1, 1, 1] && !vis_fuel_int[nx, ny, nz] &&
                      !vis_ox_int[1, 1, 1]   && !vis_ox_int[nx, ny, nz]

    n_open_throat = 0
    for pt in model.throat_ch_centers
        vis_fuel_int[_world_to_idx(g, pt)...] && (n_open_throat += 1)
    end
    n_open_trim = 0
    for pt in model.trim_ch_centers
        vis_fuel_int[_world_to_idx(g, pt)...] && (n_open_trim += 1)
    end

    # Pass B: open hot face — BOTH Fuel (via regen jacket!) and LOX must reach chamber & throat
    vis_fuel_open, _ = bfs_engine(fuel_idx; plug_chamber=false)
    vis_ox_open,   _ = bfs_engine(ox_idx;   plug_chamber=false)
    fuel_to_chamber  = vis_fuel_open[ch_idx...] && vis_fuel_open[th_idx...]
    ox_to_chamber    = vis_ox_open[ch_idx...]   && vis_ox_open[th_idx...]

    if verbose
        println("\n=== Monolithic Rocket Engine End-to-End Verification (3D flood-fill) ===")
        println("  Fuel skirt → regen ch → Injector plenum : $(fuel_to_plenum  ? "PASS" : "FAIL")  ($(n_fuel_int) vox)")
        println("  Channels open at throat              : $(n_open_throat) / $(n.n_channels)  $(n_open_throat == n.n_channels ? "PASS" : "FAIL")")
        println("  CH4 exit trim orifices open          : $(n_open_trim) / $(n.n_channels)  $(n_open_trim == n.n_channels ? "PASS" : "FAIL")")
        println("  Fuel (regen) → chamber & throat      : $(fuel_to_chamber ? "PASS" : "FAIL")")
        println("  LOX  (swirl) → chamber & throat      : $(ox_to_chamber   ? "PASS" : "FAIL")  (internal=$(n_ox_int) vox)")
        println("  Internal LOX ↔ Fuel isolation        : $(zero_cross_leak ? "PASS (ZERO CROSS-LEAK)" : "FAIL (CROSS-LEAK!)")")
        println("  Hot liner & outer jacket sealed      : $((zero_hot_burn && zero_ext_leak) ? "PASS (ZERO LEAK)" : "FAIL (WALL BREACH!)")")
    end

    (fuel_regen_to_plenum     = fuel_to_plenum,
     channels_open_throat     = n_open_throat,
     trim_orifices_open       = n_open_trim,
     n_channels               = n.n_channels,
     fuel_reaches_chamber     = fuel_to_chamber,
     ox_reaches_chamber       = ox_to_chamber,
     zero_internal_cross_leak = zero_cross_leak,
     zero_wall_burn_through   = zero_hot_burn,
     zero_exterior_leak       = zero_ext_leak,
     fuel_internal_voxels     = n_fuel_int,
     ox_internal_voxels       = n_ox_int)
end

# ─────────────────────────────────────────────────────────────
# 5. EXPORT HELPER (FULL ENGINE + LONGITUDINAL CUTAWAY)
# ─────────────────────────────────────────────────────────────

"""
    export_rocket_engine(model::RocketEngineModel; prefix="rocket_engine",
                         output_dir="output", formats=(:stl,), cutaway=true)
"""
function export_rocket_engine(model::RocketEngineModel;
                              prefix::String = "rocket_engine",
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
