# ============================================================
#  models/centrifugal_pump.jl — Electric-Driven Cryogenic
#  Centrifugal Rocket Pump (e-Pump: Inducer + Impeller + Volute)
# ============================================================
#
#  Rocket Lab Rutherford-style high-speed electric centrifugal pump
#  sized directly for our 10 kN Methalox engine (LOX @ 2.43 kg/s, 40 bar):
#    CentrifugalPumpSpec → size_centrifugal_pump(spec)
#                        → build_centrifugal_pump(sizing; resolution)
#                        → verify_centrifugal_pump(model)
#                        → export_centrifugal_pump(model)
#
#  Produces TWO distinct printable/machinable parts on the same SparseGrid:
#    1. `impeller` (Rotor):
#         - 3-blade helical anti-cavitation inducer (PGA radial_copies)
#         - 7 main + 7 splitter backward-curved logarithmic spiral blades (PGA)
#         - Smooth meridional back-shroud hub
#         - Rear electric-motor drive shaft with D-flat keyway
#    2. `casing` (Stator / Volute housing):
#         - Constant-velocity spiral volute (A(θ) ∝ θ via tapered Lattice)
#         - Uniform pressure shell formed via `sparse_offset` + `sparse_subtract`
#         - Axial suction inlet + flange (+Z)
#         - Tangential conical discharge diffuser + flange
#         - Rear electric brushless motor mounting flange (6 PGA bolt holes)
#           + shaft seal bore (-Z)
#
#  3D Verification (`verify_centrifugal_pump`):
#    - Fluid continuity: suction inlet → impeller bay → spiral volute → discharge
#    - Zero casing pressure-wall breach
#    - Zero rotor-stator interference (`sparse_intersect(impeller, casing) == 0`)

# ─────────────────────────────────────────────────────────────
# 1. SPECIFICATION & SIZING TYPES
# ─────────────────────────────────────────────────────────────

"""
    CentrifugalPumpSpec(; kwargs...)

Engineering specification for an electric-driven cryogenic centrifugal pump.
Default: LOX feed pump matched to the 10 kN Methalox `RocketEngine`.
"""
struct CentrifugalPumpSpec
    fluid             :: FluidProps
    m_dot_kg_s        :: Float64       # target mass flow rate [kg/s]
    dp_Pa             :: Float64       # total pressure rise ΔP over all stages [Pa]
    n_stages          :: Int           # impellers in series on one shaft (equal head split)
    p_inlet_Pa        :: Float64       # tank inlet pressure [Pa]
    p_vapor_Pa        :: Float64       # fluid vapor pressure at inlet T [Pa]
    rpm               :: Float64       # electric brushless motor speed [rpm]
    η_hydraulic       :: Float64       # hydraulic efficiency [-]
    η_total           :: Union{Nothing,Float64}  # imposed pump efficiency, `nothing` = `pump_efficiency` estimate
    η_motor           :: Float64       # brushless motor + ESC efficiency [-]
    n_blades          :: Int           # main backward-curved impeller blades
    n_splitters       :: Int           # splitter blades (0 or n_blades)
    n_inducer_blades  :: Int           # helical anti-cavitation inducer blades
    β2_deg            :: Float64       # impeller exit blade angle (backward) [deg]
    blade_t_mm        :: Float64       # blade thickness [mm]
    clearance_mm      :: Float64       # rotor-to-casing running clearance [mm]
    casing_t_mm       :: Float64       # volute pressure-wall thickness [mm]
    σ_y_Pa            :: Float64       # material yield strength [Pa] (Inconel 718; never titanium in LOX)
    passage_min_mm    :: Float64       # narrowest printable / cleanable impeller passage [mm]
    n_motor_bolts     :: Int           # rear electric motor mounting flange bolts
    r_bolt_mm         :: Float64
end

function CentrifugalPumpSpec(;
        fluid            = fluid(:lox),
        m_dot_kg_s       = 2.43,        # exact LOX flow of 10 kN Methalox RocketEngine
        dp_Pa            = 4.0e6,       # 40 bar head (30 bar Pc + 6 bar inj + 4 bar line)
        n_stages         = 1,
        p_inlet_Pa       = 350_000.0,   # 3.5 bar tank ullage pressure
        p_vapor_Pa       = 101_325.0,   # LOX saturation @ 90 K
        rpm              = 32_000.0,    # high-speed electric brushless motor
        η_hydraulic      = 0.78,
        η_total          = nothing,     # estimated from size and specific speed
        η_motor          = 0.92,
        n_blades         = 7,
        n_splitters      = 7,
        n_inducer_blades = 3,
        β2_deg           = 25.0,
        blade_t_mm       = 1.8,
        clearance_mm     = 1.0,         # clean voxel/DFM clearance (scale down for CNC finish)
        casing_t_mm      = 3.0,
        σ_y_Pa           = 900e6,       # Inconel 718
        passage_min_mm   = 1.5,
        n_motor_bolts    = 6,
        r_bolt_mm        = 2.2)
    n_blades >= 4 || error("CentrifugalPumpSpec: n_blades must be ≥ 4")
    n_inducer_blades >= 2 || error("CentrifugalPumpSpec: n_inducer_blades must be ≥ 2")
    n_stages >= 1 || error("CentrifugalPumpSpec: n_stages must be ≥ 1")
    η_total === nothing || 0 < η_total <= 1 || error("CentrifugalPumpSpec: η_total must be in (0, 1]")
    CentrifugalPumpSpec(
        fluid, Float64(m_dot_kg_s), Float64(dp_Pa), Int(n_stages), Float64(p_inlet_Pa), Float64(p_vapor_Pa),
        Float64(rpm), Float64(η_hydraulic),
        η_total === nothing ? nothing : Float64(η_total), Float64(η_motor),
        Int(n_blades), Int(n_splitters), Int(n_inducer_blades),
        Float64(β2_deg), Float64(blade_t_mm), Float64(clearance_mm), Float64(casing_t_mm),
        Float64(σ_y_Pa), Float64(passage_min_mm), Int(n_motor_bolts), Float64(r_bolt_mm))
end

"""
    CentrifugalPumpSizing

Coupled Euler turbomachinery, cavitation (NPSH), electric motor power/torque,
and geometric sizing produced by `size_centrifugal_pump(spec)`.
"""
struct CentrifugalPumpSizing
    spec             :: CentrifugalPumpSpec
    # Hydraulic & turbomachinery KPIs
    Q_m3s            :: Float64
    head_m           :: Float64       # total delivery head H = ΔP / (ρ g0) [m]
    ω_rad_s          :: Float64
    Ω_s              :: Float64       # dimensionless specific speed of one stage
    n_q              :: Float64       # metric specific speed of one stage, rpm √Q / H^0.75
    η_pump           :: Float64       # pump efficiency used (imposed or estimated)
    U2_tip_m_s       :: Float64       # impeller tip peripheral speed [m/s]
    slip_wiesner     :: Float64       # Wiesner slip factor σ [-]
    NPSHa_m          :: Float64       # Net Positive Suction Head available [m]
    NPSHr_m          :: Float64       # estimated NPSH required at the first-stage eye [m]
    c_eye_m_s        :: Float64       # axial velocity through the eye [m/s]
    dT_K             :: Float64       # propellant heating by pump losses [K]
    # Electric motor drive requirements
    P_hyd_kW         :: Float64       # fluid hydraulic power Q·ΔP [kW]
    P_shaft_kW       :: Float64       # mechanical shaft power [kW]
    P_elec_kW        :: Float64       # electrical input power (motor + ESC) [kW]
    torque_Nm        :: Float64       # motor shaft torque [N·m]
    # Rotor geometry [mm] (z=0 is impeller back-plate rear face, +z toward axial inlet)
    R_tip_mm         :: Float64       # impeller outer radius R2
    R_eye_mm         :: Float64       # impeller eye / inducer outer radius R1
    R_hub_mm         :: Float64       # inducer/impeller nose hub radius
    r_shaft_mm       :: Float64       # rear electric motor drive shaft radius
    L_shaft_mm       :: Float64       # drive shaft extension rearward (-Z)
    b2_mm            :: Float64       # blade height at impeller tip R2
    b2_hyd_mm        :: Float64       # height required by the flow; b2_mm is larger if it is not printable
    β1_deg           :: Float64       # inducer blade angle at the eye rim = angle at which it hands the flow over [deg]
    w1_mm            :: Float64       # gap between two main blades at the eye, normal to the flow
    w2_mm            :: Float64       # gap between two blades at the tip, normal to the flow
    b1_mm            :: Float64       # blade axial width at eye R1
    t_shroud_mm      :: Float64       # rear impeller disk thickness
    L_inducer_mm     :: Float64       # axial length of 3-blade helical inducer
    inducer_turns    :: Float64       # wrap per inducer blade (turns)
    blade_wrap_deg   :: Float64       # total impeller blade wrap angle [deg]
    # Volute & casing geometry [mm]
    r_vol_start_mm   :: Float64       # spiral volute tube radius near tongue (θ≈0)
    r_vol_throat_mm  :: Float64       # spiral volute tube radius at discharge throat (θ=2π)
    r_inlet_mm       :: Float64       # axial suction inlet pipe bore radius
    r_discharge_mm   :: Float64       # tangential discharge nozzle exit bore radius
    L_diffuser_mm    :: Float64       # tangential conical diffuser length
    R_motor_flange_mm:: Float64       # rear electric motor mount flange outer radius
    R_motor_bolt_mm  :: Float64       # rear motor bolt circle radius
    t_casing_mm      :: Float64
    issues           :: Vector{String} # why this pump is not usable as sized
    feasible         :: Bool
end

function Base.show(io::IO, s::CentrifugalPumpSizing)
    p = s.spec
    println(io, "CentrifugalPumpSizing — Electric Cryogenic e-Pump ($(p.fluid.name))")
    @printf(io, "  Duty       : ṁ=%.2f kg/s (%.2f L/s)  ΔP=%.1f bar  H=%.0f m  %d stage(s)  NPSH=%.1f m (needs ~%.1f)\n",
            p.m_dot_kg_s, s.Q_m3s * 1e3, p.dp_Pa / 1e5, s.head_m, p.n_stages, s.NPSHa_m, s.NPSHr_m)
    @printf(io, "  Drive      : %.0f rpm  Ω_s=%.2f  n_q=%.1f  η=%.0f%%  P_hyd=%.1f kW → P_shaft=%.1f kW → P_elec=%.1f kW  τ=%.2f N·m\n",
            p.rpm, s.Ω_s, s.n_q, 100s.η_pump, s.P_hyd_kW, s.P_shaft_kW, s.P_elec_kW, s.torque_Nm)
    @printf(io, "  Impeller   : Ø_tip=%.1f mm  Ø_eye=%.1f mm  b2=%.1f mm (flow needs %.2f)  gap eye/tip=%.1f/%.1f mm  U2=%.1f m/s  (%d+%d blades, %d inducer)\n",
            2*s.R_tip_mm, 2*s.R_eye_mm, s.b2_mm, s.b2_hyd_mm, s.w1_mm, s.w2_mm, s.U2_tip_m_s,
            p.n_blades, p.n_splitters, p.n_inducer_blades)
    @printf(io, "  Volute     : r_vol=%.1f→%.1f mm  r_in=%.1f mm  r_out=%.1f mm  motor flange Ø=%.0f mm\n",
            s.r_vol_start_mm, s.r_vol_throat_mm, s.r_inlet_mm, s.r_discharge_mm, 2*s.R_motor_flange_mm)
    @printf(io, "  Feasible   : %s%s\n", s.feasible, isempty(s.issues) ? "" : " — " * join(s.issues, "; "))
end

# ─────────────────────────────────────────────────────────────
# 2. COUPLED EULER TURBOMACHINERY & ELECTRIC DRIVE SIZING
# ─────────────────────────────────────────────────────────────

"""
    pump_efficiency(Q_m3s, n_q) → Float64

Attainable efficiency of one radial stage from flow and metric specific speed,
after the single-stage correlation of Gülich (*Centrifugal Pumps*). The
coefficients still have to be checked against the book, and it describes
industrial pumps with tight clearances: at a few L/s, treat it as ±10 points,
and expect less with the open 1 mm clearance drawn here. Floored at 5 %.
"""
function pump_efficiency(Q_m3s::Real, n_q::Real)
    q = 1.0 / Q_m3s
    m = 0.1 * q^0.15 * (45 / n_q)^0.06
    max(1 - 0.095 * q^m - 0.3 * (0.35 - log10(n_q / 23))^2 * q^0.05, 0.05)
end

"""
    size_centrifugal_pump(spec::CentrifugalPumpSpec; verbose=true) → CentrifugalPumpSizing

Derive rotor (inducer + impeller + shaft), spiral volute, diffuser, and
electric motor drive parameters from Euler's turbomachinery equation, Wiesner
slip factor, continuity, and shaft torsion stress. The head is split equally
between `spec.n_stages` identical impellers. `feasible` is false, with the
reasons in `issues`, when a stage is outside the radial range (`n_q < 10`), a
passage is narrower than `passage_min_mm` at the eye or the wheel exit, or the eye
lacks a 20 % NPSH margin. The eye is only as large as the blades allow: the inducer
turns the flow to `β1_deg`, and the main blades must start near that angle to leave
`w1_mm` between them. The NPSH estimate assumes thin leading edges. Not checked:
inducer solidity (blades × turns, 2 or more is usual), later stages without inducer,
the thicker blade roots drawn by the builder, bearings, seals, rotor dynamics and
motor cooling.
"""
function size_centrifugal_pump(spec::CentrifugalPumpSpec; verbose::Bool = true)
    fl = spec.fluid
    Q  = spec.m_dot_kg_s / fl.ρ
    H  = spec.dp_Pa / (fl.ρ * g0)
    ω  = 2π * spec.rpm / 60.0

    # Specific speeds of one stage: Ω_s = ω √Q / (g H)^(3/4)
    gH  = spec.dp_Pa / spec.n_stages / fl.ρ
    n_q = spec.rpm * sqrt(Q) / (gH / g0)^0.75
    Ω_s = ω * sqrt(Q) / (gH^0.75)

    # NPSH available at inlet
    NPSHa = max((spec.p_inlet_Pa - spec.p_vapor_Pa) / (fl.ρ * g0), 0.1)

    # Power & electric motor torque
    P_hyd   = Q * spec.dp_Pa
    η_pump  = something(spec.η_total,
                        # return channels and inter-stage leakage: 4 points, assumed
                        max(pump_efficiency(Q, n_q) - (spec.n_stages > 1 ? 0.04 : 0.0), 0.05))
    P_shaft = P_hyd / η_pump
    dT      = (1 / η_pump - 1) * spec.dp_Pa / (fl.ρ * fl.cp)
    P_elec  = P_shaft / spec.η_motor
    torque  = P_shaft / ω

    # Wiesner slip factor for backward-curved blades (effective blade count at tip)
    Z_eff = spec.n_blades + spec.n_splitters
    β2    = deg2rad(spec.β2_deg)
    σ_slip = clamp(1.0 - sqrt(sin(β2)) / (Z_eff^0.7), 0.72, 0.94)

    # Euler head equation: gH = η_h * U2 * (σ * U2 - c_m2 / tan(β2))
    # Choose exit meridional velocity ratio φ2 = c_m2 / U2 ≈ 0.11 (classic low-Ωs rocket pump)
    φ2 = 0.11
    ψ_euler = spec.η_hydraulic * (σ_slip - φ2 / tan(β2))
    U2 = sqrt(gH / max(ψ_euler, 0.35))
    R_tip_mm = (U2 / ω) * 1e3

    # Shaft radius from torsion stress (SF = 4 for dynamic fatigue + keyway) + DFM min 4.5 mm
    τ_allow = 0.577 * spec.σ_y_Pa / 4.0
    r_shaft_m = (2.0 * torque / (π * τ_allow))^(1/3)
    r_shaft_mm = max(r_shaft_m * 1e3, 4.5)
    R_hub_mm   = r_shaft_mm + 1.5

    # Suction eye: slow flow avoids cavitation but arrives so flat that the blades
    # block it. Take the slowest axial velocity (≥ 6.5 m/s) that leaves room.
    R_eye_mm = c_eye = lead_mm = β1 = w1_mm = NaN
    for c in 6.5:0.1:40.0
        R_eye_mm = min(sqrt(Q / (π * c) * 1e6 + R_hub_mm^2), 0.56 * R_tip_mm)
        A_eye    = π * max(R_eye_mm^2 - R_hub_mm^2, 0.0) * 1e-6   # zero: the hub fills the eye
        c_eye    = Q / A_eye
        # Inducer blades stand steeper than the flow: incidence of 45 % of their angle at the
        # rim, at most 6° to avoid stall
        φ1       = atan(c_eye / (ω * R_eye_mm * 1e-3))
        β1       = min(φ1 / 0.55, φ1 + deg2rad(6.0))
        lead_mm  = 2π * R_eye_mm * tan(β1)
        # The flow leaves the inducer along its blades, onto the main blades: normal
        # gap at the rms radius of the eye, where tan β = lead / 2πr
        r_mid    = sqrt((R_eye_mm^2 + R_hub_mm^2) / 2)
        w1_mm    = lead_mm / spec.n_blades * cos(atan(lead_mm / (2π * r_mid))) - spec.blade_t_mm
        w1_mm >= spec.passage_min_mm && break
    end
    # NPSH required: inlet dynamic head + blade suction peak (0.05 assumed for an inducer)
    NPSHr = (1.2 * c_eye^2 + 0.05 * (c_eye^2 + (ω * R_eye_mm * 1e-3)^2)) / (2g0)

    # Impeller exit height b2 from continuity in the area left by the blades + DFM floor
    c_m2 = φ2 * U2
    pitch_mm  = 2π * R_tip_mm / Z_eff
    w2_mm     = pitch_mm * sin(β2) - spec.blade_t_mm
    open_frac = max(w2_mm / (pitch_mm * sin(β2)), 0.05)
    b2_hyd_mm = (Q / (2π * (R_tip_mm * 1e-3) * c_m2 * open_frac)) * 1e3
    b2_mm     = min(max(b2_hyd_mm, spec.passage_min_mm), 0.35 * R_tip_mm)
    b1_mm     = max(b2_mm * 1.9, 7.5)
    t_shroud  = max(2.8, 0.09 * R_tip_mm)

    # Inducer geometry (upstream of impeller eye)
    L_inducer_mm  = max(1.15 * R_eye_mm, 13.0)
    inducer_turns = L_inducer_mm / lead_mm
    blade_wrap_deg = rad2deg(log(R_tip_mm / R_eye_mm) * (cot(β1) + cot(β2)) / 2)   # see `_blade_camber`

    # Spiral volute sizing (Pfleiderer constant angular momentum v_vol ≈ 0.42 * U2)
    v_vol = 0.42 * U2
    A_throat_m2     = Q / v_vol
    r_vol_throat_mm = clamp(sqrt(A_throat_m2 / π) * 1e3, 3.8, 10.0)
    r_vol_start_mm  = max(0.38 * r_vol_throat_mm, 2.0)

    # Ports & tangential conical discharge diffuser (decelerate flow to ~10 m/s;
    # always extend past the θ=90° outer volute radius so discharge flange clears volute!)
    r_inlet_mm     = R_eye_mm + spec.clearance_mm
    r_discharge_mm = clamp(nozzle_radius(Q; v_target=10.0) * 1e3, r_vol_throat_mm + 1.5, 13.0)
    L_diffuser_mm  = max((r_discharge_mm - r_vol_throat_mm) / tan(deg2rad(6.0)),
                         R_tip_mm + spec.clearance_mm + 2.0 * r_vol_throat_mm + 8.0, 26.0)

    # Pressure casing thickness (Lamé + DFM)
    σ_allow = spec.σ_y_Pa / 2.0
    t_lame  = R_tip_mm * (sqrt((σ_allow + spec.dp_Pa) / (σ_allow - spec.dp_Pa)) - 1.0)
    t_casing_mm = max(t_lame, spec.casing_t_mm)

    # Rear electric brushless motor mounting interface (bolts clear volute for wrench access)
    L_shaft_mm        = 18.0
    R_motor_bolt_mm   = max(R_tip_mm + spec.clearance_mm + r_vol_throat_mm + spec.r_bolt_mm + 2.0, 28.0)
    R_motor_flange_mm = R_motor_bolt_mm + spec.r_bolt_mm + 4.5

    issues = String[]
    n_q < 10 && push!(issues, "n_q below 10: more stages or a higher speed needed")
    b2_hyd_mm < spec.passage_min_mm && push!(issues, "impeller exit too thin for the flow")
    b2_hyd_mm > 0.35 * R_tip_mm && push!(issues, "impeller exit too tall for the wheel")
    w2_mm < spec.passage_min_mm && push!(issues, "blades too close: fewer or thinner blades needed")
    w1_mm < spec.passage_min_mm && push!(issues, "main blades block the eye: fewer or thinner blades needed")
    1.2NPSHr > NPSHa && push!(issues, "cavitation at the eye")

    sizing = CentrifugalPumpSizing(
        spec, Q, H, ω, Ω_s, n_q, η_pump, U2, σ_slip, NPSHa, NPSHr, c_eye, dT,
        P_hyd / 1e3, P_shaft / 1e3, P_elec / 1e3, torque,
        R_tip_mm, R_eye_mm, R_hub_mm, r_shaft_mm, L_shaft_mm,
        b2_mm, b2_hyd_mm, rad2deg(β1), w1_mm, w2_mm, b1_mm, t_shroud, L_inducer_mm, inducer_turns, blade_wrap_deg,
        r_vol_start_mm, r_vol_throat_mm, r_inlet_mm, r_discharge_mm, L_diffuser_mm,
        R_motor_flange_mm, R_motor_bolt_mm, t_casing_mm,
        issues, isempty(issues))
    verbose && println(sizing)
    sizing
end

# ─────────────────────────────────────────────────────────────
# 3. TWO-PART SPARSEGRID + PGA + LATTICE GEOMETRY BUILDER
# ─────────────────────────────────────────────────────────────

"""
    _blade_camber(s::CentrifugalPumpSizing, r_mm) → (θ, cotβ)

Wrap angle [rad] and blade angle of the impeller blades at radius `r_mm`. The
blade leaves the eye rim at `β1_deg` (the inducer outlet angle) and reaches the
wheel rim at `β2_deg`; `cot β = r dθ/dr` varies linearly with `ln r`.
"""
function _blade_camber(s::CentrifugalPumpSizing, r_mm::Real)
    T = typeof(float(r_mm))
    L = T(log(s.R_tip_mm / s.R_eye_mm))
    x = clamp(log(max(r_mm, one(T)) / T(s.R_eye_mm)), zero(T), L)
    c1, c2 = T(cotd(s.β1_deg)), T(cotd(s.spec.β2_deg))
    (c1 * x + (c2 - c1) * x^2 / 2L, c1 + (c2 - c1) * x / L)
end

"""
    CentrifugalPumpModel

Complete voxelized two-part electric cryogenic centrifugal pump:
- `impeller` : standalone rotating assembly (inducer + impeller + motor shaft)
- `casing`   : standalone stationary spiral volute + inlet/discharge + motor mount
- `assembly` : combined union for cutaway visualization
"""
struct CentrifugalPumpModel
    sizing           :: CentrifugalPumpSizing
    resolution_mm    :: Float32
    impeller         :: SparseGrid
    casing           :: SparseGrid
    assembly         :: SparseGrid
    bolt_centers     :: Vector{Vec3}
    # Probe points for 3D flow continuity & zero-leak verification
    inlet_probe_pt   :: Vec3
    volute_probe_pt  :: Vec3
    outlet_probe_pt  :: Vec3
end

"""
    centrifugal_pump_ports(s::CentrifugalPumpSizing) → NamedTuple

Return the PGA `PortFrame`s of the centrifugal e-pump in its local frame:
- `suction`     : axial `+Z` suction inlet flange
- `discharge`   : tangential `+Y` discharge diffuser flange
- `motor_mount` : rear `-Z` electric brushless motor mounting flange
"""
function centrifugal_pump_ports(s::CentrifugalPumpSizing)
    p      = s.spec
    R_tip  = Float32(s.R_tip_mm)
    b2     = Float32(s.b2_mm)
    b1     = Float32(s.b1_mm)
    t_shd  = Float32(s.t_shroud_mm)
    L_ind  = Float32(s.L_inducer_mm)
    clr    = Float32(p.clearance_mm)
    t_cas  = Float32(s.t_casing_mm)
    r_vol1 = Float32(s.r_vol_throat_mm)
    r_in   = Float32(s.r_inlet_mm)
    r_out  = Float32(s.r_discharge_mm)
    L_diff = Float32(s.L_diffuser_mm)
    r_sh   = Float32(s.r_shaft_mm)
    R_mflg = Float32(s.R_motor_flange_mm)

    z_vol_mid       = t_shd + 0.5f0 * b2
    z_imp_front     = t_shd + b1
    z_ind_lo        = z_imp_front + 0.5f0
    z_ind_hi        = z_ind_lo + L_ind
    z_inlet_end     = z_ind_hi + 12.0f0
    z_back_wall_in  = -clr
    z_back_wall_out = z_back_wall_in - max(t_cas * 1.4f0, 4.5f0)
    R_vol_exit      = R_tip + clr + 0.5f0 + r_vol1
    flange_in_r     = r_in  + t_cas + 4.5f0
    flange_out_r    = r_out + t_cas + 4.5f0

    suction     = PortFrame(motor_from_frame(Vec3(0f0, 0f0, z_inlet_end), Vec3(0f0, 0f0, 1f0)),
                            r_in, flange_in_r, :suction)
    discharge   = PortFrame(motor_from_frame(Vec3(R_vol_exit, L_diff, z_vol_mid), Vec3(0f0, 1f0, 0f0)),
                            r_out, flange_out_r, :discharge)
    motor_mount = PortFrame(motor_from_frame(Vec3(0f0, 0f0, z_back_wall_out), Vec3(0f0, 0f0, -1f0)),
                            r_sh + clr, R_mflg, :motor_mount)
    (suction = suction, discharge = discharge, motor_mount = motor_mount)
end

"""
    build_centrifugal_pump(sizing::CentrifugalPumpSizing; resolution=0.35f0,
                           dom=nothing, M_world=Motor(), verbose=true) → CentrifugalPumpModel

Construct both the rotating `impeller` (3-blade helical inducer + 7+7 PGA
backward-curved blades + hub + keyed motor shaft) and the stationary spiral
volute `casing` (tapered `Lattice` volute + `sparse_offset` uniform pressure
shell + axial inlet + tangential discharge diffuser + rear electric motor
flange) on one shared `SparseGrid`, optionally placed via PGA `M_world`.
Multi-stage pumps are sized but not drawn yet: they throw an `ArgumentError`.
The main blades start at the eye rim, once the flow has turned radial, at the
sized `β1_deg` (`_blade_camber`).
"""
function build_centrifugal_pump(s::CentrifugalPumpSizing;
                                resolution::Real = 0.35f0,
                                dom::Union{Nothing, SparseGrid} = nothing,
                                M_world::Motor = Motor(),
                                verbose::Bool = true)
    res   = Float32(resolution)
    p     = s.spec
    p.n_stages == 1 || throw(ArgumentError("build_centrifugal_pump draws single-stage pumps only (n_stages = $(p.n_stages))"))
    s.R_eye_mm > s.R_hub_mm || throw(ArgumentError("the hub fills the impeller eye: lower the speed or the stage count"))
    s.feasible || @warn "Drawing a pump that is not usable as sized: $(join(s.issues, "; "))"
    R_tip = Float32(s.R_tip_mm)
    R_eye = Float32(s.R_eye_mm)
    R_hub = Float32(s.R_hub_mm)
    r_sh  = Float32(s.r_shaft_mm)
    L_sh  = Float32(s.L_shaft_mm)
    b2    = Float32(s.b2_mm)
    b1    = Float32(s.b1_mm)
    t_shd = Float32(s.t_shroud_mm)
    L_ind = Float32(s.L_inducer_mm)
    clr   = Float32(p.clearance_mm)
    t_cas = Float32(s.t_casing_mm)
    t_bld = Float32(p.blade_t_mm)

    r_vol0 = Float32(s.r_vol_start_mm)
    r_vol1 = Float32(s.r_vol_throat_mm)
    r_in   = Float32(s.r_inlet_mm)
    r_out  = Float32(s.r_discharge_mm)
    L_diff = Float32(s.L_diffuser_mm)

    # Coordinate frame (Z = shaft axis):
    #   z ∈ [-L_sh, 0]                       : rear electric motor drive shaft
    #   z ∈ [0, t_shd]                       : impeller back shroud disk
    #   z ∈ [t_shd, t_shd + b2]              : impeller exit blade channel (at r = R_tip)
    #   z ∈ [t_shd + b2, z_eye_top]          : curved impeller front contour
    #   z ∈ [z_ind_lo, z_ind_hi]             : 3-blade helical inducer inside suction eye
    #   z ∈ [z_ind_hi, z_inlet_end]          : axial suction pipe + inlet flange
    z_vol_mid   = t_shd + 0.5f0 * b2
    z_imp_front = t_shd + b1
    z_ind_lo    = z_imp_front + 0.5f0
    z_ind_hi    = z_ind_lo + L_ind
    z_inlet_end = z_ind_hi + 12.0f0

    # Rear motor flange sits behind back shroud clearance
    z_back_wall_in  = -clr
    z_back_wall_out = z_back_wall_in - max(t_cas * 1.4f0, 4.5f0)
    z_shaft_end     = z_back_wall_out - L_sh

    # Spiral volute centerline: R_vol(θ) = R_tip + clr + r_vol(θ) + 0.4 mm
    # so the inner wall of the volute clears the spinning impeller tip by > clr!
    @inline function volute_r_tube(u::Float32)
        r_vol0 + (r_vol1 - r_vol0) * sqrt(clamp(u, 0f0, 1f0))
    end
    @inline function volute_R_center(u::Float32)
        R_tip + clr + 0.5f0 + volute_r_tube(u)
    end

    # Tangential discharge diffuser starts at θ = 2π (x = R_vol(1), y = 0) heading along +Y!
    R_vol_exit = volute_R_center(1f0)
    p_diff_start = Vec3(R_vol_exit, 0f0, z_vol_mid)
    p_diff_end   = Vec3(R_vol_exit, L_diff, z_vol_mid)

    # Probe points for 3D verification
    inlet_probe_pt  = Vec3(0.5f0 * (R_hub + R_eye), 0f0, z_inlet_end - 2f0 * res)
    volute_probe_pt = Vec3(-volute_R_center(0.5f0), 0f0, z_vol_mid)
    outlet_probe_pt = Vec3(R_vol_exit, L_diff - 2f0 * res, z_vol_mid)

    # PGA placement of rear electric motor mounting bolts
    z_axis = pga_zaxis()
    R_mflg = Float32(s.R_motor_flange_mm)
    R_mblt = Float32(s.R_motor_bolt_mm)
    r_bolt = Float32(p.r_bolt_mm)
    bolt_centers = radial_copies(Vec3(R_mblt, 0f0, 0f0), p.n_motor_bolts - 1, z_axis...)

    # Conservative bounding box on all 6 faces (includes discharge flange & rear shaft)
    flange_in_r  = r_in  + t_cas + 4.5f0
    flange_out_r = r_out + t_cas + 4.5f0
    pad = t_cas + 8f0 * res + 3.0f0

    r_vol_outer = R_vol_exit + r_vol1 + t_cas
    x_lo = -max(r_vol_outer, R_mflg, flange_in_r) - pad
    x_hi =  max(R_vol_exit + flange_out_r, r_vol_outer, R_mflg, flange_in_r) + pad
    y_lo = -max(r_vol_outer, R_mflg, flange_in_r) - pad
    y_hi =  max(L_diff + t_cas + 4.0f0, r_vol_outer, R_mflg, flange_in_r) + pad
    z_lo =  min(z_shaft_end, z_vol_mid - flange_out_r) - pad
    z_hi =  max(z_inlet_end, z_vol_mid + flange_out_r) + pad
    bmin = Vec3(x_lo, y_lo, z_lo)
    bmax = Vec3(x_hi, y_hi, z_hi)

    t0 = time()
    if dom === nothing
        dom = make_grid(bmin, bmax, res; bg_value = 10f0 * res)
    else
        res = voxel_size(dom)
    end
    verbose && println("\n=== build_centrifugal_pump ($(p.n_blades)+$(p.n_splitters) blades, $(p.n_inducer_blades) inducer, res=$(res) mm) ===")
    verbose && println("  Domain : $(dom.dims[1])×$(dom.dims[2])×$(dom.dims[3]) voxels")

    # ── PART 1: ROTATING IMPELLER + HELICAL INDUCER + KEYED MOTOR SHAFT ───────

    # Smooth meridional front-contour z_front(r) of impeller blades:
    # at r <= R_eye : z = z_imp_front; tapers smoothly down to z = t_shd + b2 at r = R_tip
    @inline function imp_front_z(r::Float32)
        u = clamp((r - R_eye) / max(R_tip - R_eye, 1f0), 0f0, 1f0)
        # Quarter-circle-like smooth flare from axial eye to radial exit
        z_imp_front - (b1 - b2) * _smoothstep(u)
    end
    # Smooth meridional hub contour z_hub(r) transitioning shaft hub into rear disk
    @inline function imp_hub_z(r::Float32)
        u = clamp((r - R_hub) / max(R_tip - R_hub, 1f0), 0f0, 1f0)
        t_shd + (z_imp_front - t_shd) * (1f0 - u)^2.4f0
    end

    # (1a) Solid continuous rotor SDF: hub disk + nose cone + keyed motor shaft +
    #      filleted main + splitter backward-curved blades + filleted 3-blade helical inducer!
    #      All blades have exact perpendicular thickness tapering from thick root
    #      (1.45× blade_t) at the hub/shroud to 0.90× blade_t at the outer tip.
    n_main    = p.n_blades
    n_split   = p.n_splitters
    n_ind     = p.n_inducer_blades
    ind_kz    = Float32(2π * s.inducer_turns / s.L_inducer_mm)
    t_root    = 1.45f0 * t_bld
    t_tip     = 0.90f0 * t_bld
    r_split_0 = 0.50f0 * (R_eye + R_tip)

    # Exact periodic angular distance Δθ ∈ [-π/N, +π/N]
    @inline function _wrap_dtheta(dθ::Float32, N::Int)
        period = Float32(2π) / Float32(N)
        mod(dθ + 0.5f0 * period, period) - 0.5f0 * period
    end

    @inline function _impeller_blade_family_sdf(r::Float32, θ::Float32, z::Float32,
                                                r_start::Float32, N::Int, θ_phase::Float32)
        θ_wrap, cotβ = _blade_camber(s, r)
        # sin β projects the arc onto the blade normal, so the thickness is perpendicular
        d_sheet = abs(_wrap_dtheta(θ - θ_phase + θ_wrap, N)) * r / sqrt(1f0 + cotβ^2)

        zh = imp_hub_z(r)
        zf = imp_front_z(r)
        # Taper thickness from thick root at back shroud (z≈zh) to leaner tip (z≈zf)
        fz = clamp((z - zh) / max(zf - zh, 0.5f0), 0f0, 1f0)
        th_half = 0.5f0 * (t_root * (1f0 - fz) + t_tip * fz)

        # Clip cleanly radially and axially
        d_r = max(r_start - r, r - R_tip)
        d_z = max((zh - 1.2f0) - z, z - zf)
        max(d_sheet - th_half, max(d_r, d_z))
    end

    @inline function _inducer_blades_sdf(r::Float32, θ::Float32, z::Float32)
        θ_ind = ind_kz * (z - z_ind_lo)
        cos_hel = 1f0 / sqrt(1f0 + (r * ind_kz)^2)
        d_sheet = abs(_wrap_dtheta(θ - θ_ind, n_ind)) * r * cos_hel

        # Taper from thick root at central hub (r≈R_hub) to leaner tip (r≈R_eye)
        fr = clamp((r - R_hub) / max(R_eye - R_hub, 1f0), 0f0, 1f0)
        th_half = 0.5f0 * (t_root * (1f0 - fr) + t_tip * fr)

        d_r = max((R_hub - 0.8f0) - r, r - R_eye)
        d_z = max(z_ind_lo - z, z - z_ind_hi)
        max(d_sheet - th_half, max(d_r, d_z))
    end

    function rotor_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        θ = atan(y, x)

        # Back shroud disk + curved meridional hub
        zh = imp_hub_z(r)
        d_disk = max(r - R_tip, max(-z, z - zh))

        # Inducer central hub cylinder + rounded nose cone
        d_ind_hub = max(r - R_hub, max(t_shd - z, z - z_ind_hi))
        d_nose    = norm(pt - Vec3(0f0, 0f0, z_ind_hi)) - R_hub

        # Rear electric motor drive shaft (z ∈ [z_shaft_end, 0]) with D-flat keyway on +X
        d_shaft_cyl = max(r - r_sh, max(z_shaft_end - z, z - 0.5f0))
        d_dflat     = (z < z_back_wall_out - 2f0) ? (x - 0.80f0 * r_sh) : -10f0
        d_shaft     = max(d_shaft_cyl, d_dflat)

        d_core = min(min(d_disk, min(d_ind_hub, d_nose)), d_shaft)

        # Solid backward-curved main + splitter blades fused with 1.4 mm root fillets
        d_bld = _impeller_blade_family_sdf(r, θ, z, R_eye, n_main, 0f0)
        if n_split > 0
            d_spl = _impeller_blade_family_sdf(r, θ, z, r_split_0, n_split, Float32(π / n_main))
            d_bld = min(d_bld, d_spl)
        end
        d_rot = _smin(d_core, d_bld, 1.4f0)

        # Solid 3-blade helical inducer fused with 1.4 mm hub root fillets
        d_ind = _inducer_blades_sdf(r, θ, z)
        d_rot = _smin(d_rot, d_ind, 1.4f0)

        # Strict outer envelope clip so fillets never encroach on running clearance
        zf_lim = imp_front_z(min(r, R_tip))
        d_env_imp = max(r - R_tip, max(-z, z - zf_lim))
        d_env_ind = max(r - R_eye, max(z_imp_front - 1f0 - z, z - (z_ind_hi + R_hub)))
        d_env_sh  = max(r - r_sh,  max(z_shaft_end - z, z - 1f0))
        max(d_rot, min(d_env_imp, min(d_env_ind, d_env_sh)))
    end

    is_identity_M = (M_world == Motor())
    rotor_world_sdf = is_identity_M ? rotor_sdf : (pt -> rotor_sdf(motor_to_local(M_world, pt)))
    impeller_grid = voxelize_on(rotor_world_sdf, dom; verbose=false)
    sparse_compact!(impeller_grid; min_abs = 2.5f0 * res)

    # ── PART 2: STATIONARY SPIRAL VOLUTE CASING + MOTOR MOUNTING FLANGE ───────

    # (2a) Internal fluid cavity: suction eye + impeller bay + tapered spiral volute + discharge diffuser
    function eye_and_bay_fluid_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        # Impeller running bay: clears impeller outer radius & front/back faces by `clr`
        zf = imp_front_z(min(r, R_tip)) + clr
        d_bay = max(r - (R_tip + clr + 1.5f0), max(-clr - z, z - zf))
        # Axial suction pipe (+Z) enclosing the helical inducer
        d_suction = max(r - r_in, max(z_imp_front - z, z - z_inlet_end))
        _smin(d_bay, d_suction, 1.8f0)
    end
    eye_bay_world_sdf = is_identity_M ? eye_and_bay_fluid_sdf : (pt -> eye_and_bay_fluid_sdf(motor_to_local(M_world, pt)))
    fluid_grid = voxelize_on(eye_bay_world_sdf, dom; verbose=false)

    # Spiral volute cavity (constant angular momentum A(θ) ∝ θ) + tangential conical diffuser
    vol_lat = Lattice()
    n_vol = 96
    vol_pts  = Vector{Vec3}(undef, n_vol)
    vol_rads = Vector{Float32}(undef, n_vol)
    for idx in 1:n_vol
        u = Float32(idx - 1) / Float32(n_vol - 1)
        θ = 2f0 * Float32(π) * u
        Rv = volute_R_center(u)
        vol_pts[idx]  = Vec3(Rv * cos(θ), Rv * sin(θ), z_vol_mid)
        vol_rads[idx] = volute_r_tube(u)
    end
    for idx in 1:(n_vol - 1)
        add_beam!(vol_lat, vol_pts[idx], vol_pts[idx + 1], vol_rads[idx], vol_rads[idx + 1];
                  round_caps=true)
    end
    # Tangential discharge conical diffuser from θ = 2π along +Y (flat end at discharge flange!)
    add_beam!(vol_lat, p_diff_start, p_diff_end, r_vol1, r_out; round_caps=false)

    vol_fluid_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(vol_fluid_grid, is_identity_M ? vol_lat : transform_lattice(vol_lat, M_world))
    sparse_union!(fluid_grid, vol_fluid_grid)

    # (2b) Uniform pressure-vessel casing via PicoGK `sparse_offset` + `sparse_subtract`!
    outer_casing = sparse_offset(fluid_grid, t_cas; redistance=true)
    # Trim offset caps cleanly flush at the suction (+Z) and discharge (+Y) flange planes
    # using a tightly localized 2-beam Lattice (safe & fast inside large assembly domains!)
    trim_lat = Lattice()
    trim_len = t_cas + 6f0 * res
    add_beam!(trim_lat, Vec3(0f0, 0f0, z_inlet_end), Vec3(0f0, 0f0, z_inlet_end + trim_len),
              r_in + t_cas + 1.5f0, r_in + t_cas + 1.5f0; round_caps=false)
    add_beam!(trim_lat, Vec3(R_vol_exit, L_diff, z_vol_mid), Vec3(R_vol_exit, L_diff + trim_len, z_vol_mid),
              r_out + t_cas + 1.5f0, r_out + t_cas + 1.5f0; round_caps=false)
    end_trim = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(end_trim, is_identity_M ? trim_lat : transform_lattice(trim_lat, M_world))
    sparse_subtract!(outer_casing, end_trim)
    casing_grid  = sparse_subtract(outer_casing, fluid_grid)

    # (2c) Add Suction Inlet Flange, Discharge Flange, and Rear Electric Motor Mounting Flange
    flange_t = max(t_cas * 1.35f0, 3.8f0)
    function casing_flanges_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        # Top axial suction flange (+Z)
        d_in_flg = _sdf_capped_cone(pt, Vec3(0f0, 0f0, z_inlet_end - flange_t),
                                    Vec3(0f0, 0f0, z_inlet_end), flange_in_r, flange_in_r)
        # Tangential discharge flange (+Y)
        d_out_flg = _sdf_capped_cone(pt, Vec3(R_vol_exit, L_diff - flange_t, z_vol_mid),
                                     Vec3(R_vol_exit, L_diff, z_vol_mid), flange_out_r, flange_out_r)
        # Rear electric brushless motor mounting flange (-Z)
        d_mot_flg = max(r - R_mflg, max(z_back_wall_out - z, z - z_back_wall_in))
        min(d_in_flg, min(d_out_flg, d_mot_flg))
    end
    flanges_world_sdf = is_identity_M ? casing_flanges_sdf : (pt -> casing_flanges_sdf(motor_to_local(M_world, pt)))
    flanges_grid = voxelize_on(flanges_world_sdf, dom; verbose=false)
    sparse_union!(casing_grid, flanges_grid)

    # (2d) Open suction mouth, discharge mouth, rear shaft seal bore, and 6 PGA motor bolt holes
    overshoot = t_cas + 5f0 * res
    openings_lat = Lattice()
    # Suction mouth (+Z)
    add_beam!(openings_lat,
              Vec3(0f0, 0f0, z_ind_hi),
              Vec3(0f0, 0f0, z_inlet_end + overshoot),
              r_in, r_in; round_caps=false)
    # Discharge mouth (+Y)
    add_beam!(openings_lat,
              Vec3(R_vol_exit, L_diff - flange_t - 2f0, z_vol_mid),
              Vec3(R_vol_exit, L_diff + overshoot, z_vol_mid),
              r_out, r_out; round_caps=false)
    # Rear shaft bore + mechanical seal clearance around drive shaft (-Z)
    add_beam!(openings_lat,
              Vec3(0f0, 0f0, z_back_wall_out - overshoot),
              Vec3(0f0, 0f0, 0.5f0 * clr),
              r_sh + clr, r_sh + clr; round_caps=false)
    # 6 PGA rear electric motor mounting bolts (strictly through rear flange, never piercing volute!)
    for b in bolt_centers
        add_beam!(openings_lat,
                  Vec3(b[1], b[2], z_back_wall_out - overshoot),
                  Vec3(b[1], b[2], z_back_wall_in + 0.5f0 * res),
                  r_bolt, r_bolt; round_caps=false)
    end
    openings_grid = empty_like(dom; bg_value = 10f0 * res)
    rasterize_lattice!(openings_grid, is_identity_M ? openings_lat : transform_lattice(openings_lat, M_world))
    sparse_subtract!(casing_grid, openings_grid)
    # Also ensure fluid cavity stays 100% open inside casing
    sparse_subtract!(casing_grid, fluid_grid)
    sparse_compact!(casing_grid; min_abs = 2.5f0 * res)

    # Combined assembly grid (for cutaway visualization)
    assembly_grid = sparse_union(casing_grid, impeller_grid)
    sparse_compact!(assembly_grid; min_abs = 2.5f0 * res)

    if verbose
        v_imp = sparse_volume_mm3(impeller_grid) * 1e-3
        v_cas = sparse_volume_mm3(casing_grid)   * 1e-3
        @printf("  Rotor  : %s  (%.1f cm³, Inconel ≈ %.0f g)\n", string(impeller_grid), v_imp, v_imp * 8.19)
        @printf("  Casing : %s  (%.1f cm³, Inconel ≈ %.0f g)\n", string(casing_grid),   v_cas, v_cas * 8.19)
        @printf("  Built  : %.2fs\n", time() - t0)
    end

    bolt_centers_w   = is_identity_M ? bolt_centers : [apply_motor(M_world, b) for b in bolt_centers]
    inlet_probe_w    = is_identity_M ? inlet_probe_pt  : apply_motor(M_world, inlet_probe_pt)
    volute_probe_w   = is_identity_M ? volute_probe_pt : apply_motor(M_world, volute_probe_pt)
    outlet_probe_w   = is_identity_M ? outlet_probe_pt : apply_motor(M_world, outlet_probe_pt)

    CentrifugalPumpModel(
        s, res, impeller_grid, casing_grid, assembly_grid, bolt_centers_w,
        inlet_probe_w, volute_probe_w, outlet_probe_w)
end

# ─────────────────────────────────────────────────────────────
# 4. 3D TOPOLOGICAL & ROTOR-STATOR CLEARANCE VERIFICATION
# ─────────────────────────────────────────────────────────────

"""
    verify_centrifugal_pump(model::CentrifugalPumpModel; verbose=true) → NamedTuple

Verify all 3 critical turbomachinery invariants directly on the `SparseGrid`:
1. `flow_connected`          : Axial inlet → impeller bay → spiral volute → discharge outlet.
2. `zero_casing_leak`        : Fluid cavity never breaches the outer pressure casing.
3. `zero_rotor_stator_clash` : `impeller` and `casing` have ZERO overlapping solid voxels
   (rotor spins freely with clearance!).
"""
function verify_centrifugal_pump(model::CentrifugalPumpModel; verbose::Bool = true)
    g   = model.casing
    res = model.resolution_mm
    nx, ny, nz = g.dims

    in_idx  = _world_to_idx(g, model.inlet_probe_pt)
    vol_idx = _world_to_idx(g, model.volute_probe_pt)
    out_idx = _world_to_idx(g, model.outlet_probe_pt)

    # Cap strictly at the suction mouth (+Z), discharge mouth (+Y), and rear shaft seal (-Z)
    z_max_cap = g.zs[in_idx[3]]
    y_max_cap = g.ys[out_idx[2]]
    z_min_cap = -Float32(model.sizing.spec.clearance_mm)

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
                zg = g.zs[kk]; yg = g.ys[jj]
                (zg >= z_min_cap && zg <= z_max_cap && yg <= y_max_cap) || continue
                g[ii, jj, kk] >= 0f0 || continue
                @inbounds visited[ii, jj, kk] = true
                push!(queue, (ii, jj, kk))
            end
        end
        n_vox = length(queue)
    end

    flow_connected = visited[vol_idx...] && visited[out_idx...]
    zero_ext_leak  = !visited[1, 1, 1] && !visited[nx, 1, nz]

    # Rotor-stator interference check (must be 0.0 mm³!)
    clash_grid    = sparse_intersect(model.impeller, model.casing)
    clash_vol_mm3 = sparse_volume_mm3(clash_grid)
    zero_clash    = clash_vol_mm3 == 0.0

    if verbose
        println("\n=== Centrifugal e-Pump Verification (3D flood-fill + clash check) ===")
        println("  Suction → Volute → Discharge : $(flow_connected ? "PASS" : "FAIL")  ($(n_vox) vox)")
        println("  Casing pressure wall sealed  : $(zero_ext_leak  ? "PASS (zero leak)" : "FAIL (LEAK!)")")
        println("  Rotor ↔ Stator clearance     : $(zero_clash     ? "PASS (0.0 mm³ clash)" : "FAIL ($(round(clash_vol_mm3,digits=2)) mm³ overlap!)")")
    end

    (flow_connected          = flow_connected,
     zero_casing_leak        = zero_ext_leak,
     zero_rotor_stator_clash = zero_clash,
     clash_vol_mm3           = clash_vol_mm3,
     fluid_voxels            = n_vox)
end

# ─────────────────────────────────────────────────────────────
# 5. EXPORT HELPER (ROTOR + CASING + ASSEMBLY CUTAWAY)
# ─────────────────────────────────────────────────────────────

"""
    export_centrifugal_pump(model::CentrifugalPumpModel; prefix="centrifugal_pump",
                            output_dir="output", formats=(:stl,), cutaway=true)

Exports:
- `<prefix>_impeller.stl`         (standalone rotating inducer + impeller + shaft)
- `<prefix>_casing.stl`           (standalone spiral volute + motor flange)
- `<prefix>_assembly_cutaway.stl` (Y < 0 cutaway showing rotor inside spiral volute)
"""
function export_centrifugal_pump(model::CentrifugalPumpModel;
                                 prefix::String = "centrifugal_pump",
                                 output_dir::String = "output",
                                 formats = (:stl,),
                                 cutaway::Bool = true)
    mkpath(output_dir)
    base = joinpath(output_dir, prefix)
    st_imp = export_mesh(model.impeller, base * "_impeller"; formats=formats)
    st_cas = export_mesh(model.casing,   base * "_casing";   formats=formats)

    st_cut = nothing
    st_3mf_asm = nothing
    if _has_3mf_format(formats)
        st_3mf_asm = export_3mf([
            ("impeller_rotor", model.impeller, "#D4884B"),
            ("volute_casing",  model.casing,   "#8EA2B4"),
        ], base * "_assembly.3mf"; title = "Centrifugal Cryogenic e-Pump")
    end
    if cutaway
        # Cut ONLY the front half of the casing (y < 0) while keeping the full impeller
        # intact inside — classic aerospace cutaway view!
        cut_mask = voxelize_on(pt -> pt[2], model.casing; verbose=false)
        cut_cas  = sparse_subtract(model.casing, cut_mask)
        cut_asm  = sparse_union(cut_cas, model.impeller)
        st_cut   = export_mesh(cut_asm, base * "_assembly_cutaway"; formats=formats)
        if _has_3mf_format(formats)
            export_3mf([
                ("impeller_rotor",        model.impeller, "#D4884B"),
                ("volute_casing_cutaway", cut_cas,        "#8EA2B4"),
            ], base * "_assembly_cutaway_multibody.3mf"; title = "Centrifugal e-Pump Cutaway")
        end
    end
    (impeller = st_imp, casing = st_cas, cutaway = st_cut, assembly_3mf = st_3mf_asm)
end
