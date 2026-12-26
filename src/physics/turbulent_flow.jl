# ============================================================
#  turbulent_flow.jl — Internal turbulent flow correlations
#
#  All functions accept SI units.
#  All functions are standalone (no global fluid state).
#
#  Typical usage:
#    f = fluid(:water_60C)
#    v  = pipe_velocity(flow_m3s, D_i)
#    Re = reynolds(f.ρ, v, D_i, f.μ)
#    ff = blasius_friction(Re)
#    h  = dittus_boelter(Re, f.Pr, f.k, D_i)
#    Δp = darcy_pressure_drop(ff, L, D_i, f.ρ, v)
# ============================================================

# ─────────────────────────────────────────────────────────────
# KINEMATICS
# ─────────────────────────────────────────────────────────────

"""
    pipe_velocity(flow_m3s, D) → v [m/s]

Mean flow velocity in a circular pipe of inner diameter `D` [m].
"""
pipe_velocity(flow_m3s, D) = flow_m3s / (π * (D / 2)^2)

"""
    nozzle_radius(flow_m3s; v_target=1.0) → r [m]

Radius of a nozzle (circular cross-section) sized for a target velocity.
Default target: 1 m/s (low-velocity inlet/outlet fitting).

    r_m = nozzle_radius(1e-4)           # 0.1 L/s → r ≈ 5.6 mm
    r_m = nozzle_radius(1e-4, v_target=0.5)
"""
nozzle_radius(flow_m3s; v_target=1.0) = sqrt(flow_m3s / (π * v_target))

# ─────────────────────────────────────────────────────────────
# DIMENSIONLESS NUMBERS
# ─────────────────────────────────────────────────────────────

"""
    reynolds(ρ, v, D, μ) → Re [-]

Reynolds number for pipe flow.
- `ρ`  : density [kg/m³]
- `v`  : mean velocity [m/s]
- `D`  : hydraulic diameter [m]
- `μ`  : dynamic viscosity [Pa·s]
"""
reynolds(ρ, v, D, μ) = ρ * v * D / μ

# ─────────────────────────────────────────────────────────────
# FRICTION FACTORS
# ─────────────────────────────────────────────────────────────

"""
    blasius_friction(Re) → f [-]

Blasius correlation for turbulent friction in smooth pipes.
Valid for Re ∈ [4 000, 100 000].

    f = 0.316 · Re^(−0.25)
"""
blasius_friction(Re) = 0.316 * Re^(-0.25)

"""
    gyroid_lbm_friction(Re, wall_ratio; model=:geometry) → Darcy friction factor

LBM-based estimate for one periodic gyroid passage, without ports.
Use the nominal wall thickness divided by the cell pitch as `wall_ratio`.
Compute Re with the mean passage velocity and hydraulic diameter from the
measured wetted area. The fit covers 35 ≤ Re ≤ 105 and 0.025 ≤ wall_ratio ≤ 0.15.

Use `model=:geometry` for the four-parameter fit or `model=:scaled` for the
single multiplier fitted to the same cases. Both are numerical estimates
(validation/lbm/friction.jl). Neither changes compact HX sizing.
"""
function gyroid_lbm_friction(Re::Real, wall_ratio::Real; model::Symbol=:geometry)
    35 <= Re <= 105 || throw(DomainError(Re, "gyroid fit requires 35 ≤ Re ≤ 105"))
    0.025 <= wall_ratio <= 0.15 ||
        throw(DomainError(wall_ratio, "gyroid fit requires 0.025 ≤ thickness/pitch ≤ 0.15"))
    if model === :scaled
        # Freeze the 1D law used for calibration even if the sizer changes.
        return 3.633447607404539 * (48.0 / Re + 1.65 * Re^(-0.18))
    elseif model === :geometry
        return (227.04766164548553 - 255.54046359486864 * wall_ratio) / Re +
               1.9840846174566245 + 3.932279631487681 * wall_ratio
    end
    throw(ArgumentError("expected :geometry or :scaled"))
end

"""
    colebrook_friction(Re, ε_D; f0=blasius_friction(Re)) → f [-]

Colebrook-White equation (implicit, solved by fixed-point iteration).
Valid for all turbulent Re; `ε_D` = roughness / diameter.
Falls back to Blasius for smooth pipes (`ε_D = 0`).

    f = colebrook_friction(50_000, 0.0)       # smooth pipe
    f = colebrook_friction(50_000, 1.5e-3)    # steel pipe ε≈0.045mm, D=30mm
"""
function colebrook_friction(Re, ε_D; f0=blasius_friction(Re))
    ε_D == 0 && return f0
    f = f0
    for _ in 1:20
        lhs = -2.0 * log10(ε_D / 3.7 + 2.51 / (Re * sqrt(f)))
        f_new = (1.0 / lhs)^2
        abs(f_new - f) < 1e-10 * f && return f_new
        f = f_new
    end
    f
end

# ─────────────────────────────────────────────────────────────
# PRESSURE DROP
# ─────────────────────────────────────────────────────────────

"""
    darcy_pressure_drop(f, L, D, ρ, v) → Δp [Pa]

Darcy-Weisbach pressure drop for a straight pipe segment.
- `f`  : Darcy friction factor (dimensionless)
- `L`  : pipe length [m]
- `D`  : inner diameter [m]
- `ρ`  : density [kg/m³]
- `v`  : mean velocity [m/s]
"""
darcy_pressure_drop(f, L, D, ρ, v) = f * (L / D) * (ρ * v^2 / 2)

# ─────────────────────────────────────────────────────────────
# CONVECTIVE HEAT TRANSFER
# ─────────────────────────────────────────────────────────────

"""
    dittus_boelter(Re, Pr, k, D; heating=true) → h [W/(m²·K)]

Dittus-Boelter correlation for fully developed turbulent convection.
Valid for Re > 10 000, Pr ∈ [0.6, 160], L/D > 10.

- `heating=true`  : fluid is being heated  → Nu = 0.023 Re^0.8 Pr^0.4
- `heating=false` : fluid is being cooled  → Nu = 0.023 Re^0.8 Pr^0.3

    h = dittus_boelter(50_000, 2.98, 0.654, 4e-3)  # water @ 60°C in D=4mm tube
"""
function dittus_boelter(Re, Pr, k, D; heating=true)
    Re < 10_000 && @warn "Re=$(round(Int,Re)) < 10 000 — Dittus-Boelter out of range"
    n = heating ? 0.4 : 0.3
    0.023 * Re^0.8 * Pr^n * k / D
end

"""
    gnielinski(Re, Pr, k, D) → h [W/(m²·K)]

Gnielinski correlation — more accurate than Dittus-Boelter for
Re ∈ [3 000, 5×10⁶] and Pr ∈ [0.5, 2000].

    Nu = (f/8)(Re−1000)Pr / (1 + 12.7√(f/8)(Pr^(2/3)−1))
"""
function gnielinski(Re, Pr, k, D)
    f  = blasius_friction(Re)
    Nu = (f / 8) * (Re - 1000) * Pr / (1 + 12.7 * sqrt(f / 8) * (Pr^(2/3) - 1))
    Nu * k / D
end

"""
    norris_roughness_factor(f_rough, f_smooth, Pr) → Float64

Norris (1971) rough-wall Nusselt enhancement factor for turbulent internal flow:

    Nu_rough / Nu_smooth = min(f_rough / f_smooth, 4.0)^n,   n = 0.68 * Pr^0.215

Note: empirical upper-bound estimate; uncertain at high LPBF relative roughness
(`f_rough / f_smooth ≈ 2.5–3.2`), so use to bracket smooth vs rough convection.
"""
function norris_roughness_factor(f_rough::Real, f_smooth::Real, Pr::Real)
    r = clamp(Float64(f_rough) / max(Float64(f_smooth), 1e-12), 1.0, 4.0)
    n = 0.68 * Float64(Pr)^0.215
    r^n
end

# ─────────────────────────────────────────────────────────────
# TUBE/PIPE SIZING
# ─────────────────────────────────────────────────────────────

"""
    tube_heat_transfer(h, D, L, dT_lm) → Q [W]

Heat transferred through a single straight tube (convection from inside wall).
- `h`     : heat transfer coefficient [W/(m²·K)]
- `D`     : inner diameter [m]
- `L`     : length [m]
- `dT_lm` : log-mean temperature difference [K]
"""
tube_heat_transfer(h, D, L, dT_lm) = h * π * D * L * dT_lm

"""
    min_tubes(Q_W, Q_per_tube) → n

Minimum number of parallel tubes to achieve total heat duty `Q_W`.
"""
min_tubes(Q_W, Q_per_tube) = max(1, Int(ceil(Q_W / Q_per_tube)))

"""
    channel_diameter_from_dp(Q_ch_m3s, dp_max_Pa, L_m, ρ, μ;
                              D_lo=1e-4, D_hi=2e-2, tol=1e-7) → D [m]

Invert Darcy-Weisbach + Blasius to find the minimum channel diameter such
that the pressure drop for a single channel with flow rate `Q_ch_m3s` and
length `L_m` does not exceed `dp_max_Pa`.

Uses bisection (50 iterations, converges to `tol` m ≈ 0.1 µm).
"""
function channel_diameter_from_dp(Q_ch_m3s, dp_max_Pa, L_m, ρ, μ;
                                   D_lo=1e-4, D_hi=2e-2, tol=1e-7)
    function dp_for_D(D)
        v  = Q_ch_m3s / (π * (D / 2)^2)
        Re = ρ * v * D / μ
        f  = Re > 2300 ? 0.316 * Re^(-0.25) : 64 / max(Re, 1.0)
        f * (L_m / D) * (ρ * v^2 / 2)
    end
    # Ensure bounds bracket the root
    dp_lo = dp_for_D(D_lo)
    dp_hi = dp_for_D(D_hi)
    dp_lo <= dp_max_Pa && return D_lo   # even smallest D is under budget
    dp_hi >= dp_max_Pa && return D_hi   # even largest D exceeds budget
    for _ in 1:50
        D_mid = (D_lo + D_hi) / 2
        D_hi - D_lo < tol && break
        dp_for_D(D_mid) > dp_max_Pa ? (D_lo = D_mid) : (D_hi = D_mid)
    end
    (D_lo + D_hi) / 2
end

"""
    pipe_sizing(flow_m3s, dp_max_Pa, L, f::FluidProps;
                D_i=4e-3, dT_lm=40.0, heating=true) → NamedTuple

Single-tube sizing for given flow rate and pressure-drop budget.
Returns Re, v, friction factor, h, Δp, Q for a tube of diameter `D_i` and length `L`.
"""
function pipe_sizing(flow_m3s, dp_max_Pa, L, f::FluidProps;
                     D_i=4e-3, dT_lm=40.0, heating=true)
    v     = pipe_velocity(flow_m3s, D_i)
    Re    = reynolds(f.ρ, v, D_i, f.μ)
    ff    = blasius_friction(Re)
    Δp    = darcy_pressure_drop(ff, L, D_i, f.ρ, v)
    h     = dittus_boelter(Re, f.Pr, f.k, D_i; heating)
    Q     = tube_heat_transfer(h, D_i, L, dT_lm)
    (v=v, Re=Re, f=ff, Δp=Δp, h=h, Q=Q,
     n_tubes_dp = max(1, Int(ceil(Δp / dp_max_Pa))),
     n_tubes_Q  = max(1, Int(ceil(1.0 / Q))))  # per unit Q_W
end
