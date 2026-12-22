# ============================================================
#  compressible_flow.jl — Compressible (isentropic) flow
#
#  Ideal-gas, 1-D isentropic relations + Prandtl-Meyer
#  expansion function + thrust coefficient.
#
#  All quantities in SI unless otherwise noted.
#  γ = ratio of specific heats (Cp/Cv), default 1.4 for air.
# ============================================================

# ─────────────────────────────────────────────────────────────
# PRANDTL-MEYER EXPANSION
# ─────────────────────────────────────────────────────────────

"""
    prandtl_meyer(M, γ) → ν [rad]

Prandtl-Meyer expansion function: total turning angle from M=1 to M.

    ν = √((γ+1)/(γ-1)) · atan(√((γ-1)/(γ+1)·(M²-1))) − atan(√(M²-1))

Valid for M ≥ 1.  Returns 0 for M < 1+ε.
"""
function prandtl_meyer(M::Float64, γ::Float64=1.4)
    M ≤ 1.0 && return 0.0
    r = sqrt((γ+1)/(γ-1))
    r * atan(sqrt((γ-1)/(γ+1) * (M^2 - 1))) - atan(sqrt(M^2 - 1))
end

"""
    mach_from_pm(ν, γ) → M ≥ 1

Inverse Prandtl-Meyer: supersonic Mach number for turning angle ν [rad].
Uses Newton iteration with analytic derivative dν/dM.
"""
function mach_from_pm(ν::Float64, γ::Float64=1.4)
    ν < 1e-12 && return 1.0001
    M = 1.0 + 1.2*ν   # linear initial guess (good for small ν)
    for _ in 1:60
        f  = prandtl_meyer(M, γ) - ν
        dν = sqrt(M^2 - 1) / (M * (1 + (γ-1)/2 * M^2))
        M -= f / dν
        M  = max(M, 1.0001)
        abs(f) < 1e-12 && break
    end
    M
end

# ─────────────────────────────────────────────────────────────
# ISENTROPIC RELATIONS
# ─────────────────────────────────────────────────────────────

"""
    area_mach_ratio(M, γ) → A/A* [-]

Isentropic area-Mach relation: A/A* for a given Mach number.

    A/A* = (1/M) · ((2/(γ+1)) · (1 + (γ-1)/2 · M²))^((γ+1)/(2(γ-1)))
"""
function area_mach_ratio(M::Float64, γ::Float64=1.4)
    ex = (γ+1) / (2*(γ-1))
    (1/M) * ((2/(γ+1)) * (1 + (γ-1)/2 * M^2))^ex
end

"""
    mach_from_area_ratio(AR, γ; supersonic=true) → M

Solve A/A* = AR for Mach number via Newton iteration.
- `supersonic=true`  : returns the M > 1 solution (nozzle diverging section)
- `supersonic=false` : returns the M < 1 solution (nozzle converging section)
"""
function mach_from_area_ratio(AR::Float64, γ::Float64=1.4; supersonic::Bool=true)
    M = supersonic ? 3.0 : 0.3   # initial guess
    for _ in 1:50
        f  = area_mach_ratio(M, γ) - AR
        dM = 1e-6
        df = (area_mach_ratio(M+dM, γ) - area_mach_ratio(M-dM, γ)) / (2dM)
        M -= f / df
        M  = supersonic ? max(M, 1.001) : clamp(M, 1e-4, 0.999)
        abs(f) < 1e-10 && break
    end
    M
end

"""
    isentropic_pressure_ratio(M, γ) → p/p0 [-]

Static-to-total pressure ratio for isentropic flow.

    p/p0 = (1 + (γ-1)/2 · M²)^(−γ/(γ-1))
"""
isentropic_pressure_ratio(M::Float64, γ::Float64=1.4) =
    (1 + (γ-1)/2 * M^2)^(-γ/(γ-1))

"""
    isentropic_temperature_ratio(M, γ) → T/T0 [-]

Static-to-total temperature ratio.

    T/T0 = (1 + (γ-1)/2 · M²)^(−1)
"""
isentropic_temperature_ratio(M::Float64, γ::Float64=1.4) =
    1.0 / (1 + (γ-1)/2 * M^2)

# ─────────────────────────────────────────────────────────────
# VANDENKERCKHOVE & THRUST
# ─────────────────────────────────────────────────────────────

"""
    vandenkerckhove(γ) → Γ [-]

Vandenkerckhove function used in mass-flow and thrust-coefficient formulas.

    Γ = √γ · (2/(γ+1))^((γ+1)/(2(γ-1)))
"""
vandenkerckhove(γ::Float64=1.4) = sqrt(γ) * (2/(γ+1))^((γ+1)/(2*(γ-1)))

"""
    thrust_coefficient(γ, expansion_ratio, p_e_ratio; p_a_ratio=0.0) → C_F

Nozzle thrust coefficient from isentropic relations.

- `expansion_ratio`  : A_exit / A_throat
- `p_e_ratio`        : p_exit / p_chamber
- `p_a_ratio`        : p_ambient / p_chamber (0 for vacuum)

    C_F = Γ·√(2γ/(γ-1)·(1−(p_e/p_c)^((γ-1)/γ))) + (p_e/p_c−p_a/p_c)·AR
"""
function thrust_coefficient(γ::Float64, expansion_ratio::Float64,
                            p_e_ratio::Float64; p_a_ratio::Float64=0.0)
    Γ = vandenkerckhove(γ)
    Γ * sqrt(2γ/(γ-1) * (1 - p_e_ratio^((γ-1)/γ))) +
        (p_e_ratio - p_a_ratio) * expansion_ratio
end

"""
    specific_impulse(C_F, γ, R_gas, T_c) → Isp [s]

Vacuum specific impulse from thrust coefficient and chamber conditions.

    Isp = C_F · c* / g0
where c* = √(R·T_c) / Γ  is the characteristic velocity.
"""
function specific_impulse(C_F::Float64, γ::Float64, R_gas::Float64, T_c::Float64)
    Γ    = vandenkerckhove(γ)
    c_star = sqrt(R_gas * T_c) / Γ
    C_F * c_star / g0
end

# ─────────────────────────────────────────────────────────────
# NOZZLE SIZING
# ─────────────────────────────────────────────────────────────

"""
    bartz_htc(p_c_Pa, D_t_m, c_star_m_s, mu_g_Pa_s, cp_g_J_kgK, Pr_g, T_c_K, gamma_c)
        → (h_g [W/(m²·K)], T_aw [K])

Simplified Bartz (1957) hot-gas convective HTC at the throat + adiabatic wall temperature.

    G    = p_c / c*                                   (throat mass flux [kg/(m²·s)])
    h_g  = 0.026 / D_t^0.2 × (μ^0.2 × cp / Pr^0.6) × G^0.8
    T_aw = T_c × (2 + r·(γ−1)) / (γ+1)               (M=1, r = Pr^(1/3) turbulent)

Correction factor σ = 1. With a cold wall (T_wg/T_c ≈ 0.25) the full Bartz σ is
≈ 1.3 at the throat, so this form underestimates h_g; see `bartz_htc_local`.
"""
function bartz_htc(p_c_Pa::Float64, D_t_m::Float64, c_star_m_s::Float64,
                   mu_g_Pa_s::Float64, cp_g_J_kgK::Float64, Pr_g::Float64,
                   T_c_K::Float64, gamma_c::Float64)
    G    = p_c_Pa / c_star_m_s
    h_g  = (0.026 / D_t_m^0.2) * (mu_g_Pa_s^0.2 * cp_g_J_kgK / Pr_g^0.6) * G^0.8
    r    = Pr_g^(1/3)
    T_aw = T_c_K * (2.0 + r * (gamma_c - 1.0)) / (gamma_c + 1.0)
    return h_g, T_aw
end

"""
    nozzle_throat_area(F_N, p_c, C_F) → A_t [m²]

Throat area required to produce thrust `F_N` [N] at chamber pressure `p_c` [Pa].

    A_t = F_N / (p_c · C_F)
"""
nozzle_throat_area(F_N::Float64, p_c::Float64, C_F::Float64) = F_N / (p_c * C_F)

"""
    nozzle_size(F_N, p_c; γ, expansion_ratio, p_a_ratio) → NamedTuple

Integrated nozzle sizing: from thrust + chamber pressure to throat/exit geometry.

Returns `(A_t, R_t, A_e, R_e, M_e, p_e, C_F, Isp, Γ, p_e_ratio)` in SI.

    s = nozzle_size(10_000.0, 5e6; γ=1.22, expansion_ratio=25.0)
"""
function nozzle_size(F_N::Float64, p_c::Float64;
                     γ               = 1.22,
                     T_c             = 3500.0,
                     M_mol           = 0.022,
                     expansion_ratio = 25.0,
                     p_a_ratio       = 0.0)
    γ = Float64(γ)
    M_e       = mach_from_area_ratio(Float64(expansion_ratio), γ)
    p_e_ratio = isentropic_pressure_ratio(M_e, γ)
    C_F       = thrust_coefficient(γ, Float64(expansion_ratio), p_e_ratio;
                                   p_a_ratio=Float64(p_a_ratio))
    A_t = nozzle_throat_area(F_N, p_c, C_F)
    A_e = A_t * expansion_ratio
    R_gas = R_univ / Float64(M_mol)
    Isp_s = specific_impulse(C_F, γ, R_gas, Float64(T_c))
    (A_t       = A_t,
     R_t       = sqrt(A_t / π),
     A_e       = A_e,
     R_e       = sqrt(A_e / π),
     M_e       = M_e,
     p_e       = p_e_ratio * p_c,
     p_e_ratio = p_e_ratio,
     C_F       = C_F,
     Isp       = Isp_s,
     Γ         = vandenkerckhove(γ))
end

"""
    bartz_htc_local(p_c_Pa, D_t_m, c_star_m_s, mu_g_Pa_s, cp_g_J_kgK, Pr_g, T_c_K, gamma_c;
                    area_ratio, M, T_wall_K) → (h_g [W/(m²·K)], T_aw [K], σ)

Full Bartz (1957) hot-gas HTC at a station of local area ratio `A/A_t` and Mach `M`:

    h_g  = 0.026/D_t^0.2 · (μ^0.2 cp / Pr^0.6) · (p_c/c*)^0.8 · (A_t/A)^0.9 · σ
    σ    = [ (½ T_wg/T_c · (1 + (γ−1)/2 M²) + ½)^0.68 · (1 + (γ−1)/2 M²)^0.12 ]⁻¹
    T_aw = T_c · (1 + r (γ−1)/2 M²) / (1 + (γ−1)/2 M²),   r = Pr^(1/3)

The throat-curvature term `(D_t/R_c)^0.1` is taken as 1.
"""
function bartz_htc_local(p_c_Pa::Real, D_t_m::Real, c_star_m_s::Real, mu_g_Pa_s::Real,
                         cp_g_J_kgK::Real, Pr_g::Real, T_c_K::Real, gamma_c::Real;
                         area_ratio::Real, M::Real, T_wall_K::Real)
    area_ratio >= 1 || throw(DomainError(area_ratio, "A/A_t must be ≥ 1"))
    G   = p_c_Pa / c_star_m_s
    h0  = (0.026 / D_t_m^0.2) * (mu_g_Pa_s^0.2 * cp_g_J_kgK / Pr_g^0.6) * G^0.8
    s   = 1.0 + 0.5 * (gamma_c - 1.0) * M^2
    σ   = 1.0 / ((0.5 * T_wall_K / T_c_K * s + 0.5)^0.68 * s^0.12)
    T_aw = T_c_K * (1.0 + Pr_g^(1/3) * 0.5 * (gamma_c - 1.0) * M^2) / s
    (h_g = h0 * area_ratio^(-0.9) * σ, T_aw = T_aw, σ = σ)
end
