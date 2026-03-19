# ============================================================
#  curved_duct.jl — Curved duct and helical coil correlations
#
#  Dean flow: secondary vortices in a pipe bent into a curve
#  enhance both heat transfer and pressure drop.
#
#  Reference: Seban & McLaughlin (1963) for both Nu and f.
# ============================================================

# ─────────────────────────────────────────────────────────────
# GEOMETRY
# ─────────────────────────────────────────────────────────────

"""
    curvature_ratio(D_i, D_coil) → κ [-]

Curvature ratio for a pipe of inner diameter `D_i` coiled into a
helix of centreline diameter `D_coil`.

    κ = D_i / D_coil

Both in the same units (m or mm).
"""
curvature_ratio(D_i, D_coil) = D_i / D_coil

# ─────────────────────────────────────────────────────────────
# DIMENSIONLESS NUMBERS
# ─────────────────────────────────────────────────────────────

"""
    dean_number(Re, κ) → De [-]

Dean number: secondary-flow intensity in a curved pipe.

    De = Re · √κ

Onset of significant Dean vortices: De ≳ 11.6.
"""
dean_number(Re, κ) = Re * sqrt(κ)

# ─────────────────────────────────────────────────────────────
# SEBAN-McLAUGHLIN ENHANCEMENT FACTORS
# ─────────────────────────────────────────────────────────────

"""
    coil_nusselt_factor(κ) → η_Nu [-]

Nusselt number enhancement in a helical coil relative to a straight pipe.
Seban-McLaughlin (1963) correlation:

    η_Nu = 1 + 3.5 κ

Valid for De ∈ [11.6, 2000] and Re·Pr·(D_i/D_coil) > 1.
"""
coil_nusselt_factor(κ) = 1.0 + 3.5 * κ

"""
    coil_friction_factor(κ) → η_f [-]

Friction factor enhancement in a helical coil.
Seban-McLaughlin (1963):

    η_f = 1 + 3.5 √κ
"""
coil_friction_factor(κ) = 1.0 + 3.5 * sqrt(κ)

# ─────────────────────────────────────────────────────────────
# COMBINED COIL HEAT TRANSFER
# ─────────────────────────────────────────────────────────────

"""
    coil_heat_transfer(Re, Pr, k, D_i, D_coil) → (h_coil, f_coil)

Seban-McLaughlin coil correlations: Dittus-Boelter baseline
enhanced by curvature factors.

Returns `(h_coil [W/(m²·K)], f_coil [-])`.

    h, f = coil_heat_transfer(Re, f.Pr, f.k, D_i, D_coil)
"""
function coil_heat_transfer(Re, Pr, k, D_i, D_coil)
    κ    = curvature_ratio(D_i, D_coil)
    η_Nu = coil_nusselt_factor(κ)
    η_f  = coil_friction_factor(κ)
    h_straight = 0.023 * Re^0.8 * Pr^0.4 * k / D_i   # Dittus-Boelter
    f_straight = 0.316 * Re^(-0.25)                    # Blasius
    (h = h_straight * η_Nu,
     f = f_straight * η_f,
     κ = κ,
     De = dean_number(Re, κ),
     η_Nu = η_Nu,
     η_f  = η_f)
end

"""
    coil_length_from_constraints(Q_W, dp_max_Pa, Re, f_coil, h_coil,
                                  D_i, D_coil, ρ, v, dT_lm) → (L_Q, L_dp)

Required tube length from heat duty constraint `L_Q` and pressure-drop
limit `L_dp`. The design length is `max(L_Q, L_dp)`.
"""
function coil_length_from_constraints(Q_W, dp_max_Pa, f_coil, h_coil,
                                       D_i, D_coil, ρ, v, dT_lm)
    A_req  = Q_W / (h_coil * dT_lm)          # required heat transfer area [m²]
    L_Q    = A_req / (π * D_i)               # from heat duty [m]
    Δp_pm  = f_coil * (ρ * v^2 / 2) / D_i   # pressure drop per meter [Pa/m]
    L_dp   = dp_max_Pa / Δp_pm               # from ΔP budget [m]
    (L_Q=L_Q, L_dp=L_dp, Δp_per_m=Δp_pm)
end
