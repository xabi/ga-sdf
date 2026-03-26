# ============================================================
#  topopt/params.jl — SIMP optimization parameters
# ============================================================

"""
    SIMPParams

Paramètres pour l'optimisation topologique SIMP + OC.

# Champs
- `physics`  : `:mechanical` ou `:thermal`
- `E0`       : Module de Young du solide [Pa] (ou adimensionnel)
- `Emin`     : Module de Young du vide (évite la singularité)
- `ν`        : Coefficient de Poisson
- `κ0`       : Conductivité thermique du solide [W/(m·K)]
- `κmin`     : Conductivité du vide
- `p`        : Exposant de pénalisation SIMP (typiquement 3)
- `volfrac`  : Fraction volumique cible ∈ (0,1]
- `rmin`     : Rayon du filtre spatial [en unités d'éléments]
- `maxiter`  : Nombre maximum d'itérations OC
- `tol`      : Tolérance convergence (variation max de densité)
- `verbose`  : Affiche la progression si `true`
"""
Base.@kwdef struct SIMPParams
    physics  ::Symbol  = :mechanical
    # Mécanique
    E0       ::Float64 = 1.0
    Emin     ::Float64 = 1e-9
    ν        ::Float64 = 0.3
    # Thermique
    κ0       ::Float64 = 1.0
    κmin     ::Float64 = 1e-9
    # SIMP
    p        ::Float64 = 3.0
    volfrac  ::Float64 = 0.4
    # Filtre
    rmin     ::Float64 = 1.5
    # Projection Heaviside (β=1 : désactivée, β=32 : forte)
    β        ::Float64 = 32.0
    # OC
    maxiter  ::Int     = 100
    tol      ::Float64 = 1e-3
    verbose  ::Bool    = true
end

"""
    material_property(pr::SIMPParams, ρ) -> Float64

Propriété matériau pénalisée : E(ρ) ou κ(ρ) selon la physique.
"""
function material_property(pr::SIMPParams, ρ::Float64)
    if pr.physics === :mechanical
        return pr.Emin + (pr.E0 - pr.Emin) * ρ^pr.p
    else
        return pr.κmin + (pr.κ0 - pr.κmin) * ρ^pr.p
    end
end

"""
    material_derivative(pr::SIMPParams, ρ) -> Float64

Dérivée dE/dρ (ou dκ/dρ) — utilisée pour les sensibilités.
"""
function material_derivative(pr::SIMPParams, ρ::Float64)
    if pr.physics === :mechanical
        return pr.p * (pr.E0 - pr.Emin) * ρ^(pr.p - 1)
    else
        return pr.p * (pr.κ0 - pr.κmin) * ρ^(pr.p - 1)
    end
end
