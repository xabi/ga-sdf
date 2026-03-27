# ============================================================
#  topopt/sensitivity.jl — Sensibilités dC/dρ (via Ferrite)
# ============================================================
#
#  Problème auto-adjoint (mécanique ou thermique) :
#
#    dC/dρₑ = -material_derivative(pr, ρₑ) · uₑᵀ k₀ uₑ
#
#  où k₀ est la matrice élémentaire unitaire (E=1 ou κ=1),
#  identique pour tous les éléments sur grille régulière.
# ============================================================

"""
    compute_sensitivity(pr, dh, cv, ρ, u) -> dc::Vector{Float64}

Calcule les sensibilités dC/dρₑ pour chaque élément via CellIterator Ferrite.

# Arguments
- `pr`  : SIMPParams
- `dh`  : DofHandler Ferrite (fermé)
- `cv`  : CellValues (reinit! appelé en interne)
- `ρ`   : densités élémentaires (longueur = getncells)
- `u`   : vecteur solution global

# Retourne
`dc[e]` = dC/dρₑ < 0
"""
function compute_sensitivity(pr::SIMPParams, dh::DofHandler,
                              cv::CellValues, ρ::Vector{Float64},
                              u::Vector{Float64})
    ne  = getncells(dh.grid)
    dc  = zeros(Float64, ne)

    # Matrice unitaire identique pour tous les éléments (grille régulière)
    # On la calcule sur le premier élément
    first_cell = first(CellIterator(dh))
    Ferrite.reinit!(cv, first_cell)
    ke0 = element_stiffness_unit(cv, pr)

    for (e, cell) in enumerate(CellIterator(dh))
        Ferrite.reinit!(cv, cell)
        dofs = celldofs(cell)
        ue   = u[dofs]
        dc[e] = -material_derivative(pr, ρ[e]) * dot(ue, ke0 * ue)
    end

    dc
end

"""
    compliance(u, f) -> Float64

Compliance globale C = fᵀ u.
"""
compliance(u::Vector{Float64}, f::Vector{Float64}) = dot(u, f)
