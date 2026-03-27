# ============================================================
#  topopt/oc.jl — Mise à jour par critères d'optimalité (OC)
# ============================================================
#
#  Schéma de mise à jour OC classique (Bendsøe & Sigmund 2003) :
#
#    ρ_new[e] = clamp(ρ[e] · (-dc[e] / (λ · dV[e]))^η, ρ_min, 1)
#
#  où dV[e] = 1 (fraction de volume uniforme, grille régulière)
#  et λ est le multiplicateur de Lagrange trouvé par bisection
#  pour satisfaire la contrainte volumique.
#
#  Le damping η = 0.5 est standard.
# ============================================================

const _OC_ETA   = 0.5    # exposant de mise à jour (damping)
const _OC_MOVE  = 0.2    # variation max par itération
const _OC_RHMIN = 1e-3   # densité minimale

"""
    oc_update!(ρ_new, ρ, dc, volfrac) -> ρ_new

Mise à jour OC par bisection sur le multiplicateur de Lagrange.

# Arguments
- `ρ_new`    : buffer de sortie (modifié en place)
- `ρ`        : densités courantes
- `dc`       : sensibilités filtrées dC/dρ
- `volfrac`  : fraction volumique cible

# Retourne
`ρ_new` mis à jour (pointe vers le même buffer).
"""
function oc_update!(ρ_new::Vector{Float64}, ρ::Vector{Float64},
                    dc::Vector{Float64}, volfrac::Float64;
                    move::Float64 = _OC_MOVE)
    ne = length(ρ)

    # Bisection sur λ ∈ [l1, l2]
    l1, l2 = 0.0, 1e9

    while (l2 - l1) / (l1 + l2 + eps()) > 1e-6
        lmid = 0.5 * (l1 + l2)

        @inbounds for e in 1:ne
            # B_e = ρ[e] · (-dc[e] / lmid)^η
            ratio = -dc[e] / lmid
            ratio = max(ratio, 0.0)   # dc < 0 en général, ratio > 0
            Be    = ρ[e] * ratio^_OC_ETA

            # Clamp dans [ρ_min, 1] et [ρ-move, ρ+move]
            ρ_new[e] = clamp(Be,
                             max(_OC_RHMIN, ρ[e] - move),
                             min(1.0,       ρ[e] + move))
        end

        # Contrainte volumique : Σρ_new ≤ volfrac·ne ?
        if sum(ρ_new) - volfrac * ne > 0
            l1 = lmid
        else
            l2 = lmid
        end
    end

    ρ_new
end

"""
    density_change(ρ_new, ρ) -> Float64

Variation max de densité entre deux itérations (critère de convergence).
"""
density_change(ρ_new::Vector{Float64}, ρ::Vector{Float64}) =
    maximum(abs.(ρ_new .- ρ))
