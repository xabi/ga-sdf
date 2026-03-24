# ============================================================
#  topopt/sensitivity.jl — Sensibilités dC/dρ
# ============================================================
#
#  Pour un problème auto-adjoint (mécanique ou thermique) :
#
#    C  = uᵀ K u  =  fᵀ u
#    dC/dρₑ = -uₑᵀ dKₑ/dρₑ uₑ
#           = -p · ρₑ^(p-1) · (E0-Emin) · uₑᵀ ke0 uₑ     [mécanique]
#           = -p · ρₑ^(p-1) · (κ0-κmin) · uₑᵀ ke0 uₑ     [thermique]
#
#  Le facteur de matériau est absorbé dans `material_derivative`,
#  donc :  dC/dρₑ = -material_derivative(pr, ρₑ) · uₑᵀ ke0 uₑ
# ============================================================

"""
    compute_sensitivity(pr, m, ρ, u, ke0) -> dc::Vector{Float64}

Calcule les sensibilités dC/dρₑ pour chaque élément.

# Arguments
- `pr`  : SIMPParams
- `m`   : TopOptMesh
- `ρ`   : densités élémentaires (longueur nelems)
- `u`   : vecteur solution global (déplacements ou températures)
- `ke0` : matrice élémentaire unitaire (E=1 ou κ=1)

# Retourne
- `dc[e]` = dC/dρₑ < 0  (la compliance diminue quand on ajoute de la matière)
"""
function compute_sensitivity(pr::SIMPParams, m::TopOptMesh,
                             ρ::Vector{Float64}, u::Vector{Float64},
                             ke0::Matrix{Float64})
    ne   = nelems(m)
    dpn  = pr.physics === :mechanical ? 3 : 1
    edof = dpn * 8
    dc   = zeros(Float64, ne)

    for ke_idx in 1:m.nz, je_idx in 1:m.ny, ie_idx in 1:m.nx
        e     = elem_index(m, ie_idx, je_idx, ke_idx)
        nodes = elem_nodes(m, ie_idx, je_idx, ke_idx)

        # Extraire les dof locaux ue
        ue = MVector{24,Float64}(undef)
        if dpn == 3
            for i in 1:8
                n = nodes[i]
                ue[3i-2] = u[3n-2]
                ue[3i-1] = u[3n-1]
                ue[3i  ] = u[3n  ]
            end
        else
            for i in 1:8
                ue[i] = u[nodes[i]]
            end
        end

        # uₑᵀ ke0 uₑ  (scalaire)
        ue_v  = SVector{24,Float64}(ue)
        uke   = ke0 * Vector(ue_v[1:edof])
        inner = dot(ue_v[1:edof], uke)

        dc[e] = -material_derivative(pr, ρ[e]) * inner
    end

    dc
end

"""
    compliance(u, f) -> Float64

Compliance globale C = fᵀ u.
"""
compliance(u::Vector{Float64}, f::Vector{Float64}) = dot(u, f)
