# ============================================================
#  topopt/filter.jl — Filtre spatial de densité
# ============================================================
#
#  Le filtre de densité remplace chaque ρₑ par une moyenne
#  pondérée des éléments voisins dans un rayon rmin :
#
#    ρ̃ₑ = Σⱼ Hₑⱼ ρⱼ / Σⱼ Hₑⱼ
#
#  avec  Hₑⱼ = max(0, rmin - ‖cₑ - cⱼ‖)
#
#  La matrice H est creuse et calculée une fois avant la boucle.
#  Les sensibilités sont filtrées par la règle de dérivation en chaîne :
#
#    d̃c/dρₑ = Σⱼ Hⱼₑ · dc[j] / Σₖ Hⱼₖ
#           = Hᵀ (dc / row_sums(H))
# ============================================================

"""
    build_filter(m::TopOptMesh, rmin::Float64) -> (H, Hs)

Précalcule la matrice de filtre H (sparse) et les sommes de lignes Hs.

- `H[e, j]`  = max(0, rmin - ‖cₑ - cⱼ‖)
- `Hs[e]`    = Σⱼ H[e,j]   (normalisation)

Seuls les éléments dans un rayon rmin sont inclus (fenêtre de recherche
≤ ceil(rmin) éléments dans chaque direction).
"""
function build_filter(m::TopOptMesh, rmin::Float64)
    ne    = nelems(m)
    rows  = Int[]
    cols  = Int[]
    vals  = Float64[]

    # rayon en nombre d'éléments (par dimension)
    rx = ceil(Int, rmin - 1)
    ry = ceil(Int, rmin - 1)
    rz = ceil(Int, rmin - 1)

    for ke_e in 1:m.nz, je_e in 1:m.ny, ie_e in 1:m.nx
        e  = elem_index(m, ie_e, je_e, ke_e)
        cx, cy, cz = elem_center(m, ie_e, je_e, ke_e)

        for ke_j in max(1,ke_e-rz):min(m.nz,ke_e+rz),
            je_j in max(1,je_e-ry):min(m.ny,je_e+ry),
            ie_j in max(1,ie_e-rx):min(m.nx,ie_e+rx)

            j  = elem_index(m, ie_j, je_j, ke_j)
            jx, jy, jz = elem_center(m, ie_j, je_j, ke_j)

            dist = sqrt((cx-jx)^2 + (cy-jy)^2 + (cz-jz)^2)
            h    = rmin - dist
            h > 0 || continue

            push!(rows, e)
            push!(cols, j)
            push!(vals, h)
        end
    end

    H  = sparse(rows, cols, vals, ne, ne)
    Hs = vec(sum(H; dims=2))   # somme de chaque ligne

    return H, Hs
end

"""
    apply_filter!(ρ_filt, dc_filt, ρ, dc, H, Hs)

Applique le filtre spatial en place :
- `ρ_filt[e]  = Σⱼ H[e,j] ρ[j] / Hs[e]`
- `dc_filt[e] = Σⱼ H[j,e] dc[j] / Hs[j]`  (transposé pour les sensibilités)
"""
function apply_filter!(ρ_filt::Vector{Float64}, dc_filt::Vector{Float64},
                       ρ::Vector{Float64}, dc::Vector{Float64},
                       H::SparseMatrixCSC{Float64}, Hs::Vector{Float64})
    # Filtrage densité : ρ̃ = H ρ / Hs
    mul!(ρ_filt, H, ρ)
    ρ_filt ./= Hs

    # Filtrage sensibilités : d̃c = Hᵀ (dc / Hs)
    dc_norm = dc ./ Hs
    mul!(dc_filt, H', dc_norm)
end
