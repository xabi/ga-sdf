# ============================================================
#  topopt/filter.jl — Filtre spatial de densité
# ============================================================
#
#    ρ̃ₑ = Σⱼ Hₑⱼ ρⱼ / Σⱼ Hₑⱼ,  Hₑⱼ = max(0, rmin - ‖cₑ - cⱼ‖)
#
#  H est calculée une fois avant la boucle. Les sensibilités sont
#  filtrées par la règle de dérivation en chaîne (transposée de H).
# ============================================================

"""
    build_filter(m::TopOptMesh, rmin::Float64) -> (H, Hs)

Précalcule la matrice de filtre H (sparse, ne×ne) et les sommes Hs.

Les centres des éléments sont calculés analytiquement depuis `m`
en supposant l'ordre lexicographique de Ferrite (ix fastest).
"""
function build_filter(m::TopOptMesh, rmin::Float64)
    ne   = nelems(m)
    rows = Int[]
    cols = Int[]
    vals = Float64[]

    # Rayon de recherche en nombre d'éléments
    rx = ceil(Int, rmin)
    ry = ceil(Int, rmin)
    rz = ceil(Int, rmin)

    # Centre de l'élément d'index linéaire e (ordre Ferrite = ix fastest)
    center = function(e::Int)
        e1 = e - 1
        ix = e1 % m.nx
        iy = (e1 ÷ m.nx) % m.ny
        iz = e1 ÷ (m.nx * m.ny)
        ((ix + 0.5) * m.hx, (iy + 0.5) * m.hy, (iz + 0.5) * m.hz)
    end

    for e in 1:ne
        cx, cy, cz = center(e)

        e1 = e - 1
        ie = e1 % m.nx
        je = (e1 ÷ m.nx) % m.ny
        ke = e1 ÷ (m.nx * m.ny)

        for kj in max(0,ke-rz):min(m.nz-1,ke+rz),
            jj in max(0,je-ry):min(m.ny-1,je+ry),
            ij in max(0,ie-rx):min(m.nx-1,ie+rx)

            j  = ij + m.nx*jj + m.nx*m.ny*kj + 1
            jx, jy, jz = center(j)

            dist = sqrt((cx-jx)^2 + (cy-jy)^2 + (cz-jz)^2)
            h    = rmin - dist
            h > 0 || continue

            push!(rows, e)
            push!(cols, j)
            push!(vals, h)
        end
    end

    H  = sparse(rows, cols, vals, ne, ne)
    Hs = vec(sum(H; dims=2))
    return H, Hs
end

"""
    apply_filter!(ρ_filt, dc_filt, ρ, dc, H, Hs)

Applique le filtre :
- `ρ_filt  = H ρ / Hs`
- `dc_filt = Hᵀ (dc / Hs)`  (transposé pour les sensibilités)
"""
function apply_filter!(ρ_filt::Vector{Float64}, dc_filt::Vector{Float64},
                       ρ::Vector{Float64}, dc::Vector{Float64},
                       H::SparseMatrixCSC{Float64}, Hs::Vector{Float64})
    mul!(ρ_filt, H, ρ)
    ρ_filt ./= Hs

    dc_norm = dc ./ Hs
    mul!(dc_filt, H', dc_norm)
end
