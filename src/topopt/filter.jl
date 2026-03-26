# ============================================================
#  topopt/filter.jl — Filtre spatial de densité + projection Heaviside
# ============================================================
#
#  Pipeline complet (3 étapes) :
#
#    ρ  →[filtre densité]→  ρ̃  →[Heaviside β]→  ρ̄  →[FEM]
#
#  1. Filtre densité   : ρ̃ = H·ρ / Hs  (lissage, anti-damier)
#  2. Projection       : ρ̄ = H_β(ρ̃)   (pousse vers 0/1, β croissant)
#  3. Règle de chaîne  : dC/dρ = dC/dρ̄ · dρ̄/dρ̃ · dρ̃/dρ
#                              = filter_sensitivity!(heaviside_sensitivity!(dc))
#
#  Référence : Wang, Lazarov & Sigmund (2011), Struct. Multidisc. Optim.
# ============================================================

const _η_PROJ = 0.5   # seuil de projection (symétrique : même comportement pour ρ̄ et 1-ρ̄)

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
    filter_density!(ρ_filt, ρ, H, Hs)

Filtre de densité : `ρ̃ = H·ρ / Hs`.
À appeler avant l'assemblage FEM pour obtenir la densité physique.
"""
function filter_density!(ρ_filt::Vector{Float64}, ρ::Vector{Float64},
                         H::SparseMatrixCSC{Float64}, Hs::Vector{Float64})
    mul!(ρ_filt, H, ρ)
    ρ_filt ./= Hs
end

"""
    filter_sensitivity!(dc_filt, dc, H, Hs)

Règle de la chaîne densité : `dc_filt = Hᵀ·(dc / Hs)`.
`dc` doit être dC/dρ̃ (après application de `heaviside_sensitivity!`).
"""
function filter_sensitivity!(dc_filt::Vector{Float64}, dc::Vector{Float64},
                              H::SparseMatrixCSC{Float64}, Hs::Vector{Float64})
    mul!(dc_filt, H', dc ./ Hs)
end

"""
    project_heaviside!(ρ_proj, ρ_filt, β)

Projection de Heaviside lissée (Wang et al. 2011) :

  ρ̄ = (tanh(β·η) + tanh(β·(ρ̃ - η))) / (tanh(β·η) + tanh(β·(1-η)))

avec η = 0.5 (projection symétrique).

- β = 1  : quasi-linéaire, transparent
- β = 8  : projection modérée
- β = 32 : projection forte, ρ̄ ≈ Heaviside(ρ̃ - 0.5)
"""
function project_heaviside!(ρ_proj::Vector{Float64}, ρ_filt::Vector{Float64},
                             β::Float64)
    η     = _η_PROJ
    tη    = tanh(β * η)
    denom = tη + tanh(β * (1.0 - η))
    @inbounds for e in eachindex(ρ_proj)
        ρ_proj[e] = (tη + tanh(β * (ρ_filt[e] - η))) / denom
    end
    ρ_proj
end

"""
    heaviside_sensitivity!(dc, ρ_filt, β)

Multiplie dc (= dC/dρ̄) par dρ̄/dρ̃ en place.
À appeler **avant** `filter_sensitivity!` pour compléter la règle de chaîne.

  dρ̄/dρ̃ = β · (1 - tanh²(β·(ρ̃ - η))) / (tanh(β·η) + tanh(β·(1-η)))
"""
function heaviside_sensitivity!(dc::Vector{Float64}, ρ_filt::Vector{Float64},
                                 β::Float64)
    η     = _η_PROJ
    tη    = tanh(β * η)
    denom = tη + tanh(β * (1.0 - η))
    @inbounds for e in eachindex(dc)
        t      = tanh(β * (ρ_filt[e] - η))
        dc[e] *= β * (1.0 - t^2) / denom
    end
    dc
end
