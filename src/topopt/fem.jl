# ============================================================
#  topopt/fem.jl — Assemblage FEM hexaédrique
# ============================================================
#
#  Éléments hexaédriques trilinéaires Q1 sur grille régulière.
#  Quadrature de Gauss 2×2×2 (8 points).
#
#  Mécanique : 3 dof/nœud  → ke 24×24, K (3·nnodes)²
#  Thermique  : 1 dof/nœud → ke  8×8,  K    nnodes²
# ============================================================

# ── Coordonnées et poids de Gauss (1D) ────────────────────────────────────────

const _GP  = (-1/√3, +1/√3)   # points
const _GPW = (1.0,    1.0)     # poids

# ── Fonctions de forme ────────────────────────────────────────────────────────

# Coordonnées nodales de référence (isoparamétrique [-1,1]³)
# Ordre : faces basse (k=-1) puis haute (k=+1), sens trigonométrique
const _ξ_nodes = SVector{8,Float64}(-1, 1, 1,-1,-1, 1, 1,-1)
const _η_nodes = SVector{8,Float64}(-1,-1, 1, 1,-1,-1, 1, 1)
const _ζ_nodes = SVector{8,Float64}(-1,-1,-1,-1, 1, 1, 1, 1)

"""
    _shape_deriv(ξ, η, ζ) -> dN (3×8 SMatrix)

Dérivées des fonctions de forme par rapport aux coordonnées de référence (ξ,η,ζ).
Ligne 1 = dN/dξ, ligne 2 = dN/dη, ligne 3 = dN/dζ.
"""
@inline function _shape_deriv(ξ::Float64, η::Float64, ζ::Float64)
    dN = MMatrix{3,8,Float64}(undef)
    for i in 1:8
        xi = _ξ_nodes[i]; ei = _η_nodes[i]; zi = _ζ_nodes[i]
        dN[1,i] = xi*(1+ei*η)*(1+zi*ζ)/8
        dN[2,i] = (1+xi*ξ)*ei*(1+zi*ζ)/8
        dN[3,i] = (1+xi*ξ)*(1+ei*η)*zi/8
    end
    SMatrix{3,8,Float64}(dN)
end

# ── Matrice de rigidité élémentaire — Thermique ───────────────────────────────

"""
    ke_thermal(hx, hy, hz) -> SMatrix{8,8}

Matrice de conductivité élémentaire pour un élément hexaédrique
de taille hx×hy×hz avec κ=1 (scalé ensuite par κ(ρ)).

ke[i,j] = ∫ ∇Nᵢ · ∇Nⱼ dΩ  (quadrature Gauss 2×2×2)
"""
function ke_thermal(hx::Float64, hy::Float64, hz::Float64)
    # Jacobien : J = diag(hx/2, hy/2, hz/2)
    # J⁻¹      = diag(2/hx, 2/hy, 2/hz)
    # det(J)   = hx·hy·hz/8
    inv_J = SVector{3,Float64}(2/hx, 2/hy, 2/hz)
    detJ  = hx * hy * hz / 8

    ke = MMatrix{8,8,Float64}(zeros(8,8))

    for kz in 1:2, ky in 1:2, kx in 1:2
        ξ, η, ζ = _GP[kx], _GP[ky], _GP[kz]
        w = _GPW[kx] * _GPW[ky] * _GPW[kz]

        dN_ref = _shape_deriv(ξ, η, ζ)   # 3×8

        # Passer en coordonnées physiques : dN/dx = J⁻¹ · dN/dξ (diagonal)
        # dN_phys[α,i] = inv_J[α] * dN_ref[α,i]
        for i in 1:8, j in 1:8
            dot_ij = 0.0
            for α in 1:3
                dot_ij += inv_J[α] * dN_ref[α,i] * inv_J[α] * dN_ref[α,j]
            end
            ke[i,j] += w * dot_ij * detJ
        end
    end

    SMatrix{8,8,Float64}(ke)
end

# ── Tenseur d'élasticité (notation Voigt, 6×6) ────────────────────────────────

"""
    elasticity_tensor(E, ν) -> SMatrix{6,6}

Tenseur d'élasticité isotrope en notation Voigt :
  σ = C ε,   σ = [σxx,σyy,σzz,σxy,σyz,σxz]
"""
function elasticity_tensor(E::Float64, ν::Float64)
    λ = E * ν / ((1+ν)*(1-2ν))
    μ = E / (2*(1+ν))
    d = λ + 2μ
    SMatrix{6,6,Float64}(
        d,  λ,  λ,  0,  0,  0,
        λ,  d,  λ,  0,  0,  0,
        λ,  λ,  d,  0,  0,  0,
        0,  0,  0,  μ,  0,  0,
        0,  0,  0,  0,  μ,  0,
        0,  0,  0,  0,  0,  μ,
    )
end

# ── Matrice B mécanique (6×24) ────────────────────────────────────────────────

"""
    _B_mechanical(dN_phys) -> SMatrix{6,24}

Matrice déformation–déplacement B pour 8 nœuds × 3 dof.
dN_phys : 3×8 (dérivées physiques des fonctions de forme).

Pour le nœud i, les colonnes 3i-2, 3i-1, 3i correspondent à (ux,uy,uz).
"""
function _B_mechanical(dN_phys::SMatrix{3,8,Float64})
    B = MMatrix{6,24,Float64}(zeros(6,24))
    for i in 1:8
        c = 3*(i-1)
        dNx = dN_phys[1,i]
        dNy = dN_phys[2,i]
        dNz = dN_phys[3,i]
        # εxx = dux/dx
        B[1, c+1] = dNx
        # εyy = duy/dy
        B[2, c+2] = dNy
        # εzz = duz/dz
        B[3, c+3] = dNz
        # γxy = dux/dy + duy/dx
        B[4, c+1] = dNy;  B[4, c+2] = dNx
        # γyz = duy/dz + duz/dy
        B[5, c+2] = dNz;  B[5, c+3] = dNy
        # γxz = dux/dz + duz/dx
        B[6, c+1] = dNz;  B[6, c+3] = dNx
    end
    SMatrix{6,24,Float64}(B)
end

# ── Matrice de rigidité élémentaire — Mécanique ───────────────────────────────

"""
    ke_mechanical(hx, hy, hz, E, ν) -> SMatrix{24,24}

Matrice de rigidité élémentaire 24×24 pour un hexaèdre hx×hy×hz.

ke = ∫ Bᵀ C B dΩ  (quadrature Gauss 2×2×2)
"""
function ke_mechanical(hx::Float64, hy::Float64, hz::Float64,
                       E::Float64 = 1.0, ν::Float64 = 0.3)
    inv_J = SVector{3,Float64}(2/hx, 2/hy, 2/hz)
    detJ  = hx * hy * hz / 8
    C     = elasticity_tensor(E, ν)

    ke = MMatrix{24,24,Float64}(zeros(24,24))

    for kz in 1:2, ky in 1:2, kx in 1:2
        ξ, η, ζ = _GP[kx], _GP[ky], _GP[kz]
        w = _GPW[kx] * _GPW[ky] * _GPW[kz]

        dN_ref = _shape_deriv(ξ, η, ζ)  # 3×8

        # Dérivées physiques
        dN_phys_m = MMatrix{3,8,Float64}(undef)
        for i in 1:8, α in 1:3
            dN_phys_m[α,i] = inv_J[α] * dN_ref[α,i]
        end
        dN_phys = SMatrix{3,8,Float64}(dN_phys_m)

        B  = _B_mechanical(dN_phys)         # 6×24
        CB = C * B                           # 6×24
        ke .+= (w * detJ) .* (B' * CB)      # 24×24
    end

    SMatrix{24,24,Float64}(ke)
end

# ── Matrice de rigidité pour un seul type de physique ─────────────────────────

"""
    ke_unit(pr::SIMPParams, m::TopOptMesh) -> Matrix

Matrice de rigidité élémentaire avec E=1 (ou κ=1), à multiplier par ρ^p.
Retourne une matrice 24×24 (mécanique) ou 8×8 (thermique).
"""
function ke_unit(pr::SIMPParams, m::TopOptMesh)
    if pr.physics === :mechanical
        Matrix{Float64}(ke_mechanical(m.hx, m.hy, m.hz, 1.0, pr.ν))
    else
        Matrix{Float64}(ke_thermal(m.hx, m.hy, m.hz))
    end
end

# ── Assemblage global ─────────────────────────────────────────────────────────

"""
    assemble_K(pr, m, ρ, ke0) -> (K_sparse, dof_per_node)

Assemble la matrice de rigidité globale K en fonction du champ de densité ρ.

- `ρ[e]`  : densité de l'élément e (vecteur de longueur nelems)
- `ke0`   : matrice élémentaire unitaire (E=1 ou κ=1)

Retourne :
- `K`           : matrice sparse (ndof × ndof)
- `dof_per_node`: 3 (mécanique) ou 1 (thermique)
"""
function assemble_K(pr::SIMPParams, m::TopOptMesh,
                    ρ::Vector{Float64}, ke0::Matrix{Float64})
    dpn   = pr.physics === :mechanical ? 3 : 1   # dof par nœud
    ndof  = dpn * nnodes(m)
    edof  = dpn * 8                               # dof par élément

    rows = Int[]
    cols = Int[]
    vals = Float64[]

    for ke_idx in 1:m.nz, je_idx in 1:m.ny, ie_idx in 1:m.nx
        e      = elem_index(m, ie_idx, je_idx, ke_idx)
        ρe     = material_property(pr, ρ[e])
        nodes  = elem_nodes(m, ie_idx, je_idx, ke_idx)  # SVector{8}

        # Indices globaux des dof de cet élément
        dofs = MVector{24,Int}(undef)
        if dpn == 3
            for i in 1:8
                n = nodes[i]
                dofs[3i-2] = 3n-2
                dofs[3i-1] = 3n-1
                dofs[3i  ] = 3n
            end
        else
            for i in 1:8
                dofs[i] = nodes[i]
            end
        end

        # Contribution ρe · ke0
        for j in 1:edof, i in 1:edof
            push!(rows, dofs[i])
            push!(cols, dofs[j])
            push!(vals, ρe * ke0[i,j])
        end
    end

    K = sparse(rows, cols, vals, ndof, ndof)
    return K, dpn
end

# ── Application des conditions aux limites de Dirichlet ───────────────────────

"""
    apply_dirichlet!(K, f, fixed_dofs, values)

Modifie K et f en place pour imposer u[fixed_dofs[i]] = values[i]
par la méthode de pénalisation (remplacement ligne/colonne).

Utilise la méthode "zeroing + diagonal" pour garder K symétrique.
"""
function apply_dirichlet!(K::SparseMatrixCSC{Float64}, f::Vector{Float64},
                          fixed_dofs::Vector{Int},
                          values::Vector{Float64} = zeros(length(fixed_dofs)))
    for (i, dof) in enumerate(fixed_dofs)
        # Zéroter la ligne et la colonne
        col_range = K.colptr[dof]:K.colptr[dof+1]-1
        for idx in col_range
            row = K.rowval[idx]
            row == dof && continue
            f[row] -= K.nzval[idx] * values[i]
            K.nzval[idx] = 0.0
        end
        # Zéroter la ligne (parcours par colonnes — coûteux sur CSC)
        # On utilise la symétrie : K est symétrique → déjà géré ci-dessus
        # pour la ligne, on remet à zéro les entrées hors-diagonale
        for col in 1:size(K,2)
            if col != dof
                # chercher l'entrée (dof, col)
                for idx in K.colptr[col]:K.colptr[col+1]-1
                    if K.rowval[idx] == dof
                        K.nzval[idx] = 0.0
                        break
                    end
                end
            end
        end
        # Remettre 1 sur la diagonale et la valeur dans f
        for idx in K.colptr[dof]:K.colptr[dof+1]-1
            if K.rowval[idx] == dof
                K.nzval[idx] = 1.0
            end
        end
        f[dof] = values[i]
    end
end
