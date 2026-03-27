# ============================================================
#  topopt/fem.jl — Assemblage FEM avec Ferrite.jl
# ============================================================
#
#  Éléments Q1 hexaédriques, quadrature Gauss 2×2×2.
#
#  Mécanique : interpolation vectorielle Q1³
#    - shape_symmetric_gradient → tenseur de déformation ε (SymmetricTensor{2,3})
#    - loi de Hooke : σ = 2μ·ε + λ·tr(ε)·I
#    - ke[i,j] = ∫ (2μ·εᵢ⊡εⱼ + λ·tr(εᵢ)·tr(εⱼ)) dΩ
#
#  Thermique : interpolation scalaire Q1
#    - shape_gradient → ∇Nᵢ ∈ ℝ³
#    - ke[i,j] = ∫ κ · ∇Nᵢ·∇Nⱼ dΩ
# ============================================================

# ── CellValues selon la physique ──────────────────────────────────────────────

"""
    make_cellvalues(pr::SIMPParams) -> CellValues

Crée les CellValues Ferrite adaptés à la physique (mécanique ou thermique).
Quadrature de Gauss d'ordre 2 (2×2×2 = 8 points).
"""
function make_cellvalues(pr::SIMPParams)
    qr = QuadratureRule{RefHexahedron}(2)
    if pr.physics === :mechanical
        ip = Lagrange{RefHexahedron, 1}()^3
    else
        ip = Lagrange{RefHexahedron, 1}()
    end
    CellValues(qr, ip)
end

# ── Matrice de rigidité élémentaire ───────────────────────────────────────────

"""
    element_stiffness_thermal(cv, κe) -> Matrix

ke[i,j] = ∫ κe · ∇Nᵢ · ∇Nⱼ dΩ  (thermique scalaire)
"""
function element_stiffness_thermal(cv::CellValues, κe::Float64)
    n  = getnbasefunctions(cv)
    ke = zeros(n, n)
    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)
        for i in 1:n
            ∇Ni = shape_gradient(cv, qp, i)
            for j in 1:n
                ∇Nj = shape_gradient(cv, qp, j)
                ke[i,j] += κe * (∇Ni ⋅ ∇Nj) * dΩ
            end
        end
    end
    ke
end

"""
    element_stiffness_mechanical(cv, Ee, ν) -> Matrix

ke[i,j] = ∫ (2μ·εᵢ⊡εⱼ + λ·tr(εᵢ)·tr(εⱼ)) dΩ  (élasticité isotrope)

εᵢ = sym(∇Nᵢ) — tenseur de déformation symétrique (Ferrite / Tensors.jl).
"""
function element_stiffness_mechanical(cv::CellValues, Ee::Float64, ν::Float64)
    λ  = Ee * ν / ((1 + ν) * (1 - 2ν))
    μ  = Ee / (2 * (1 + ν))
    n  = getnbasefunctions(cv)
    ke = zeros(n, n)
    for qp in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, qp)
        for i in 1:n
            εi = shape_symmetric_gradient(cv, qp, i)
            for j in 1:n
                εj = shape_symmetric_gradient(cv, qp, j)
                ke[i,j] += (2μ * (εi ⊡ εj) + λ * tr(εi) * tr(εj)) * dΩ
            end
        end
    end
    ke
end

"""
    element_stiffness(cv, ρe, pr) -> Matrix

Matrice de rigidité élémentaire avec propriété matériau pénalisée E(ρe) ou κ(ρe).
"""
function element_stiffness(cv::CellValues, ρe::Float64, pr::SIMPParams)
    me = material_property(pr, ρe)
    if pr.physics === :mechanical
        element_stiffness_mechanical(cv, me, pr.ν)
    else
        element_stiffness_thermal(cv, me)
    end
end

"""
    element_stiffness_unit(cv, pr) -> Matrix

Matrice de rigidité élémentaire avec E=1 (ou κ=1).
Calculée une seule fois et réutilisée dans la boucle de sensibilité.
"""
function element_stiffness_unit(cv::CellValues, pr::SIMPParams)
    if pr.physics === :mechanical
        element_stiffness_mechanical(cv, 1.0, pr.ν)
    else
        element_stiffness_thermal(cv, 1.0)
    end
end

# ── Assemblage global ─────────────────────────────────────────────────────────

"""
    assemble_global_K!(K, dh, cv, ρ, pr)

Assemble la matrice de rigidité globale K (modifié en place).

`K` doit être pré-alloué via `allocate_matrix(dh)`.
"""
function assemble_global_K!(K::SparseMatrixCSC, dh::DofHandler,
                             cv::CellValues, ρ::Vector{Float64},
                             pr::SIMPParams)
    assembler = start_assemble(K)
    for (e, cell) in enumerate(CellIterator(dh))
        Ferrite.reinit!(cv, cell)
        ke = element_stiffness(cv, ρ[e], pr)
        Ferrite.assemble!(assembler, celldofs(cell), ke)
    end
end
