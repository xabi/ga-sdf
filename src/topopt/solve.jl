# ============================================================
#  topopt/solve.jl — Boucle principale SIMP + OC
# ============================================================

"""
    TopOptResult

Résultat d'une optimisation topologique.

# Champs
- `ρ`          : champ de densité final (vecteur, longueur nelems)
- `ρ_grid`     : champ 3D nx×ny×nz (même données, vue matricielle)
- `compliance` : historique de la compliance à chaque itération
- `mesh`       : maillage utilisé
- `params`     : paramètres SIMP
- `converged`  : `true` si le critère de tolérance a été atteint
- `iter`       : nombre d'itérations effectuées
"""
struct TopOptResult
    ρ          ::Vector{Float64}
    ρ_grid     ::Array{Float64,3}
    compliance ::Vector{Float64}
    mesh       ::TopOptMesh
    params     ::SIMPParams
    converged  ::Bool
    iter       ::Int
end

"""
    simp_solve(pr, m, fixed_dofs, load_dofs, load_values;
               ρ_init, passive_solid, passive_void) -> TopOptResult

Résout le problème d'optimisation topologique SIMP + OC.

# Arguments obligatoires
- `pr`           : `SIMPParams`
- `m`            : `TopOptMesh`
- `fixed_dofs`   : indices des dof bloqués (conditions de Dirichlet homogènes)
- `load_dofs`    : indices des dof chargés
- `load_values`  : valeurs des charges correspondantes

# Arguments optionnels
- `ρ_init`       : densités initiales (défaut : volfrac uniforme)
- `passive_solid`: indices d'éléments forcés à ρ=1  (optionnel)
- `passive_void` : indices d'éléments forcés à ρ=0  (optionnel)
"""
function simp_solve(pr::SIMPParams, m::TopOptMesh,
                    fixed_dofs::Vector{Int},
                    load_dofs::Vector{Int},
                    load_values::Vector{Float64};
                    ρ_init::Union{Vector{Float64},Nothing} = nothing,
                    passive_solid::Vector{Int} = Int[],
                    passive_void ::Vector{Int} = Int[])

    ne  = nelems(m)
    dpn = pr.physics === :mechanical ? 3 : 1
    ndof = dpn * nnodes(m)

    # ── Densités initiales ─────────────────────────────────────────────────────
    ρ = ρ_init !== nothing ? copy(ρ_init) : fill(pr.volfrac, ne)
    _apply_passive!(ρ, passive_solid, passive_void)

    ρ_new   = similar(ρ)
    ρ_filt  = similar(ρ)
    dc_filt = similar(ρ)

    # ── Pré-calculs (faits une seule fois) ────────────────────────────────────
    ke0        = ke_unit(pr, m)
    H, Hs      = build_filter(m, pr.rmin)
    compliance_hist = Float64[]

    # ── Vecteur de charge global ───────────────────────────────────────────────
    f = zeros(Float64, ndof)
    for (d, v) in zip(load_dofs, load_values)
        f[d] += v
    end

    converged = false
    iter      = 0

    # ── Boucle SIMP + OC ──────────────────────────────────────────────────────
    for it in 1:pr.maxiter
        iter = it

        # 1. Assemblage K
        K, _ = assemble_K(pr, m, ρ, ke0)

        # 2. Conditions aux limites
        f_bc = copy(f)
        apply_dirichlet!(K, f_bc, fixed_dofs)

        # 3. Solve K u = f
        ndof_sys = size(K, 1)
        alg = ndof_sys < 20_000 ? LUFactorization() : KrylovJL_GMRES()
        u   = LinearSolve.solve(LinearProblem(K, f_bc), alg).u

        # 4. Compliance
        C = compliance(u, f)
        push!(compliance_hist, C)

        # 5. Sensibilités
        dc = compute_sensitivity(pr, m, ρ, u, ke0)

        # 6. Filtre
        apply_filter!(ρ_filt, dc_filt, ρ, dc, H, Hs)

        # 7. OC update
        oc_update!(ρ_new, ρ, dc_filt, pr.volfrac)
        _apply_passive!(ρ_new, passive_solid, passive_void)

        # 8. Convergence
        Δ = density_change(ρ_new, ρ)

        pr.verbose && @printf("iter %3d | C = %.4e | vol = %.3f | Δρ = %.4e\n",
                               it, C, sum(ρ_new)/ne, Δ)

        ρ, ρ_new = ρ_new, ρ   # swap sans allocation

        if Δ < pr.tol
            converged = true
            break
        end
    end

    # Reshape en 3D
    ρ_grid = reshape(ρ, m.nx, m.ny, m.nz)

    TopOptResult(ρ, ρ_grid, compliance_hist, m, pr, converged, iter)
end

# ── Helpers ───────────────────────────────────────────────────────────────────

function _apply_passive!(ρ::Vector{Float64},
                         passive_solid::Vector{Int},
                         passive_void ::Vector{Int})
    for e in passive_solid; ρ[e] = 1.0; end
    for e in passive_void;  ρ[e] = _OC_RHMIN; end
end

# ── Helpers de définition des conditions aux limites ─────────────────────────

"""
    face_dofs(m, face, dpn) -> Vector{Int}

Retourne tous les dof d'une face du domaine.
`face` ∈ `:x0`, `:x1`, `:y0`, `:y1`, `:z0`, `:z1`.
`dpn` = dof par nœud (1 ou 3).
"""
function face_dofs(m::TopOptMesh, face::Symbol, dpn::Int)
    dofs = Int[]
    for k in 0:m.nz, j in 0:m.ny, i in 0:m.nx
        on_face = (face === :x0 && i == 0) || (face === :x1 && i == m.nx) ||
                  (face === :y0 && j == 0) || (face === :y1 && j == m.ny) ||
                  (face === :z0 && k == 0) || (face === :z1 && k == m.nz)
        on_face || continue
        n = node_id(m, i, j, k)
        for d in 1:dpn
            push!(dofs, dpn*(n-1) + d)
        end
    end
    dofs
end

"""
    node_dofs(m, i, j, k, dpn; components) -> Vector{Int}

Dof d'un nœud (i,j,k) en base 0. `components` : sous-ensemble de directions (défaut : toutes).
"""
function node_dofs(m::TopOptMesh, i::Int, j::Int, k::Int, dpn::Int;
                   components::Vector{Int} = collect(1:dpn))
    n = node_id(m, i, j, k)
    [dpn*(n-1) + d for d in components]
end
