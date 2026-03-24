# ============================================================
#  topopt/solve.jl — Boucle principale SIMP + OC (Ferrite)
# ============================================================

"""
    TopOptResult

Résultat d'une optimisation topologique.

# Champs
- `ρ`          : champ de densité final (vecteur, longueur = getncells)
- `ρ_grid`     : vue 3D nx×ny×nz
- `compliance` : historique de la compliance
- `mesh`       : TopOptMesh
- `params`     : SIMPParams
- `converged`  : critère de tolérance atteint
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

# ── API principale ─────────────────────────────────────────────────────────────

"""
    simp_solve(pr, m, ch, f; ρ_init, passive_solid, passive_void) -> TopOptResult

Résout le problème SIMP + OC.

# Arguments
- `pr`  : `SIMPParams`
- `m`   : `TopOptMesh`
- `ch`  : `ConstraintHandler` Ferrite (déjà fermé et mis à jour)
- `f`   : vecteur de charge global (longueur = ndofs(ch.dh))

# Arguments optionnels
- `ρ_init`       : densités initiales (défaut : volfrac uniforme)
- `passive_solid`: indices d'éléments forcés à ρ=1
- `passive_void` : indices d'éléments forcés à ρ≈0

# Exemple (cantilever 3D mécanique)
```julia
m    = TopOptMesh(60, 20, 4)
pr   = SIMPParams(volfrac=0.3, rmin=2.0)
grid = ferrite_grid(m)
dh   = setup_dofhandler(pr, grid)

ch = ConstraintHandler(dh)
add!(ch, Dirichlet(:u, getfacetset(grid, "left"), (x,t) -> zeros(3)))
close!(ch); update!(ch, 0.0)

f = zeros(ndofs(dh))
mid_node = node_id(m, m.nx, m.ny÷2, m.nz÷2)
f[3*mid_node - 1] = -1.0   # force en y

result = simp_solve(pr, m, ch, f)
```
"""
function simp_solve(pr::SIMPParams, m::TopOptMesh,
                    ch::ConstraintHandler, f::Vector{Float64};
                    ρ_init      ::Union{Vector{Float64},Nothing} = nothing,
                    passive_solid::Vector{Int} = Int[],
                    passive_void ::Vector{Int} = Int[])

    dh = ch.dh
    ne = getncells(dh.grid)

    # ── Densités initiales ──────────────────────────────────────────────────
    ρ = ρ_init !== nothing ? copy(ρ_init) : fill(pr.volfrac, ne)
    _apply_passive!(ρ, passive_solid, passive_void)

    ρ_new   = similar(ρ)
    ρ_filt  = similar(ρ)
    dc_filt = similar(ρ)

    # ── Pré-calculs ─────────────────────────────────────────────────────────
    cv         = make_cellvalues(pr)
    K          = allocate_matrix(dh)
    H, Hs      = build_filter(m, pr.rmin)
    compliance_hist = Float64[]

    converged = false
    iter      = 0

    # ── Boucle SIMP + OC ────────────────────────────────────────────────────
    for it in 1:pr.maxiter
        iter = it

        # 1. Assemblage K
        fill!(K.nzval, 0.0)
        assemble_global_K!(K, dh, cv, ρ, pr)

        # 2. Application des CL (Ferrite modifie K et f_bc en place)
        f_bc = copy(f)
        apply!(K, f_bc, ch)

        # 3. Solve K u = f
        ndof_sys = size(K, 1)
        alg = ndof_sys < 20_000 ? LUFactorization() : KrylovJL_GMRES()
        u   = LinearSolve.solve(LinearProblem(K, f_bc), alg).u

        # 4. Compliance
        C = compliance(u, f)
        push!(compliance_hist, C)

        # 5. Sensibilités
        dc = compute_sensitivity(pr, dh, cv, ρ, u)

        # 6. Filtre (densités + sensibilités)
        apply_filter!(ρ_filt, dc_filt, ρ, dc, H, Hs)

        # 7. OC update
        oc_update!(ρ_new, ρ, dc_filt, pr.volfrac)
        _apply_passive!(ρ_new, passive_solid, passive_void)

        # 8. Convergence
        Δ = density_change(ρ_new, ρ)

        pr.verbose && @printf("iter %3d | C = %.4e | vol = %.3f | Δρ = %.4e\n",
                               it, C, sum(ρ_new)/ne, Δ)

        ρ, ρ_new = ρ_new, ρ

        if Δ < pr.tol
            converged = true
            break
        end
    end

    ρ_grid = reshape(ρ, m.nx, m.ny, m.nz)
    TopOptResult(ρ, ρ_grid, compliance_hist, m, pr, converged, iter)
end

# ── Helpers ───────────────────────────────────────────────────────────────────

function _apply_passive!(ρ::Vector{Float64},
                         passive_solid::Vector{Int},
                         passive_void ::Vector{Int})
    for e in passive_solid; ρ[e] = 1.0;        end
    for e in passive_void;  ρ[e] = _OC_RHMIN;  end
end

"""
    cell_centers(m, grid) -> Vector{Vec{3,Float64}}

Centres des éléments dans le même ordre que Ferrite (CellIterator).
"""
function cell_centers(m::TopOptMesh, grid)
    [sum(grid.nodes[n].x for n in cell.nodes) / 8
     for cell in getcells(grid)]
end
