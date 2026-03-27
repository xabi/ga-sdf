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
_simp_with_p(pr::SIMPParams, p::Float64) = SIMPParams(
    physics=pr.physics, E0=pr.E0, Emin=pr.Emin, ν=pr.ν,
    κ0=pr.κ0, κmin=pr.κmin,
    p=p, volfrac=pr.volfrac, rmin=pr.rmin,
    β=pr.β, maxiter=pr.maxiter, tol=pr.tol, verbose=pr.verbose)

function simp_solve(pr::SIMPParams, m::TopOptMesh,
                    ch::ConstraintHandler, f::Vector{Float64};
                    ρ_init        ::Union{Vector{Float64},Nothing} = nothing,
                    passive_solid ::Vector{Int} = Int[],
                    passive_void  ::Vector{Int} = Int[],
                    continuation  ::Bool        = true)

    dh = ch.dh
    ne = getncells(dh.grid)

    # ── Densités initiales ──────────────────────────────────────────────────
    ρ = ρ_init !== nothing ? copy(ρ_init) : fill(pr.volfrac, ne)
    _apply_passive!(ρ, passive_solid, passive_void)

    ρ_new   = similar(ρ)
    ρ_filt  = similar(ρ)
    dc_filt = similar(ρ)

    # ── Pré-calculs ─────────────────────────────────────────────────────────
    K          = allocate_matrix(dh)
    fc         = build_filter(m, pr.rmin)
    compliance_hist = Float64[]
    linsolve   = nothing   # cache LinearSolve — réinitialisé à chaque phase
    Pl_icc     = nothing   # ICC préconditionneur — reconstruit à chaque phase
    ρ_proj      = similar(ρ)   # densité projetée ρ̄ = H_β(ρ̃)

    # ── Continuation adaptative sur p + β (Heaviside) ────────────────────────
    # Chaque phase tourne jusqu'à sa propre tolérance (pas de budget fixe).
    # Tuple : (p, move_limit, stage_tol, β_projection)
    #   β=1  → projection transparente (phase 1 : trouve la topologie)
    #   β=8  → projection modérée      (phase 2 : commence la binarisation)
    #   β=32 → projection forte        (phase 3 : converge vers 0/1 net)
    p_schedule = continuation ?
        [(1.0, 0.20, max(pr.tol * 10, 1e-2),  1.0),
         (2.0, 0.10, max(pr.tol * 3,  3e-3),  8.0),
         (3.0, 0.05, pr.tol,                  32.0)] :
        [(pr.p, _OC_MOVE, pr.tol, pr.β)]

    converged = false
    iter      = 0

    for (stage_idx, (p_val, move_lim, stage_tol, β)) in enumerate(p_schedule)
        pr_stage = continuation ? _simp_with_p(pr, p_val) : pr
        cv = make_cellvalues(pr_stage)
        stage_converged = false
        linsolve = nothing   # reset pour reconstruire ICC à chaque phase
        Pl_icc   = nothing
        pr.verbose && continuation &&
            @printf("── continuation p=%.0f  move=%.2f  β=%.0f  tol=%.0e ──\n",
                    p_val, move_lim, β, stage_tol)

    for it in 1:pr.maxiter
        iter += 1
        iter > pr.maxiter && break   # budget total (toutes phases confondues)

        # 1. Filtre de densité : ρ̃ = H·ρ / Hs
        filter_density!(ρ_filt, ρ, fc)
        _apply_passive!(ρ_filt, passive_solid, passive_void)

        # 2. Projection Heaviside : ρ̄ = H_β(ρ̃)
        project_heaviside!(ρ_proj, ρ_filt, β)
        _apply_passive!(ρ_proj, passive_solid, passive_void)

        # 3. Assemblage K avec la densité projetée ρ̄
        fill!(K.nzval, 0.0)
        assemble_global_K!(K, dh, cv, ρ_proj, pr_stage)

        # 4a. Application des CL (Ferrite modifie K et f_bc en place)
        f_bc = copy(f)
        apply!(K, f_bc, ch)

        # 4. CL + solve K u = f
        #   < 50k DOFs : UMFPACK  (LU direct, rapide)
        #   ≥ 50k DOFs : CG + AMG (Algebraic MultiGrid, ~50 iters, scalable)
        nd = ndofs(dh)
        if linsolve === nothing
            if nd < 50_000
                linsolve = init(LinearProblem(K, f_bc), UMFPACKFactorization())
                pr.verbose && @printf("  Solveur : UMFPACK  (nd=%d)\n", nd)
            else
                Pl_icc = AlgebraicMultigrid.aspreconditioner(
                             AlgebraicMultigrid.smoothed_aggregation(K))
                linsolve = init(LinearProblem(K, f_bc), KrylovJL_CG(); Pl=Pl_icc)
                pr.verbose && @printf("  Solveur : CG+AMG  (nd=%d  phase p=%.0f)\n",
                                      nd, p_val)
            end
        else
            LinearSolve.reinit!(linsolve; A=K, b=f_bc)
        end
        u = solve!(linsolve).u

        # 5. Compliance
        C = compliance(u, f)
        push!(compliance_hist, C)

        # 6. Sensibilités dC/dρ̄ (par rapport à la densité projetée)
        dc = compute_sensitivity(pr_stage, dh, cv, ρ_proj, u)

        # 7. Règle de la chaîne complète : dC/dρ = dC/dρ̄ · dρ̄/dρ̃ · dρ̃/dρ
        heaviside_sensitivity!(dc, ρ_filt, β)   # dc ← dC/dρ̄ · dρ̄/dρ̃  (= dC/dρ̃)
        for e in passive_solid; dc[e] = 0.0; end
        for e in passive_void;  dc[e] = 0.0; end
        filter_sensitivity!(dc_filt, dc, fc)     # dc_filt ← Hᵀ·(dc/Hs)  (= dC/dρ)

        # 8. OC update sur la variable de design ρ (move limit de la phase)
        oc_update!(ρ_new, ρ, dc_filt, pr.volfrac; move=move_lim)
        _apply_passive!(ρ_new, passive_solid, passive_void)

        # 9. Convergence : variation relative de compliance sur 2 périodes
        #    |C[n] - C[n-2]| / C[n] — robuste aux 2-cycles (ρ oscille, C stabilise)
        #    Nécessite ≥3 valeurs dans l'historique.
        n_hist = length(compliance_hist)
        Δ = n_hist >= 3 ? abs(compliance_hist[end] - compliance_hist[end-2]) / C : Inf

        pr.verbose && @printf("iter %3d | C = %.4e | vol = %.3f | ΔC = %.4e\n",
                               iter, C, sum(ρ_new)/ne, Δ)

        ρ, ρ_new = ρ_new, ρ

        if Δ < stage_tol
            stage_converged = true
            break
        end
    end  # inner iter loop

    # Convergence globale = dernière phase (p=3) converge
    if stage_idx == length(p_schedule) && stage_converged
        converged = true
    end
    end  # p_schedule loop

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
