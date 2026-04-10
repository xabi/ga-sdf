# ============================================================
#  cem_chain.jl — Chaîne de résolution séquentielle CEM
#
#  Principe :
#    Un budget de pression totale (pompe) est alloué par fraction
#    à chaque sous-système, et propagé de problème en problème :
#
#    dp_pompe_total
#    ├── dp_canaux     → ChamberProblem NLP (n, spiral_turns)
#    ├── dp_mani_in    → ManifoldProblem :distribute (r_pipe)
#    └── dp_mani_out   → ManifoldProblem :collect    (r_pipe)
#
#    Chaque solve() reçoit le budget alloué à sa tranche.
#    Le rapport affiche ce qui est consommé et ce qui reste.
#
#  API :
#    solve_chain(prob::ChamberProblem; dp_pump_Pa, frac_*, ...) → ChainSolution
# ============================================================

# ─────────────────────────────────────────────────────────────
# TYPE
# ─────────────────────────────────────────────────────────────

"""
    ChainSolution

Résultat de `solve_chain` : toutes les solutions + bilan du budget dp.

Champs :
- `chamber`  : `ChamberSolution` (canaux + géométrie)
- `mani_in`  : `ManifoldSolution` distributeur  (entrée coolant)
- `mani_out` : `ManifoldSolution` collecteur     (sortie coolant)
- `budget`   : NamedTuple — budget dp à chaque étape (Pa)
"""
struct ChainSolution
    chamber  :: ChamberSolution
    mani_in  :: ManifoldSolution
    mani_out :: ManifoldSolution
    budget   :: NamedTuple
end

# ─────────────────────────────────────────────────────────────
# SOLVE
# ─────────────────────────────────────────────────────────────

"""
    solve_chain(prob::ChamberProblem; kwargs...) → ChainSolution

Résolution séquentielle avec propagation du budget de pression pompe.

# Budget
- `dp_pump_Pa`    : pression totale disponible (pompe) [Pa]
- `frac_channels` : fraction allouée aux canaux     (défaut 0.6 → 60%)
- `frac_mani_in`  : fraction allouée mani. entrée   (défaut 0.2 → 20%)
- `frac_mani_out` : fraction allouée mani. sortie   (défaut 0.2 → 20%)

La somme des fractions peut être < 1 (marge non allouée).

# Manifolds
- `mani_topology` : `:annular` | `:plenum` | `:mst` | `:auto` (défaut `:annular`)
- `mani_trunk_z_in`  : décalage z trunk entrée [mm] (défaut auto)
- `mani_trunk_z_out` : décalage z trunk sortie [mm] (défaut auto)

# Contrainte active à chaque étape
Chaque problème reçoit `dp_max = min(prob.dp_max, budget_alloué)` :
le budget peut donc resserrer une contrainte existante, jamais la relâcher.
"""
function solve_chain(prob::ChamberProblem;
                     dp_pump_Pa       = 500_000.0,
                     frac_channels    = 0.6,
                     frac_mani_in     = 0.2,
                     frac_mani_out    = 0.2,
                     mani_topology    = :annular,
                     mani_trunk_z_in  = 4.0,
                     mani_trunk_z_out = 4.0,
                     verbose          = true)

    total_frac = frac_channels + frac_mani_in + frac_mani_out
    total_frac > 1.0 && @warn "solve_chain: fractions totalisent $(round(total_frac*100))% > 100%"

    # Budgets alloués par fraction
    dp_ch_budget  = frac_channels * dp_pump_Pa
    dp_in_budget  = frac_mani_in  * dp_pump_Pa
    dp_out_budget = frac_mani_out * dp_pump_Pa
    dp_marge      = (1.0 - total_frac) * dp_pump_Pa

    if verbose
        _chain_header(prob.F_N, prob.p_c_Pa, dp_pump_Pa,
                      frac_channels, frac_mani_in, frac_mani_out,
                      dp_ch_budget, dp_in_budget, dp_out_budget, dp_marge)
    end

    # ── [1] ChamberProblem ────────────────────────────────────────────────────
    # Le budget est la contrainte la plus restrictive entre prob.dp_max_Pa_ch
    # et la fraction allouée.  On ne relâche jamais une contrainte existante.
    dp_ch_max = min(prob.dp_max_Pa_ch, dp_ch_budget)

    # Reconstruit ChamberProblem avec le dp_max ajusté
    prob_ch = ChamberProblem(prob.F_N, prob.p_c_Pa;
        n_channels           = prob.n_channels > 0 ? prob.n_channels : nothing,
        wall_t_min_mm        = prob.wall_t_min_mm,
        cps_wall_t_mm        = prob.cps_wall_t_mm,
        R_max_ratio          = prob.R_max_ratio,
        n_pts                = prob.n_pts,
        σ_y_Pa               = prob.σ_y_Pa,
        safety_factor        = prob.safety_factor,
        fluid                = prob.fluid,
        z_exit_offset_mm     = prob.z_exit_offset_mm,
        z_entry_offset_mm    = prob.z_entry_offset_mm,
        cowl_factor          = prob.cowl_factor,
        Q_flow_m3s           = prob.Q_flow_m3s > 0.0 ? prob.Q_flow_m3s : nothing,
        dp_max_Pa_ch         = dp_ch_max,
        pitch_factor         = prob.pitch_factor,
        channel_aspect_ratio = prob.channel_aspect_ratio,
        T_wall_max_K         = prob.T_wall_max_K,
        T_cool_in_K          = prob.T_cool_in_K,
        T_c_K                = prob.T_c_K,
        gamma_c              = prob.gamma_c,
        mu_g                 = prob.mu_g,
        cp_g_gas             = prob.cp_g_gas,
        Pr_g                 = prob.Pr_g,
        c_star               = prob.c_star,
        λ_wall_W_mK         = prob.λ_wall_W_mK)

    verbose && println("\n  [1/3] Canaux — budget alloué : $(round(Int, dp_ch_max)) Pa")
    chamber = solve(prob_ch; verbose)
    ph_ch   = physics(chamber)
    dp_ch   = Float64(ph_ch.dp_Pa)
    Tw      = Float64(ph_ch.T_wall_K)

    if verbose
        _chain_step_report("Canaux", dp_ch, dp_ch_max, prob.T_wall_max_K, Tw)
    end

    # ── [2] ManifoldProblem :distribute (entrée coolant — côté bec) ──────────
    verbose && println("\n  [2/3] Manifold entrée — budget alloué : $(round(Int, dp_in_budget)) Pa")
    mani_in_prob = ManifoldProblem(:distribute, prob.Q_flow_m3s, chamber;
                                   topology       = mani_topology,
                                   dp_max_Pa      = dp_in_budget,
                                   trunk_z_offset = mani_trunk_z_in)
    mani_in  = solve(mani_in_prob; verbose)
    dp_in    = Float64(physics(mani_in).dp_Pa)

    if verbose
        _chain_step_report("Manifold entrée", dp_in, dp_in_budget, nothing, nothing)
    end

    # ── [3] ManifoldProblem :collect (sortie coolant — côté fond) ────────────
    verbose && println("\n  [3/3] Manifold sortie — budget alloué : $(round(Int, dp_out_budget)) Pa")
    mani_out_prob = ManifoldProblem(:collect, prob.Q_flow_m3s, chamber;
                                    topology       = mani_topology,
                                    dp_max_Pa      = dp_out_budget,
                                    trunk_z_offset = mani_trunk_z_out)
    mani_out = solve(mani_out_prob; verbose)
    dp_out   = Float64(physics(mani_out).dp_Pa)

    if verbose
        _chain_step_report("Manifold sortie", dp_out, dp_out_budget, nothing, nothing)
    end

    # ── Bilan ─────────────────────────────────────────────────────────────────
    dp_total = dp_ch + dp_in + dp_out
    budget = (
        dp_pump_Pa    = dp_pump_Pa,
        dp_channels   = dp_ch,
        dp_mani_in    = dp_in,
        dp_mani_out   = dp_out,
        dp_total      = dp_total,
        dp_marge      = dp_pump_Pa - dp_total,
        T_wall_K      = Tw,
        T_wall_max_K  = prob.T_wall_max_K,
        feasible      = dp_total ≤ dp_pump_Pa && Tw ≤ prob.T_wall_max_K,
    )

    verbose && _chain_bilan(budget)

    ChainSolution(chamber, mani_in, mani_out, budget)
end

# ─────────────────────────────────────────────────────────────
# AFFICHAGE
# ─────────────────────────────────────────────────────────────

function _chain_header(F_N, p_c_Pa, dp_pump,
                       f_ch, f_in, f_out,
                       dp_ch, dp_in, dp_out, dp_marge)
    bar = "─" ^ 58
    println("\n", bar)
    @printf("  Chaîne CEM   F=%.0f N   p_c=%.2f MPa\n", F_N, p_c_Pa/1e6)
    @printf("  Budget pompe : %8.0f Pa  (100%%)\n", dp_pump)
    println(bar)
    @printf("  Allocation :\n")
    @printf("    canaux       %4.0f%%  →  %8.0f Pa\n", f_ch*100, dp_ch)
    @printf("    mani. entrée %4.0f%%  →  %8.0f Pa\n", f_in*100,  dp_in)
    @printf("    mani. sortie %4.0f%%  →  %8.0f Pa\n", f_out*100, dp_out)
    dp_marge > 0 && @printf("    marge        %4.0f%%  →  %8.0f Pa\n",
                             (1-(f_ch+f_in+f_out))*100, dp_marge)
    println(bar)
end

function _chain_step_report(label, dp_actual, dp_budget, T_wall_max, T_wall)
    pct   = dp_budget > 0 ? round(Int, 100 * dp_actual / dp_budget) : 0
    ok_dp = dp_actual ≤ dp_budget * 1.001   # tolérance 0.1%
    sym   = ok_dp ? "✓" : "⚠"
    @printf("  ↳ %-16s  dp = %8.0f Pa / %8.0f Pa  (%3d%%)  %s\n",
            label, dp_actual, dp_budget, pct, sym)
    if T_wall !== nothing && T_wall_max !== nothing
        ok_tw = T_wall ≤ T_wall_max
        @printf("  %-18s  T_wall = %.0f K / %.0f K  %s\n",
                "", T_wall, T_wall_max, ok_tw ? "✓" : "⚠")
    end
end

function _chain_bilan(b)
    bar = "─" ^ 58
    println("\n", bar)
    println("  BILAN")
    @printf("    dp canaux       = %8.0f Pa  (%4.1f%%)\n",
            b.dp_channels, 100*b.dp_channels/b.dp_pump_Pa)
    @printf("    dp mani entrée  = %8.0f Pa  (%4.1f%%)\n",
            b.dp_mani_in,  100*b.dp_mani_in/b.dp_pump_Pa)
    @printf("    dp mani sortie  = %8.0f Pa  (%4.1f%%)\n",
            b.dp_mani_out, 100*b.dp_mani_out/b.dp_pump_Pa)
    println("    " * "·"^40)
    ok_dp = b.dp_total ≤ b.dp_pump_Pa
    ok_tw = b.T_wall_K ≤ b.T_wall_max_K
    @printf("    dp total        = %8.0f Pa / %8.0f Pa  (%4.1f%%)  %s\n",
            b.dp_total, b.dp_pump_Pa, 100*b.dp_total/b.dp_pump_Pa, ok_dp ? "✓" : "⚠")
    @printf("    marge pompe     = %8.0f Pa\n", b.dp_marge)
    @printf("    T_wall          =    %.0f K / %.0f K  %s\n",
            b.T_wall_K, b.T_wall_max_K, ok_tw ? "✓" : "⚠")
    println(bar)
    b.feasible || @warn "solve_chain: contrainte(s) non respectée(s) — vérifier le bilan"
end

function Base.show(io::IO, c::ChainSolution)
    b = c.budget
    @printf(io, "ChainSolution  dp=%.0f/%.0f Pa (%.0f%%)  T_wall=%.0fK/%s",
            b.dp_total, b.dp_pump_Pa, 100*b.dp_total/b.dp_pump_Pa,
            b.T_wall_K, b.feasible ? "✓" : "⚠")
end
