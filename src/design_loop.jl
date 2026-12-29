# ============================================================
#  design_loop.jl — Generic Parametric Design Loop Engine
#
#  Supports mixed continuous, discrete, and categorical design
#  candidates (e.g. geometry parameters, TPMS/infill types,
#  thermal-protection choices) with:
#    1. Hard geometry/DFM gate before expensive physics
#    2. Multi-constraint dominance + grid-noise floor
#    3. Continuous step backtracking & categorical accept/reject
#    4. Hard evaluation budget (`max_evaluations`)
#    5. Paired high-resolution confirmation (baseline + winner)
#    6. Paired control/placebo ablation (`compare_control`)
# ============================================================

"""
    DesignMove(label, candidate; kind=:categorical, mode=:geometry)
    DesignMove(label, apply; kind=:continuous, mode=:geometry, backtrack=(kind === :continuous))

One candidate modification proposed by a design loop.
- `kind` is `:continuous`, `:discrete`, or `:categorical`.
- `mode` is `:geometry` (modifies the manufactured part) or `:simulation_only`
  (modifies a boundary/model assumption not drawn in the solid, such as `rim_tile`).
- For continuous moves, `apply(α)` returns the candidate at step fraction `α ∈ (0, 1]`,
  allowing automatic halving (`backtrack = true`) when a full step violates a constraint
  or fails to improve.
"""
struct DesignMove
    label     :: String
    apply     :: Function
    kind      :: Symbol
    mode      :: Symbol
    backtrack :: Bool
    function DesignMove(label::AbstractString, apply::Function;
                        kind::Symbol = :continuous,
                        mode::Symbol = :geometry,
                        backtrack::Bool = (kind === :continuous))
        kind in (:continuous, :discrete, :categorical) ||
            throw(ArgumentError("DesignMove: invalid kind :$kind"))
        mode in (:geometry, :simulation_only) ||
            throw(ArgumentError("DesignMove: invalid mode :$mode"))
        new(String(label), apply, kind, mode, backtrack)
    end
end

function DesignMove(label::AbstractString, candidate;
                    kind::Symbol = :categorical,
                    mode::Symbol = :geometry)
    DesignMove(label, _ -> candidate; kind, mode, backtrack = false)
end

"""
    DesignEval

Result of running the geometry check and physics evaluation on one candidate.
"""
struct DesignEval{C}
    candidate    :: C
    geometry_ok  :: Bool
    geometry_msg :: String
    constraints  :: Vector{Pair{Symbol,Bool}}
    feasible     :: Bool
    n_violated   :: Int
    objective    :: Float64
    metrics      :: Any
    artifact     :: Any
end

"""
    DesignHistoryEntry

One attempted step in `run_design_loop`, accepted or rejected.
"""
struct DesignHistoryEntry{E<:DesignEval}
    iteration :: Int
    eval_id   :: Int
    label     :: String
    kind      :: Symbol
    mode      :: Symbol
    alpha     :: Float64
    accepted  :: Bool
    reason    :: String
    eval      :: E
end

"""
    DesignLoopResult

Complete traceable record returned by `run_design_loop`.
`confirmed` is `nothing` when confirmation was not run, or `true`/`false`
reflecting whether the winning candidate passed `problem.confirm`.
If confirmation fails, `status` is `:confirmation_failed` and `feasible` is `false`.
"""
struct DesignLoopResult{E<:DesignEval}
    status        :: Symbol
    feasible      :: Bool
    confirmed     :: Union{Nothing,Bool}
    initial       :: E
    best          :: E
    history       :: Vector{DesignHistoryEntry{E}}
    n_evaluations :: Int
    confirmation  :: Any
end

"""
    DesignProblem(; name, check_geometry, evaluate, propose, done=(cur, hist) -> false, confirm=nothing)

Problem definition consumed by `run_design_loop` and `compare_control`.
- `check_geometry(candidate)` → `(ok::Bool, msg::AbstractString, artifact)`
  Fast sizing, build, topology, and DFM check. Returning `ok = false` rejects the
  candidate immediately without calling `evaluate`.
- `evaluate(candidate, artifact)` → `NamedTuple` with fields:
  - `constraints`: `NamedTuple` or iterable of `Symbol => Bool` (all hard constraints)
  - `objective`: `Real` scalar to minimize (e.g. peak temperature, mass, volume)
  - `metrics`: `NamedTuple` of domain KPIs and margins
  - optional `artifact`: updated artifact (defaults to the one from `check_geometry`)
- `propose(current::DesignEval, history)` → `nothing`, a `DesignMove`, or a `Vector{DesignMove}`
- `done(current::DesignEval, history)` → `Bool` stopping check (called after each accepted step)
- `confirm(candidate)` (optional) → high-resolution check run on both baseline and winner
"""
struct DesignProblem
    name           :: String
    check_geometry :: Function
    evaluate       :: Function
    propose        :: Function
    done           :: Function
    confirm        :: Union{Nothing, Function}
end

function DesignProblem(; name::AbstractString,
                         check_geometry::Function,
                         evaluate::Function,
                         propose::Function,
                         done::Function = (_, _) -> false,
                         confirm::Union{Nothing, Function} = nothing)
    DesignProblem(String(name), check_geometry, evaluate, propose, done, confirm)
end

function _normalize_constraints(c)::Vector{Pair{Symbol,Bool}}
    if c isa NamedTuple
        return Pair{Symbol,Bool}[k => Bool(getproperty(c, k)) for k in keys(c)]
    end
    Pair{Symbol,Bool}[Symbol(k) => Bool(v) for (k, v) in c]
end

function _eval_design_candidate(problem::DesignProblem, candidate)
    ok, msg, art = problem.check_geometry(candidate)
    if !ok
        return DesignEval(candidate, false, String(msg), Pair{Symbol,Bool}[],
                          false, 1, Inf, (;), art), false
    end
    res = problem.evaluate(candidate, art)
    cons = _normalize_constraints(res.constraints)
    n_viol = count(p -> !last(p), cons)
    feas = n_viol == 0
    obj = Float64(res.objective)
    out_art = hasproperty(res, :artifact) ? res.artifact : art
    DesignEval(candidate, true, String(msg), cons, feas, n_viol, obj, res.metrics, out_art), true
end

function _failed_constraint_names(e::DesignEval)::Vector{Symbol}
    Symbol[first(p) for p in e.constraints if !last(p)]
end

function _newly_broken_constraints(trial::DesignEval, current::DesignEval)::Vector{Symbol}
    cur_ok = Set{Symbol}(first(p) for p in current.constraints if last(p))
    Symbol[first(p) for p in trial.constraints if !last(p) && (first(p) in cur_ok)]
end

# Strict multi-constraint dominance with a noise floor on the scalar objective:
#   1. Broken geometry is never accepted.
#   2. Never break a hard constraint that was already satisfied in `current`.
#   3. An infeasible candidate improves by becoming feasible, reducing the number of
#      violated constraints, or lowering the objective by more than `min_improvement`.
#   4. A feasible candidate only improves if the objective drops by more than `min_improvement`.
function _accept_design_step(trial::DesignEval, current::DesignEval; min_improvement::Float64)
    trial.geometry_ok || return (false, "geometry rejected: $(trial.geometry_msg)")
    broken = _newly_broken_constraints(trial, current)
    isempty(broken) || return (false, "broke constraint(s): $(join(broken, ", "))")
    if current.feasible
        if trial.objective < current.objective - min_improvement
            return (true, "improved objective")
        end
        return (false, @sprintf("gain %.3g below noise floor %.3g",
                                current.objective - trial.objective, min_improvement))
    end
    trial.feasible && return (true, "all constraints satisfied")
    trial.n_violated < current.n_violated &&
        return (true, "reduced violations $(current.n_violated) -> $(trial.n_violated)")
    if trial.objective < current.objective - min_improvement
        return (true, "reduced objective toward feasibility")
    end
    (false, "no constraint/objective improvement ($(trial.n_violated) violated)")
end

"""
    run_design_loop(problem::DesignProblem, initial_candidate;
                    max_iterations=8, max_evaluations=16, max_backtracks=2,
                    min_improvement=0.0, confirm=false, verbose=true) → DesignLoopResult

Execute a multi-constraint parametric design loop (continuous, discrete, and
categorical moves) under a hard physics evaluation budget. When `confirm=true`
and `problem.confirm` is provided, confirmation runs only if the search reached
a feasible candidate (`best.feasible`); otherwise the search status is preserved
with `confirmed === nothing` and `confirmation === nothing`.
"""
function run_design_loop(problem::DesignProblem, initial_candidate;
                         max_iterations::Int = 8,
                         max_evaluations::Int = 16,
                         max_backtracks::Int = 2,
                         min_improvement::Real = 0.0,
                         confirm::Bool = false,
                         verbose::Bool = true)
    max_iterations >= 0 || throw(ArgumentError("max_iterations must be ≥ 0"))
    max_evaluations >= 1 || throw(ArgumentError("max_evaluations must be ≥ 1"))
    max_backtracks >= 0 || throw(ArgumentError("max_backtracks must be ≥ 0"))
    min_imp = Float64(min_improvement)
    isfinite(min_imp) && min_imp >= 0 || throw(ArgumentError("min_improvement must be finite and ≥ 0"))

    verbose && println("\n=== Design Loop: $(problem.name) ===")
    init_eval, ran_phys = _eval_design_candidate(problem, initial_candidate)
    n_evals = ran_phys ? 1 : 0
    best = init_eval
    history = DesignHistoryEntry{typeof(init_eval)}[]

    if verbose
        @printf("  [init] geom=%s  feasible=%s (%d violated)  obj=%.4g\n",
                init_eval.geometry_ok, init_eval.feasible, init_eval.n_violated, init_eval.objective)
        flush(stdout)
    end

    if !init_eval.geometry_ok
        return DesignLoopResult(:initial_geometry_failed, false, nothing, init_eval, best, history, n_evals, nothing)
    end

    status = :max_iterations
    if problem.done(best, history)
        status = :converged
    elseif max_iterations == 0
        status = best.feasible ? :converged : :max_iterations
    else
        for iter in 1:max_iterations
            if n_evals >= max_evaluations
                status = :max_evaluations
                break
            end
            raw_moves = problem.propose(best, history)
            if raw_moves === nothing
                status = best.feasible ? :converged : :no_move
                break
            end
            moves = raw_moves isa DesignMove ? DesignMove[raw_moves] : collect(DesignMove, raw_moves)
            if isempty(moves)
                status = best.feasible ? :converged : :no_move
                break
            end

            accepted_any = false
            budget_hit = false
            for mv in moves
                alphas = mv.backtrack ? Float64[0.5^k for k in 0:max_backtracks] : Float64[1.0]
                for α in alphas
                    if n_evals >= max_evaluations
                        budget_hit = true
                        break
                    end
                    cand = mv.apply(α)
                    trial, did_eval = _eval_design_candidate(problem, cand)
                    did_eval && (n_evals += 1)
                    acc, reason = _accept_design_step(trial, best; min_improvement = min_imp)
                    push!(history, DesignHistoryEntry(iter, n_evals, mv.label, mv.kind, mv.mode,
                                                      α, acc, reason, trial))
                    if verbose
                        tag = acc ? "ACCEPT" : "REJECT"
                        @printf("  [it %d | eval %d] %-6s %-26s (%s/%s, α=%.2f) obj=%.4g viol=%d — %s\n",
                                iter, n_evals, tag, mv.label, mv.kind, mv.mode, α,
                                trial.objective, trial.n_violated, reason)
                        flush(stdout)
                    end
                    if acc
                        best = trial
                        accepted_any = true
                        break
                    end
                end
                (accepted_any || budget_hit) && break
            end

            if accepted_any
                if problem.done(best, history)
                    status = :converged
                    break
                end
            elseif budget_hit
                status = :max_evaluations
                break
            else
                status = best.feasible ? :converged : :no_improvement
                break
            end
        end
    end

    conf = nothing
    confirmed = nothing
    final_feasible = best.feasible
    if confirm && problem.confirm !== nothing && best.feasible
        verbose && println("  [confirm] Re-evaluating baseline and best candidate at confirmation fidelity...")
        c_init = problem.confirm(init_eval.candidate)
        c_best = best.candidate == init_eval.candidate ? c_init : problem.confirm(best.candidate)
        c_init_ok = hasproperty(c_init, :geometry_ok) ? Bool(c_init.geometry_ok) : true
        c_best_ok = hasproperty(c_best, :geometry_ok) ? Bool(c_best.geometry_ok) : true
        c_init_feas = c_init_ok && (hasproperty(c_init, :feasible) ? Bool(c_init.feasible) : true)
        c_best_feas = c_best_ok && (hasproperty(c_best, :feasible) ? Bool(c_best.feasible) : true)
        confirmed = c_best_feas
        d_obj = (c_init_ok && c_best_ok && hasproperty(c_init, :objective) && hasproperty(c_best, :objective)) ?
                Float64(c_best.objective) - Float64(c_init.objective) : NaN
        improved = if !c_best_ok
            false
        elseif c_best isa DesignEval && c_init isa DesignEval
            first(_accept_design_step(c_best, c_init; min_improvement = min_imp))
        elseif c_best_feas && !c_init_feas
            true
        elseif !c_best_feas && c_init_feas
            false
        elseif c_best_feas && c_init_feas
            isfinite(d_obj) && d_obj < -min_imp
        else
            false
        end
        conf = (; initial = c_init, best = c_best, confirmed,
                  delta_objective = d_obj, improved)
        if !c_best_feas
            status = :confirmation_failed
            final_feasible = false
        end
    end

    verbose && println("  Result : status=$status  feasible=$final_feasible  confirmed=$confirmed  evals=$n_evals  obj=$(round(best.objective; sigdigits=4))")
    DesignLoopResult(status, final_feasible, confirmed, init_eval, best, history, n_evals, conf)
end

"""
    compare_control(problem::DesignProblem, baseline_candidate,
                    guided_move::DesignMove, control_move::DesignMove;
                    min_improvement=0.0, metric=nothing, verbose=true) → NamedTuple

Paired ablation comparing a physics-guided modification against a control/placebo
modification evaluated through the exact same `check_geometry` + `evaluate` pipeline.
- `min_improvement`: noise floor required on the compared metric when both moves
  have the same feasibility / violation count.
- `metric`: optional `DesignEval -> Real` selector (defaults to `eval.objective`).
"""
function compare_control(problem::DesignProblem, baseline_candidate,
                         guided_move::DesignMove, control_move::DesignMove;
                         min_improvement::Real = 0.0,
                         metric::Union{Nothing,Function} = nothing,
                         verbose::Bool = true)
    min_imp = Float64(min_improvement)
    isfinite(min_imp) && min_imp >= 0 || throw(ArgumentError("min_improvement must be finite and ≥ 0"))
    val(ev) = !ev.geometry_ok ? Inf : (metric === nothing ? ev.objective : Float64(metric(ev)))

    base, _    = _eval_design_candidate(problem, baseline_candidate)
    guided, _  = _eval_design_candidate(problem, guided_move.apply(1.0))
    control, _ = _eval_design_candidate(problem, control_move.apply(1.0))
    v_base, v_guided, v_control = val(base), val(guided), val(control)
    d_guided  = v_guided  - v_base
    d_control = v_control - v_base
    beats = guided.geometry_ok && (
        (!control.geometry_ok) ||
        (guided.feasible && !control.feasible) ||
        (guided.n_violated < control.n_violated) ||
        (guided.n_violated == control.n_violated && d_guided < d_control - min_imp)
    )
    if verbose
        @printf("\n=== Control Comparison: %s ===\n", problem.name)
        @printf("  Baseline : metric=%.4g  feasible=%s (%d violated)\n",
                v_base, base.feasible, base.n_violated)
        @printf("  Guided   : %-28s (%s) metric=%.4g (Δ=%.3g) feasible=%s (%d violated)\n",
                guided_move.label, guided_move.mode, v_guided, d_guided,
                guided.feasible, guided.n_violated)
        @printf("  Control  : %-28s (%s) metric=%.4g (Δ=%.3g) feasible=%s (%d violated)\n",
                control_move.label, control_move.mode, v_control, d_control,
                control.feasible, control.n_violated)
        println("  Guided beats control (noise floor $(min_imp)) : ", beats)
    end
    (; baseline = base, guided, control,
       guided_label = guided_move.label, control_label = control_move.label,
       guided_mode = guided_move.mode, control_mode = control_move.mode,
       baseline_metric = v_base, guided_metric = v_guided, control_metric = v_control,
       delta_guided = d_guided, delta_control = d_control,
       min_improvement = min_imp,
       guided_beats_control = beats)
end
