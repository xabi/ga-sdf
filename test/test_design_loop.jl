using Test
using GaSdf

struct _ToyCandidate
    x      :: Float64
    infill :: Symbol   # :none | :gyroid | :lattice
end

@testset "Generic Parametric Design Loop" begin
    # 1. Mixed continuous + categorical optimization with backtracking,
    #    hard geometry gate, multi-constraint dominance, noise floor, and confirm.
    phys_calls = Ref(0)
    prob = DesignProblem(
        name = "Toy mixed continuous + categorical",
        check_geometry = c -> c.x < 0.0 ?
            (false, "negative x", nothing) :
            (true, "ok", (; area = 1.0 + c.x)),
        evaluate = (c, art) -> begin
            phys_calls[] += 1
            infill_bonus = c.infill === :gyroid ? 120.0 : (c.infill === :lattice ? 60.0 : 0.0)
            T = 1000.0 - 100.0 * c.x - infill_bonus
            dp_ok = c.x <= 1.25
            T_ok  = T < 850.0
            (; constraints = (dp_ok = dp_ok, T_ok = T_ok),
               objective = T,
               metrics = (; T, dp_ok, infill = c.infill))
        end,
        propose = (cur, hist) -> begin
            c = cur.candidate
            moves = DesignMove[]
            if c.infill === :none
                push!(moves, DesignMove("infill :none -> :gyroid",
                                        _ToyCandidate(c.x, :gyroid);
                                        kind = :categorical, mode = :geometry))
            end
            # Propose an invalid negative-x move first to verify geometry gate skips physics
            if isempty(hist)
                pushfirst!(moves, DesignMove("bad negative x",
                                             _ToyCandidate(-1.0, c.infill);
                                             kind = :discrete, mode = :geometry))
            end
            # Continuous step that overshoots dp_ok at α=1.0 (x=1.5), succeeds at α=0.5 (x=0.75)
            if c.x < 0.5
                push!(moves, DesignMove("x 0 -> +1.5 (backtracks)",
                                        α -> _ToyCandidate(c.x + 1.5 * α, c.infill);
                                        kind = :continuous, mode = :geometry, backtrack = true))
            end
            # Tiny step below min_improvement (gain = 1 K < 5 K noise floor)
            if c.infill === :gyroid && c.x >= 0.5 && c.x < 0.76
                push!(moves, DesignMove("tiny x +0.01",
                                        α -> _ToyCandidate(c.x + 0.01 * α, c.infill);
                                        kind = :continuous, mode = :geometry, backtrack = false))
            end
            isempty(moves) ? nothing : moves
        end,
        confirm = c -> (; candidate = c, objective = c.infill === :gyroid ? 800.0 - 100.0 * c.x : 1000.0 - 100.0 * c.x),
    )

    res = run_design_loop(prob, _ToyCandidate(0.0, :none);
                          max_iterations = 6, max_evaluations = 12,
                          max_backtracks = 2, min_improvement = 5.0,
                          confirm = true, verbose = false)
    @test res.status === :converged
    @test res.feasible
    @test res.confirmed === true
    @test !res.initial.feasible
    @test res.best.candidate == _ToyCandidate(0.75, :gyroid)
    # Geometry-rejected step did not run physics
    bad_entries = filter(e -> e.label == "bad negative x", res.history)
    @test length(bad_entries) == 1 && !bad_entries[1].accepted && !bad_entries[1].eval.geometry_ok
    @test res.n_evaluations == phys_calls[]
    # Backtracking rejected α=1.0 (dp_ok=false) and accepted α=0.5
    bt_entries = filter(e -> e.label == "x 0 -> +1.5 (backtracks)", res.history)
    @test length(bt_entries) == 2 && !bt_entries[1].accepted && bt_entries[2].accepted && bt_entries[2].alpha == 0.5
    # Noise floor rejected the tiny +0.01 step
    tiny_entries = filter(e -> e.label == "tiny x +0.01", res.history)
    @test length(tiny_entries) == 1 && !tiny_entries[1].accepted && occursin("noise floor", tiny_entries[1].reason)
    # Confirmation evaluated both initial and best
    @test res.confirmation !== nothing
    @test res.confirmation.delta_objective ≈ -275.0
    @test res.confirmation.improved

    # 2. Hard evaluation budget (`max_evaluations`) is never exceeded
    budget_res = run_design_loop(prob, _ToyCandidate(0.0, :none);
                                 max_iterations = 10, max_evaluations = 2, verbose = false)
    @test budget_res.status === :max_evaluations
    @test budget_res.n_evaluations == 2

    # 3. Once feasible, a move with better objective that breaks a hard constraint is rejected
    break_prob = DesignProblem(
        name = "No silent constraint break",
        check_geometry = c -> (true, "ok", nothing),
        evaluate = (c, _) -> (; constraints = (dp_ok = c.x <= 1.0,), objective = 100.0 - 50.0 * c.x, metrics = (;)),
        propose = (cur, _) -> DesignMove("overshoot dp", _ToyCandidate(2.0, :none); kind = :categorical),
    )
    br = run_design_loop(break_prob, _ToyCandidate(0.5, :none); max_iterations = 3, verbose = false)
    @test br.feasible && br.best.candidate.x == 0.5
    @test length(br.history) == 1 && !br.history[1].accepted

    # 4. Confirmation failure overrides coarse feasibility (`:confirmation_failed`)
    #    and `improved` respects feasibility (initial rejected -> best feasible is true;
    #    best infeasible at confirmation is false even with lower objective)
    fail_conf_prob = DesignProblem(
        name = "Coarse passes, confirm fails",
        check_geometry = c -> (true, "ok", nothing),
        evaluate = (c, _) -> (; constraints = (ok = c.x >= 0.5,), objective = 100.0 - 20.0 * c.x, metrics = (;)),
        propose = (cur, _) -> cur.candidate.x < 0.5 ? DesignMove("x -> 1", _ToyCandidate(1.0, :none)) : nothing,
        confirm = c -> DesignEval(c, true, "ok", [:fine_ok => false], false, 1, 50.0, (;), nothing),
    )
    fc = run_design_loop(fail_conf_prob, _ToyCandidate(0.0, :none); confirm = true, verbose = false)
    @test fc.status === :confirmation_failed
    @test fc.confirmed === false
    @test !fc.feasible
    @test !fc.confirmation.improved

    init_bad_conf_prob = DesignProblem(
        name = "Initial confirm rejected, best confirm passes",
        check_geometry = c -> (true, "ok", nothing),
        evaluate = (c, _) -> (; constraints = (ok = c.x >= 0.5,), objective = 100.0 - 20.0 * c.x, metrics = (;)),
        propose = (cur, _) -> cur.candidate.x < 0.5 ? DesignMove("x -> 1", _ToyCandidate(1.0, :none)) : nothing,
        confirm = c -> c.x < 0.5 ?
            DesignEval(c, false, "fine topology failed", Pair{Symbol,Bool}[], false, 1, Inf, (;), nothing) :
            DesignEval(c, true, "ok", [:fine_ok => true], true, 0, 80.0, (;), nothing),
    )
    ib = run_design_loop(init_bad_conf_prob, _ToyCandidate(0.0, :none); confirm = true, verbose = false)
    @test ib.status === :converged && ib.confirmed === true && ib.feasible && ib.confirmation.improved

    # 4b. When coarse loop fails to reach feasibility, confirm=true must NOT run
    #     and must preserve the original status (never overwrite with :confirmation_failed
    #     or return feasible=false with confirmed=true)
    conf_calls = Ref(0)
    infeas_conf_prob = DesignProblem(
        name = "Coarse infeasible skips confirm",
        check_geometry = c -> (true, "ok", nothing),
        evaluate = (c, _) -> (; constraints = (ok = c.x >= 5.0,), objective = 100.0 - 10.0 * c.x, metrics = (;)),
        propose = (cur, _) -> nothing,
        confirm = c -> (conf_calls[] += 1; DesignEval(c, true, "ok", [:fine_ok => true], true, 0, 10.0, (;), nothing)),
    )
    ic = run_design_loop(infeas_conf_prob, _ToyCandidate(0.0, :none); confirm = true, verbose = false)
    @test ic.status === :no_move
    @test !ic.feasible
    @test ic.confirmed === nothing
    @test ic.confirmation === nothing
    @test conf_calls[] == 0

    budget_conf_prob = DesignProblem(
        name = "Budget hit before feasibility skips confirm",
        check_geometry = c -> (true, "ok", nothing),
        evaluate = (c, _) -> (; constraints = (ok = c.x >= 5.0,), objective = 100.0 - 10.0 * c.x, metrics = (;)),
        propose = (cur, _) -> DesignMove("step +1", _ToyCandidate(cur.candidate.x + 1.0, :none)),
        confirm = c -> (conf_calls[] += 1; DesignEval(c, true, "ok", [:fine_ok => false], false, 1, 90.0, (;), nothing)),
    )
    bc = run_design_loop(budget_conf_prob, _ToyCandidate(0.0, :none);
                         max_evaluations = 2, confirm = true, verbose = false)
    @test bc.status === :max_evaluations
    @test !bc.feasible
    @test bc.confirmed === nothing
    @test bc.confirmation === nothing
    @test conf_calls[] == 0

    # 5. Paired control comparison (`compare_control`): noise floor + custom metric + sim-only tag
    guided = DesignMove("gyroid infill", _ToyCandidate(0.75, :gyroid); kind = :categorical, mode = :geometry)
    ctrl   = DesignMove("lattice infill", _ToyCandidate(0.75, :lattice); kind = :categorical, mode = :simulation_only)
    cmp = compare_control(prob, _ToyCandidate(0.0, :none), guided, ctrl; min_improvement = 15.0, verbose = false)
    @test cmp.guided_beats_control
    @test cmp.guided_mode === :geometry && cmp.control_mode === :simulation_only
    @test cmp.delta_guided < cmp.delta_control - 15.0
    # Tiny gain below noise floor (0.3 K < 15 K) must NOT count as beating the control
    tiny_a = DesignMove("a", _ToyCandidate(0.753, :gyroid); kind = :categorical)
    tiny_b = DesignMove("b", _ToyCandidate(0.750, :gyroid); kind = :categorical)
    cmp_tie = compare_control(prob, _ToyCandidate(0.75, :gyroid), tiny_a, tiny_b;
                              min_improvement = 15.0, metric = ev -> ev.metrics.T, verbose = false)
    @test !cmp_tie.guided_beats_control

    # 6. 2D rib sweep must fail (never silently skip) when channels leave too thin a rib
    crowded_sz = size_aerospike_engine(AerospikeSpec(n_channels = 140, r_ch_throat_mm = 1.8); verbose = false)
    rib_bad = GaSdf._aerospike_fast_rib_2d(crowded_sz)
    @test rib_bad.rib_blocked && isinf(rib_bad.T_max_K)

    # 7. Argument guards
    @test_throws ArgumentError DesignMove("bad", _ -> 1; kind = :bogus)
    @test_throws ArgumentError DesignMove("bad", _ -> 1; mode = :bogus)
    @test_throws ArgumentError aerospike_candidate(AerospikeSpec(); throat_geometry = :bogus)
    @test_throws ArgumentError aerospike_candidate(AerospikeSpec(); rim_protection = :bogus)
end

@testset "Aerospike 3D-Guided Design Loop" begin
    # Start from a genuinely failing aerospike: sharp throat corner (> 1000 K) +
    # un-oversized O2 trims (< 98 % flow at rim_plume = 0.25).
    failing = aerospike_candidate(
        AerospikeSpec(r_spike_throat_fillet_mm = 0.0, t_hot_throat_mm = 1.35, ox_trim_oversize = 1.00);
        throat_geometry = :sharp, rim_protection = :none,
    )
    @test failing.spec.r_spike_throat_fillet_mm == 0.0

    # Pure :geometry moves only (default overhang_max_pct = 2.0 %)
    res = solve_aerospike_design(failing;
                                 resolution = 0.80f0,
                                 min_improvement = 15.0,
                                 max_iterations = 4,
                                 max_evaluations = 6,
                                 allow_simulation_only = false,
                                 confirm = false,
                                 verbose = true)
    @test !res.initial.feasible
    @test res.initial.metrics.T_ridge_rim0_K > 950.0
    @test res.initial.metrics.trim_ratio_rim25 < 0.98
    @test res.feasible && res.confirmed === nothing
    @test res.n_evaluations <= 5
    @test all(e -> e.mode === :geometry, filter(e -> e.accepted, res.history))
    @test res.best.candidate.throat_geometry === :fillet_4mm
    @test res.best.candidate.spec.ox_trim_oversize >= 1.04
    @test res.best.metrics.T_ridge_rim0_K < res.initial.metrics.T_ridge_rim0_K - 100.0
    @test res.best.metrics.trim_ratio_rim25 >= 0.98
    @test res.best.metrics.p_out_rim25_MPa > cryo_critical(:o2).p_crit / 1e6

    # Simulation-only move (:cc_tile_3mm) is explicitly tagged and cools the lip at rim_plume=0.25
    # (`couple_lox = false` keeps the unit test fast; full coupled confirmation is in the demo)
    res_sim = solve_aerospike_design(res.best.candidate;
                                     resolution = 0.80f0,
                                     min_improvement = 5.0,
                                     max_iterations = 1,
                                     max_evaluations = 2,
                                     allow_simulation_only = true,
                                     couple_lox = false,
                                     confirm = false,
                                     verbose = true)
    @test res_sim.feasible
    @test res_sim.best.candidate.rim_protection === :cc_tile_3mm
    @test any(e -> e.accepted && e.mode === :simulation_only, res_sim.history)
    @test res_sim.best.metrics.T_lip_rim25_K < res_sim.initial.metrics.T_lip_rim25_K - 30.0

    # Paired control comparison on T_ridge_rim0_K with 15 K noise floor
    cmp = aerospike_control_comparison(; resolution = 0.80f0, couple_lox = false, verbose = true)
    @test cmp.guided.feasible
    @test cmp.guided_beats_control
    @test cmp.delta_guided < cmp.delta_control - 15.0
    # Verify ΔP budget stayed matched across baseline, guided, and control (< 2 % shift)
    @test abs(cmp.guided.metrics.dp_ch4_MPa - cmp.baseline.metrics.dp_ch4_MPa) / cmp.baseline.metrics.dp_ch4_MPa < 0.02
    @test abs(cmp.control.metrics.dp_ch4_MPa - cmp.baseline.metrics.dp_ch4_MPa) / cmp.baseline.metrics.dp_ch4_MPa < 0.02
end
