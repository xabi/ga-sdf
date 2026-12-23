using Test
using GaSdf

@testset "Compact HX sized with periodic LBM friction" begin
    # Cell masks: the two labyrinths of a TPMS cell, disjoint, with the wall excluded.
    hot  = tpms_cell_mask(:gyroid; L_cell_mm=8.0, wall_t_mm=1.2, n=16, side=:hot)
    cold = tpms_cell_mask(:gyroid; L_cell_mm=8.0, wall_t_mm=1.2, n=16, side=:cold)
    @test size(cold) == (16, 16, 16)
    @test !any(hot .& cold)
    @test 0.2 < count(cold) / 16^3 < 0.5
    @test_throws ArgumentError tpms_cell_mask(:gyroid; L_cell_mm=8.0, wall_t_mm=1.2, n=16, side=:both)

    spec = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2, Q_target_W=5000.0)
    @test_throws ArgumentError solve_compact_hx(spec; friction=:unknown, verbose=false)
    @test_throws ArgumentError solve_compact_hx(spec; friction=:lbm, feedback=false, verbose=false)

    # Coarse LBM settings keep the test short; production defaults are 32³.
    r = solve_compact_hx(spec; friction=:lbm, lbm_grid=20, lbm_warmup=8, lbm_periods=8,
                         samples_per_axis=64, verbose=false)
    @test r.converged && r.status === :converged
    @test r.friction_audit === nothing
    s, lbm = r.sizing, r.friction_correction
    @test s.feasible
    for (side, fl, v, path_mm) in ((lbm.hot, spec.fluid_hot, s.v_hot_m_s, s.L_core_mm),
                                   (lbm.cold, spec.fluid_cold, s.v_cold_m_s, s.L_active_mm + s.R_core_mm/2))
        @test side.settled
        # The LBM finds several times the 1D core friction at Re 1 400–4 000.
        @test side.k > 3
        @test side.k ≈ side.dp_cell_lbm_Pa / side.dp_cell_1d_Pa
        # The sized core drop is exactly the LBM drop per period times the path in periods.
        header = 1.25 * fl.ρ * v^2
        dp = side === lbm.hot ? s.dp_hot_Pa : s.dp_cold_Pa
        @test dp - header ≈ side.dp_cell_lbm_Pa * path_mm / s.L_cell_mm rtol=1e-6
    end
    @test s.dp_hot_Pa > 2 * r.analytical.dp_hot_Pa
    # Every iteration records the friction multipliers it used and measured.
    @test all(h -> hasproperty(h, :lbm), r.history)
end

@testset "Compact HX periodic convection feedback" begin
    # Fixed pitch and radius isolate the effect of convection on the active length.
    spec = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2, R_min_mm=26.0, R_max_mm=26.0,
                         cell_max_mm=8.0)
    opts = (; thermal=:periodic, lbm_grid=16, lbm_warmup=16, lbm_periods=16,
             samples_per_axis=48, verbose=false)
    r = solve_compact_hx(spec; opts...)
    @test r.converged
    if r.converged
        s, t = r.sizing, r.thermal_correction
        @test s.L_core_mm > r.analytical.L_core_mm
        @test first(r.history).checked.Q_W < spec.Q_target_W <= s.Q_W
        @test s.dp_hot_Pa <= spec.dp_max_hot_Pa && s.dp_cold_Pa <= spec.dp_max_cold_Pa
        @test s.h_hot_W_m2K ≈ t.hot.h_W_m2K
        @test s.h_cold_W_m2K ≈ t.cold.h_W_m2K
        @test all(x -> x.converged && x.energy_error < 1e-6, t)
        @test s.Q_W ≈ spec.m_dot_hot_kg_s * spec.fluid_hot.cp * (spec.T_hot_in_K-s.T_hot_out_K)
        @test s.Q_W ≈ spec.m_dot_cold_kg_s * spec.fluid_cold.cp * (s.T_cold_out_K-spec.T_cold_in_K)
        @test s == r.model.sizing && r.verification.leak_free
        @test_throws ArgumentError check_compact_hx_grid(r; n=16)
    end
    failed = solve_compact_hx(spec; opts..., heat_max_iters=1)
    @test failed.status === :heat_unconverged
    @test !failed.converged && failed.sizing === failed.model === nothing
    @test ismissing(failed.thermal_correction.hot.h_W_m2K)
    @test only(failed.history).checked === nothing
    short = solve_compact_hx(spec; opts..., lbm_warmup=1, lbm_periods=2, thermal=:correlation,
                             friction=:lbm, tolerance=100.0)
    @test short.status === :flow_unsettled
    @test !short.converged && short.model === short.sizing === nothing
    @test !short.friction_correction.hot.settled || !short.friction_correction.cold.settled
    @test_throws ArgumentError solve_compact_hx(spec; thermal=:unknown)
    @test_throws ArgumentError solve_compact_hx(spec; thermal=:periodic, friction=:correlation)
    @test_throws ArgumentError solve_compact_hx(spec; thermal=:periodic, feedback=false)
    @test_throws ArgumentError solve_compact_hx(spec; wall_model=:kader)
    @test_throws ArgumentError solve_compact_hx(spec; thermal=:periodic, Pr_t=0)
end

@testset "Periodic corrections stay local to each pitch" begin
    initial = (1.0, 1.0, 1.0, 1.0)
    a = (10.0, 8.0, 0.4, 0.5)
    b = (8.0, 6.0, 0.6, 0.75)
    points = Dict(8.0 => [(18.0, a), (22.0, b)])
    estimate(L, R) = GaSdf._hx_transport_estimate(points, L, R, initial)
    @test estimate(8.0, 20.0) == (9.0, 7.0, 0.5, 0.625)
    @test estimate(8.0, 17.0) == estimate(8.0, 18.0) == a
    @test estimate(8.0, 22.0) == estimate(8.0, 24.0) == b
    @test estimate(9.0, 20.0) == initial
end
