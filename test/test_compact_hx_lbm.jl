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
