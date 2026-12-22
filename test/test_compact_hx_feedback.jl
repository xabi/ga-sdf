using Test
using GaSdf

@testset "Compact HX geometry feedback" begin
    for tpms in (:schwartz_d, :gyroid)
        @testset "$tpms" begin
            spec = CompactHXSpec(; tpms, wall_t_mm=1.2)
            initial = size_compact_hx(spec; verbose=false)
            r = solve_compact_hx(spec; verbose=false)
            @test r.status === :converged
            @test r.converged
            @test 1 < r.iterations == length(r.history) <= 20
            @test r.analytical == initial == first(r.history).proposed
            @test initial.feasible
            @test first(r.history).checked.Q_W < spec.Q_target_W
            @test last(r.history).residual <= 0.01
            s = r.sizing
            @test s == last(r.history).checked == r.model.sizing
            @test s.feasible && s.Q_W >= spec.Q_target_W
            @test s.dp_hot_Pa <= spec.dp_max_hot_Pa
            @test s.dp_cold_Pa <= spec.dp_max_cold_Pa
            @test s.Dh_mm >= spec.Dh_min_mm
            @test s.core_vol_cm3 > initial.core_vol_cm3
            @test r.verification.hot_connected && r.verification.cold_connected
            @test r.verification.leak_free

            # Independently reconstruct hydraulic diameter and thermal resistance.
            m = measure_tpms_cell(s)
            wet = (m.a_hot_m2_m3 + m.a_cold_m2_m3) / 2
            @test s.porosity_fluid ≈ m.porosity_total / 2
            @test s.Dh_mm ≈ 4e3 * s.porosity_fluid / wet
            V = π * s.R_core_mm^2 * s.L_active_mm * 1e-9
            @test s.A_heat_m2 ≈ m.a_mid_m2_m3 * V
            resistance = (1/s.h_hot_W_m2K + 1/s.h_cold_W_m2K) / (wet * V) +
                         spec.wall_t_mm * 1e-3 / (spec.k_wall_W_mK * s.A_heat_m2)
            @test s.U_W_m2K * s.A_heat_m2 ≈ 1/resistance
            @test s.Q_W ≈ spec.m_dot_hot_kg_s * spec.fluid_hot.cp * (spec.T_hot_in_K - s.T_hot_out_K)
        end
    end

    spec = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2)
    baseline = solve_compact_hx(spec; feedback=false, verbose=false)
    @test baseline.status === :analytical
    @test baseline.sizing == size_compact_hx(spec; verbose=false)
    @test isempty(baseline.history)

    # Even a loose residual tolerance cannot waive the heat duty constraint.
    short = solve_compact_hx(spec; max_iterations=1, tolerance=1.0, verbose=false)
    @test short.status === :max_iterations && !short.converged
    @test short.iterations == 1
    @test short.sizing === short.model === short.verification === nothing
    @test !only(short.history).checked.feasible

    # A grid too coarse to resolve the wall must not report success.
    coarse = @test_logs (:warn, r"1D friction law") (:warn, r"TPMS sheet may alias") solve_compact_hx(
        spec; resolution=1.5, samples_per_axis=64, verbose=false)
    @test coarse.status === :topology_failed && !coarse.converged
    @test coarse.friction_audit.hot.status === :out_of_range
    @test coarse.sizing.feasible && !coarse.verification.leak_free

    # A binding Dh limit makes the search select and remeasure an interior pitch.
    constrained = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2, Dh_min_mm=3.8)
    r = solve_compact_hx(constrained; samples_per_axis=48, tolerance=1e-4, verbose=false)
    @test r.converged && r.iterations >= 3
    @test r.sizing.L_cell_mm != r.analytical.L_cell_mm
    @test r.sizing.Dh_mm >= 3.8
    @test last(r.history).cell == measure_tpms_cell(r.sizing; samples_per_axis=48)

    # A fixed pitch rejected analytically can still pass the measured Dh limit.
    fixed = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2, cell_max_mm=8.0, Dh_min_mm=3.0)
    recovered = solve_compact_hx(fixed; samples_per_axis=64, verbose=false)
    @test recovered.analytical === nothing
    @test recovered.converged && recovered.sizing.Dh_mm >= 3.0
    for impossible in (CompactHXSpec(cell_max_mm=8.0, Dh_min_mm=50.0),
                       CompactHXSpec(cell_max_mm=8.0, Q_target_W=1e6))
        fail = solve_compact_hx(impossible; samples_per_axis=32, verbose=false)
        @test fail.status === :infeasible && !fail.converged
        @test fail.sizing === fail.model === nothing
    end
    @test_throws ArgumentError solve_compact_hx(spec; max_iterations=0)
    @test_throws ArgumentError solve_compact_hx(spec; tolerance=-0.1)
    @test_throws ArgumentError solve_compact_hx(spec; resolution=0)
    @test_throws ArgumentError solve_compact_hx(spec; samples_per_axis=1)
end
