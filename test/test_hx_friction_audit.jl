using Test
using GaSdf

@testset "Compact HX friction audit against the periodic LBM study" begin
    # Inside the LBM fit (gyroid, 35 ≤ Re ≤ 105, 0.025 ≤ t/L ≤ 0.15) the 1D core
    # law underestimates the Darcy factor by about 3.6× (validation/lbm/friction.md).
    c = GaSdf._hx_friction_check(:gyroid, 65.0, 0.05)
    @test c.covered && c.status === :lbm_fit
    @test c.f_lbm ≈ gyroid_lbm_friction(65.0, 0.05)
    @test c.f_1d ≈ 48/65 + 1.65*65^-0.18
    @test c.f_lbm / c.f_1d ≈ 3.61 rtol=0.01

    out = GaSdf._hx_friction_check(:gyroid, 1424.0, 0.15)
    @test !out.covered && out.status === :out_of_range && ismissing(out.f_lbm)
    @test GaSdf._hx_friction_check(:gyroid, 65.0, 0.2).status === :out_of_range
    @test GaSdf._hx_friction_check(:schwartz_d, 65.0, 0.05).status === :no_data

    # The 5 kW design runs at Re 1424 / 4030: its 1D pressure drops are unvalidated.
    spec = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2, Q_target_W=5000.0)
    s = @test_logs (:warn, r"not validated") match_mode=:any size_compact_hx(spec; verbose=false)
    a = audit_hx_friction(s)
    @test !a.covered
    @test a.hot.status === :out_of_range && a.cold.status === :out_of_range
    @test a.wall_ratio ≈ 1.2 / s.L_cell_mm
    @test ismissing(a.hot.dp_lbm_Pa) && ismissing(a.hot.within_budget)
    @test a.hot.dp_1d_Pa == s.dp_hot_Pa

    # A low-flow gyroid inside the fit: LBM-corrected drop replaces only the core part.
    low = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2, Q_target_W=300.0,
                        m_dot_hot_kg_s=0.004, m_dot_cold_kg_s=0.004)
    sl = size_compact_hx(low; verbose=false)
    al = audit_hx_friction(sl)
    for (side, fl, v, Re) in ((al.hot, low.fluid_hot, sl.v_hot_m_s, sl.Re_hot),
                              (al.cold, low.fluid_cold, sl.v_cold_m_s, sl.Re_cold))
        35 <= Re <= 105 || continue
        @test side.covered
        header = 1.25 * fl.ρ * v^2
        @test side.dp_lbm_Pa ≈ header + (side.dp_1d_Pa - header) * side.f_lbm / side.f_1d
        @test side.dp_lbm_Pa > 3 * (side.dp_1d_Pa - header)
        @test side.within_budget == (side.dp_lbm_Pa <= side.dp_max_Pa)
    end
    @test any(x -> x.covered, (al.hot, al.cold))
    @test_logs (:warn, r"underestimate") match_mode=:any GaSdf._warn_hx_friction(sl)
end
