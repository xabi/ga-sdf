using Test
using GaSdf

@testset "Cryogenic properties and station-by-station aerospike cooling" begin
    # CoolProp tables: grid points come back exactly, saturation line, inversion.
    ch4 = cryo_props(:ch4, 4e6, 114.0)
    @test ch4.ρ ≈ 422.625 && ch4.cp ≈ 3452.9
    @test ch4.Pr ≈ ch4.cp * ch4.μ / ch4.k
    @test cryo_saturation(:ch4, 4e6).T_sat ≈ 186.1107
    @test cryo_saturation(:o2, 3e6).T_sat ≈ 141.6948
    @test cryo_saturation(:ch4, 5e6) === nothing                  # supercritical
    @test cryo_critical(:o2).p_crit ≈ 5.04641e6
    h = cryo_props(:o2, 4.2e6, 120.0).h
    @test cryo_temperature(:o2, 4.2e6, h) ≈ 120.0 atol=1e-4
    @test_throws DomainError cryo_temperature(:ch4, 4e6, cryo_saturation(:ch4, 4e6).h_liq + 1.0)
    h_v = cryo_props(:o2, 3.6e6, 180.0).h                        # vapour branch is opt-in
    @test_throws DomainError cryo_temperature(:o2, 3.6e6, h_v)
    @test cryo_temperature(:o2, 3.6e6, h_v; vapour=true) ≈ 180.0 atol=1e-4

    # Real-gas orifice: liquid tends to Bernoulli, gas to the ideal-gas isentrope, then chokes
    liq = cryo_props(:o2, 8e6, 95.0)
    @test cryo_orifice_flow(:o2, liq.h, 8e6, 7.4e6).G ≈ sqrt(2 * liq.ρ * 6e5) rtol=5e-3
    gas = cryo_props(:ch4, 1.4e6, 450.0)
    γ = gas.cp / (gas.cp - R_univ / 0.016043)
    pr = 1.2 / 1.4
    G_ideal = sqrt(2γ / (γ - 1) * gas.ρ * 1.4e6 * (pr^(2 / γ) - pr^((γ + 1) / γ)))
    @test cryo_orifice_flow(:ch4, gas.h, 1.4e6, 1.2e6).G ≈ G_ideal rtol=2e-2
    hot = cryo_props(:ch4, 7.5e6, 430.0)
    sonic = cryo_orifice_flow(:ch4, hot.h, 7.5e6, 3.45e6)
    @test sonic.choked
    @test cryo_orifice_flow(:ch4, hot.h, 7.5e6, 2.0e6).G ≈ sonic.G rtol=2e-2

    # Shared `_trim_orifice` helper: subsonic, sonic, inactive (dp <= 0 / wide), condensing
    tr_sub = GaSdf._trim_orifice(:ch4, 5.344e6, 376.0, 3.45e6, 0.01434, 0.70, 1.265)
    @test tr_sub.active && tr_sub.single_phase && !tr_sub.choked
    @test 0.85 < tr_sub.r_mm < 0.95 && tr_sub.r_mm == tr_sub.r_req_mm
    @test 0.70 * π * (tr_sub.r_mm * 1e-3)^2 * tr_sub.G ≈ 0.01434 rtol=1e-6
    tr_son = GaSdf._trim_orifice(:o2, 7.476e6, 201.3, 3.60e6, 0.0507, 0.70, 1.25)
    @test tr_son.active && tr_son.single_phase && tr_son.choked
    @test 0.85 < tr_son.r_mm < 0.98
    # Isobar-kink regression: dense O₂ sonic peak must match across step counts (n=64 vs n=256)
    h_o2 = cryo_props(:o2, 7.476e6, 201.3).h
    f64  = cryo_orifice_flow(:o2, h_o2, 7.476e6, 3.60e6; n = 64)
    f256 = cryo_orifice_flow(:o2, h_o2, 7.476e6, 3.60e6; n = 256)
    @test f64.choked && f256.choked && isapprox(f64.G, f256.G; rtol = 1e-3)
    tr_cap = GaSdf._trim_orifice(:ch4, 3.46e6, 376.0, 3.45e6, 0.01434, 0.70, 1.265)
    @test !tr_cap.active && tr_cap.single_phase && tr_cap.r_mm == 1.265 && tr_cap.r_req_mm > 1.265
    tr_zero = GaSdf._trim_orifice(:ch4, 3.45e6, 376.0, 3.45e6, 0.01434, 0.70, 1.265)
    @test !tr_zero.active && tr_zero.single_phase && tr_zero.r_mm == 1.265
    tr_neg  = GaSdf._trim_orifice(:ch4, 3.40e6, 376.0, 3.45e6, 0.01434, 0.70, 1.265)
    @test !tr_neg.active && !tr_neg.single_phase
    tr_cond = GaSdf._trim_orifice(:o2, 7.5e6, 150.0, 3.60e6, 0.0507, 0.70, 1.25)
    @test !tr_cond.active && !tr_cond.single_phase

    @test_throws DomainError cryo_props(:ch4, 20e6, 150.0)
    @test_throws ArgumentError cryo_props(:n2, 4e6, 80.0)
    # Liquid side between isobars never blends a vapour row.
    @test cryo_props(:ch4, 4.4e6, 188.0).ρ > 200.0

    # Full Bartz: at the throat it is the simplified form times σ, and σ > 1 on a cold wall.
    args = (3e6, 7.9e-3, 1700.0, 9e-5, 2250.0, 0.72, 3550.0, 1.2)
    h0, Taw0 = bartz_htc(args...)
    b = bartz_htc_local(args...; area_ratio=1.0, M=1.0, T_wall_K=800.0)
    @test b.h_g ≈ h0 * b.σ && b.T_aw ≈ Taw0
    @test b.σ > 1.2
    @test bartz_htc_local(args...; area_ratio=4.0, M=2.5, T_wall_K=800.0).h_g < 0.4 * b.h_g
    @test_throws DomainError bartz_htc_local(args...; area_ratio=0.5, M=1.0, T_wall_K=800.0)

    # Helical wetted-area scaling: tilting channels by cos(β) = ds/dl reduces peak T_wall.
    s_straight = AerospikeSpec(cowl_helix_lip_deg=0.0, cowl_helix_chamber_deg=0.0, p_ox_cool_in_Pa=9.0e6)
    s_helical  = AerospikeSpec(cowl_helix_lip_deg=65.0, cowl_helix_chamber_deg=15.0, p_ox_cool_in_Pa=9.0e6)
    c_straight = size_aerospike_engine(s_straight; verbose=false).cooling.ox
    c_helical  = size_aerospike_engine(s_helical;  verbose=false).cooling.ox
    @test c_helical.T_wall_hot_max_K < c_straight.T_wall_hot_max_K - 250.0

    # Subcritical loops (~4.4 MPa) reach saturation before their outlet.
    a_sub = size_aerospike_engine(AerospikeSpec(p_fuel_cool_in_Pa=4.35e6, p_ox_cool_in_Pa=4.50e6);
                                  verbose=false)
    @test !a_sub.feasible
    @test a_sub.cooling.fuel.status === :boiling && a_sub.cooling.ox.status === :boiling
    @test a_sub.cooling.fuel.min_subcooling_K < 2.0

    # Default design (supercritical full-spike parallel split CH₄ + 1-pass helical LOX cowl)
    # finishes single-phase under 900 K on all branches: check energy balances, Kirchhoff ΔP & monotonicity.
    s = AerospikeSpec()
    a = size_aerospike_engine(s; verbose=false)
    c = a.cooling
    @test a.feasible
    @test a.spec.fluid_fuel.ρ < 450.0                             # real liquid CH₄, not LN2
    @test c.fuel.status === :ok && c.fuel_up.status === :ok && c.fuel_down.status === :ok && c.ox.status === :ok
    @test c.fuel_up.T_wall_hot_max_K   <= s.T_wall_max_K
    @test c.fuel_down.T_wall_hot_max_K <= s.T_wall_max_K
    @test c.ox.T_wall_hot_max_K        <= s.T_wall_max_K
    @test 0.10 < c.fuel_split_dn < 0.55                           # strictly interior to bisection bounds [0.05, 0.65]
    @test c.fuel_split_dp_rel < 1e-3                              # Kirchhoff parallel ΔP residual converged!
    @test isapprox(c.fuel_up.dp_Pa, c.fuel_down.dp_Pa; rtol=1e-3)
    @test first(c.fuel.profile).z_mm < a.z_tip_mm + 2.0           # cools all the way to truncated spike tip!
    # Swirled lip torus periodic azimuthal profile: strictly positive flow & convection around 360°
    ls = c.lip_swirl
    @test ls.v_min_m_s > 10.0 && ls.v_max_m_s > ls.v_min_m_s
    @test ls.h_c_min_rough > ls.h_c_min_smooth > 15_000.0
    @test length(ls.θ_deg) == 21 && ls.θ_deg[1] == 0.0 && isapprox(ls.θ_deg[end], 360.0 / s.n_cowl_downcomers)
    @test all(diff(ls.m_profile_kg_s) .< 0.0) && ls.m_profile_kg_s[end] ≈ ls.m_min_kg_s

    # Energy balance on upper CH₄, lower CH₄, and LOX loops
    m_up = a.m_dot_fuel_kg_s * (1.0 - c.fuel_split_dn)
    pfu0, pfu1 = first(c.fuel_up.profile).p_Pa, last(c.fuel_up.profile).p_Pa
    Δh_fu = cryo_props(:ch4, pfu1, c.fuel_up.T_out_K).h - cryo_props(:ch4, pfu0, c.fuel_up.T_in_K).h
    @test c.Q_fuel_up_W ≈ m_up * Δh_fu rtol=5e-3

    m_dn = a.m_dot_fuel_kg_s * c.fuel_split_dn
    pfd0, pfd1 = first(c.fuel_down.profile).p_Pa, last(c.fuel_down.profile).p_Pa
    Δh_fd = cryo_props(:ch4, pfd1, c.fuel_down.T_out_K).h - cryo_props(:ch4, pfd0, c.fuel_down.T_in_K).h
    @test c.Q_fuel_down_W ≈ m_dn * Δh_fd rtol=5e-3

    m_o_ch = a.m_dot_ox_kg_s / s.n_cowl_channels
    po0, po1 = first(c.ox.profile).p_Pa, last(c.ox.profile).p_Pa
    Δh_o = cryo_props(:o2, po1, c.ox.T_out_K).h - cryo_props(:o2, po0, c.ox.T_in_K).h
    @test c.Q_ox_W ≈ s.n_cowl_channels * m_o_ch * Δh_o rtol=5e-3

    for loop in (c.fuel_up, c.fuel_down, c.ox)
        prof = loop.profile
        @test all(diff([st.T_cool_K for st in prof]) .>= 0)       # coolant only heats up
        # and loses total pressure: static pressure may recover where a channel widens
        p_total = [st.p_Pa + 0.5 * cryo_props(loop.fluid, st.p_Pa, st.T_cool_K).ρ * st.v_m_s^2 for st in prof]
        @test all(diff(p_total) .< 0)
        @test all(st -> st.T_wall_hot_K > st.T_wall_cold_K > st.T_cool_K, prof)
        @test isnan(loop.min_subcooling_K)                        # stays supercritical
    end
end
