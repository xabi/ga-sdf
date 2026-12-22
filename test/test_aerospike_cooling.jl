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

    # Default design: both coolants reach saturation (subcritical loops at ~4.3 MPa).
    a = size_aerospike_engine(AerospikeSpec(); verbose=false)
    @test !a.feasible
    @test a.cooling.fuel.status === :boiling && a.cooling.ox.status === :boiling
    @test a.cooling.fuel.min_subcooling_K < 2.0
    @test a.spec.fluid_fuel.ρ < 450.0                             # real liquid CH₄, not LN2

    # Supercritical loops finish single-phase: check the march's energy balance.
    s = AerospikeSpec(p_fuel_cool_in_Pa=8e6, p_ox_cool_in_Pa=8e6, dp_regen_max_Pa=3e6)
    c = size_aerospike_engine(s; verbose=false).cooling
    @test c.fuel.status === :ok && c.ox.status === :ok
    m_ch = (size_aerospike_engine(s; verbose=false).m_dot_fuel_kg_s) / s.n_channels
    Δh = cryo_props(:ch4, c.fuel.p_out_Pa, c.fuel.T_out_K).h - cryo_props(:ch4, c.fuel.p_in_Pa, c.fuel.T_in_K).h
    @test c.Q_fuel_W ≈ s.n_channels * m_ch * Δh rtol=1e-4
    prof = c.fuel.profile
    @test all(diff([st.T_cool_K for st in prof]) .>= 0)          # coolant only heats up
    @test all(diff([st.p_Pa for st in prof]) .< 0)               # and loses pressure
    @test all(st -> st.T_wall_hot_K > st.T_wall_cold_K > st.T_cool_K, prof)
    @test isnan(c.fuel.min_subcooling_K)                          # never subcritical
    # The LOX hairpin passes each wall station twice (DOWN then UP).
    @test length(c.ox.profile) == 2 * (length(c.ox.profile) ÷ 2)
end
