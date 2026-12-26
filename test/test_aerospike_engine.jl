using Test
using GaSdf

@testset "Regeneratively-Cooled Toroidal Aerospike Engine (Prandtl-Meyer + LPBF)" begin
    spec   = AerospikeSpec()
    sizing = size_aerospike_engine(spec; verbose = true)

    # 1. Angelino Prandtl-Meyer propulsion & supercritical variable-pitch helical cooling sizing
    @test sizing.feasible
    @test sizing.cooling.fuel.status === :ok
    @test sizing.cooling.ox.status   === :ok
    @test sizing.M_exit > 3.0
    @test sizing.Isp_s  > 320.0
    @test sizing.r_base_mm < sizing.r_throat_in_mm < sizing.R_e_mm
    @test sizing.z_tip_mm < 0.0 < sizing.z_throat_in_mm < sizing.z_face_mm < sizing.z_top_mm
    @test sizing.T_wall_hot_K    <= spec.T_wall_max_K
    @test sizing.T_wall_cowl_K   <= spec.T_wall_max_K
    @test sizing.dp_regen_Pa     <= spec.dp_regen_max_Pa
    @test sizing.dp_lox_regen_Pa <= spec.dp_regen_max_Pa
    @test isapprox(sizing.m_dot_ox_kg_s / sizing.m_dot_fuel_kg_s, spec.OF_ratio; rtol = 1e-6)

    # Cooling march: the narrow flux peak at the sonic throat must be resolved, and the
    # subsonic area seen by the spike must join the sonic line continuously.
    @test sizing.T_wall_hot_K <= spec.T_wall_max_K - 20.0
    c_star = spec.p_c_Pa * sizing.A_throat_mm2 * 1e-6 / sizing.m_dot_tot_kg_s
    fine = GaSdf.aerospike_cooling(sizing, spec, c_star; n_stations = 1920)
    @test isapprox(fine.fuel.T_wall_hot_max_K, sizing.T_wall_hot_K; atol = 5.0)
    @test isapprox(fine.ox.T_wall_hot_max_K, sizing.T_wall_cowl_K; atol = 5.0)
    @test isapprox(fine.fuel.dp_Pa, sizing.dp_regen_Pa; rtol = 0.01)
    @test isapprox(GaSdf._aerospike_subsonic_area(sizing, true)(sizing.z_throat_in_mm), 1.0; atol = 0.02)
    p_crit_O2 = 5.043e6
    @test sizing.cooling.ox.p_out_Pa > 1.1 * p_crit_O2       # stays clear of the critical point

    # Injector sized on the hot gases leaving both jackets, not on cold liquids
    ox, ch4 = sizing.ox_injection, sizing.fuel_injection
    @test 60.0 < ox.ρ < 150.0 && 10.0 < ch4.ρ < 25.0
    @test ox.T_K < sizing.cooling.ox.T_out_K - 10.0           # throttling cools the oxygen
    @test cryo_props(:o2, spec.p_c_Pa + sizing.dp_ox_Pa, ox.T_K).h ≈
          cryo_props(:o2, sizing.cooling.ox.p_out_Pa, sizing.cooling.ox.T_out_K).h rtol = 1e-4
    @test sizing.dp_ox_Pa       ≈ spec.dp_frac_ox * spec.p_c_Pa       rtol = 1e-3
    @test sizing.dp_fuel_inj_Pa ≈ spec.dp_frac_fuel_inj * spec.p_c_Pa rtol = 1e-3
    @test !ox.choked && !ch4.choked
    A_ox   = π * sizing.r_ox_mm^2 * 1e-6
    A_fuel = π * (sizing.r_fuel_out_mm^2 - sizing.r_post_out_mm^2) * 1e-6
    @test spec.n_elements * spec.Cd_ox   * A_ox   * ox.ρ_exit  * ox.v_m_s  ≈ sizing.m_dot_ox_kg_s   rtol = 1e-3
    @test spec.n_elements * spec.Cd_fuel * A_fuel * ch4.ρ_exit * ch4.v_m_s ≈ sizing.m_dot_fuel_kg_s rtol = 1e-3
    @test sizing.dp_ox_trim_Pa > 0.0 && sizing.dp_fuel_trim_Pa > 0.0
    # Sonic channel-exit trim orifices sized on real-gas expansion for all 3 outlet sets
    ot, fut, fdt = sizing.ox_trim, sizing.fuel_up_trim, sizing.fuel_dn_trim
    @test ot.active  && ot.single_phase  && ot.choked
    @test fut.active && fut.single_phase && fut.choked
    @test fdt.active && fdt.single_phase && fdt.choked
    @test 0.80 < sizing.r_ox_trim_mm      < spec.r_ch_cowl_mm
    @test 0.60 < sizing.r_fuel_up_trim_mm < spec.r_ch_base_mm
    @test 0.90 < sizing.r_fuel_dn_trim_mm < 1.9
    @test spec.n_cowl_channels * spec.Cd_trim * π * (sizing.r_ox_trim_mm * 1e-3)^2      * ot.G  ≈
          sizing.m_dot_ox_kg_s rtol = 1e-6
    @test spec.n_channels      * spec.Cd_trim * π * (sizing.r_fuel_up_trim_mm * 1e-3)^2 * fut.G ≈
          sizing.m_dot_fuel_kg_s * (1.0 - sizing.cooling.fuel_split_dn) rtol = 1e-6
    @test 6                    * spec.Cd_trim * π * (sizing.r_fuel_dn_trim_mm * 1e-3)^2 * fdt.G ≈
          sizing.m_dot_fuel_kg_s * sizing.cooling.fuel_split_dn rtol = 1e-6
    # A wider printed gap must lower the fuel pressure drop
    wide = size_aerospike_engine(AerospikeSpec(gap_min_mm = 1.2); verbose = false)
    @test wide.gap_fuel_mm == 1.2 && wide.dp_fuel_inj_Pa < 0.5 * sizing.dp_fuel_inj_Pa
    # Oxygen leaving the jacket too cold would condense in the throttle: no crash, infeasible
    cold = (status = :ok, p_out_Pa = 7.5e6, T_out_K = 150.0)
    @test !GaSdf._injector_supply(:o2, cold, spec.fluid_ox, spec.p_c_Pa, sizing.dp_ox_Pa).single_phase
    # A boiling jacket falls back to the liquid state and stays infeasible
    @test !size_aerospike_engine(AerospikeSpec(p_ox_cool_in_Pa = 5.2e6); verbose = false).feasible

    # 2. Build monolithic 3D SparseGrid
    model = build_aerospike_engine(sizing; resolution = 0.50f0, verbose = true)
    @test length(model.throat_ch_centers)    == spec.n_channels
    @test length(model.lower_ch_centers)     == spec.n_lower_channels
    @test length(model.return_riser_centers) == 6
    @test length(model.cowl_ch_centers)      == spec.n_cowl_channels
    @test length(model.ox_trim_centers)      == spec.n_cowl_channels
    @test length(model.fuel_up_trim_centers) == spec.n_channels
    @test length(model.fuel_dn_trim_centers) == 6
    @test length(model.element_centers)   == spec.n_elements
    @test length(model.bolt_centers)      == spec.n_bolts
    @test sparse_volume_mm3(model.solid)  > 200_000.0

    # 3. End-to-end 3D flood-fill topological & sonic throat verification (BOTH CH₄ spike & LOX cowl!)
    verif = verify_aerospike_engine(model; verbose = true)
    @test verif.throat_unpinched
    @test 0.95 <= verif.throat_area_ratio <= 1.05
    @test verif.fuel_spike_loop_to_plenum
    @test verif.channels_open_throat == spec.n_channels
    @test verif.lower_channels_open  == spec.n_lower_channels
    @test verif.return_risers_open   == 6
    @test verif.ox_cowl_loop_to_plenum
    @test verif.cowl_channels_open == spec.n_cowl_channels
    @test verif.ox_trim_open       == spec.n_cowl_channels
    @test verif.fuel_up_trim_open  == spec.n_channels
    @test verif.fuel_dn_trim_open  == 6
    # Verify all 3 narrowed throats are physically carved (SDF at center < upstream channel radius)
    @test 0.4 * sizing.r_ox_trim_mm      < model.solid[GaSdf._world_to_idx(model.solid, model.ox_trim_centers[1])...]      < spec.r_ch_cowl_mm
    @test 0.4 * sizing.r_fuel_up_trim_mm < model.solid[GaSdf._world_to_idx(model.solid, model.fuel_up_trim_centers[1])...] < spec.r_ch_base_mm
    @test 0.4 * sizing.r_fuel_dn_trim_mm < model.solid[GaSdf._world_to_idx(model.solid, model.fuel_dn_trim_centers[1])...] < 1.9
    @test verif.ox_elements_open   == spec.n_elements
    @test verif.fuel_elements_open == spec.n_elements
    @test verif.zero_lox_bypass
    @test verif.fuel_reaches_chamber
    @test verif.ox_reaches_chamber
    @test verif.zero_internal_cross_leak
    @test verif.zero_wall_burn_through
    @test verif.zero_exterior_leak
    @test verif.zero_pocket_leak
    @test verif.pockets_depowderable
    @test verif.no_bbox_clipping

    # 4. Native LPBF DFM verification (manifold-down, spike-tip-up: build_dir = -Z)
    dfm = analyze_overhang(model.solid; build_dir = Vec3(0f0, 0f0, -1f0), max_pct = 2.0, verbose = true)
    @test dfm.overhang_pct < 2.0
    @test dfm.severe_pct   < 1.0
    @test dfm.passes
    @test check_build_volume(dfm; machine = :eos_m290).fits
end
