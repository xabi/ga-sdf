using Test
using GaSdf

@testset "Regeneratively-Cooled Toroidal Aerospike Engine (Prandtl-Meyer + LPBF)" begin
    spec   = AerospikeSpec()
    sizing = size_aerospike_engine(spec; verbose = true)

    # 1. Angelino Prandtl-Meyer propulsion & supercritical variable-pitch helical cooling sizing (20 bar, sans film)
    @test spec.p_c_Pa == 2.0e6
    @test spec.t_hot_mm == 1.35
    @test spec.t_hot_throat_mm == 1.00
    @test spec.r_spike_throat_fillet_mm == 4.0
    @test spec.dp_regen_max_Pa == 3.5e6
    @test sizing.feasible
    @test sizing.cooling.fuel.status === :ok
    @test sizing.cooling.ox.status   === :ok
    @test sizing.M_exit > 3.0
    @test sizing.Isp_s  > 325.0
    @test 260.0 < sizing.Isp_sl_s < 275.0
    # Lower chamber pressure (20 bar vs 30 bar) trades sea-level adapted Isp for lower heat flux
    s30 = size_aerospike_engine(AerospikeSpec(p_c_Pa = 3.0e6); verbose = false)
    @test sizing.Isp_sl_s < s30.Isp_sl_s - 10.0
    @test sizing.r_base_mm < sizing.r_throat_in_mm < sizing.R_e_mm
    @test sizing.z_tip_mm < 0.0 < sizing.z_throat_tan_mm < sizing.z_throat_in_mm < sizing.z_throat_crest_mm < sizing.z_face_mm < sizing.z_top_mm
    @test sizing.T_wall_hot_K    <= spec.T_wall_max_K
    @test sizing.T_wall_cowl_K   <= spec.T_wall_max_K
    # Smooth-tube JH(0.4) upper bound exceeds 900 K and must remain explicitly visible
    @test sizing.cooling_smooth.fuel.T_wall_hot_max_K > spec.T_wall_max_K
    @test sizing.cooling_smooth.ox.T_wall_hot_max_K   > spec.T_wall_max_K
    @test sizing.dp_regen_Pa     <= spec.dp_regen_max_Pa
    @test sizing.dp_lox_regen_Pa <= spec.dp_regen_max_Pa
    @test isapprox(sizing.m_dot_ox_kg_s / sizing.m_dot_fuel_kg_s, spec.OF_ratio; rtol = 1e-6)
    # Tangential swirled lip torus: strictly non-stagnant around the entire 360° ring
    ls = sizing.cooling.lip_swirl
    @test ls.v_min_m_s > 10.0 && ls.v_max_m_s > ls.v_min_m_s
    @test ls.m_min_kg_s > 0.05 && all(>(0.0), ls.m_profile_kg_s)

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
    @test sizing.cooling.ox.p_out_Pa > 1.15 * p_crit_O2      # stays clear of the critical point

    # Injector sized on the hot gases leaving both jackets, not on cold liquids
    ox, ch4 = sizing.ox_injection, sizing.fuel_injection
    @test 35.0 < ox.ρ < 100.0 && 6.0 < ch4.ρ < 20.0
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
    @test 0.75 < sizing.r_ox_trim_mm      < spec.r_ch_cowl_mm
    @test 0.55 < sizing.r_fuel_up_trim_mm < spec.r_ch_base_mm
    @test 0.90 < sizing.r_fuel_dn_trim_mm < 1.9
    @test spec.n_cowl_channels * spec.Cd_trim * π * (sizing.r_ox_trim_mm * 1e-3)^2      * ot.G  ≈
          sizing.m_dot_ox_kg_s * spec.ox_trim_oversize^2 rtol = 1e-6
    @test spec.n_channels      * spec.Cd_trim * π * (sizing.r_fuel_up_trim_mm * 1e-3)^2 * fut.G ≈
          sizing.m_dot_fuel_kg_s * (1.0 - sizing.cooling.fuel_split_dn) rtol = 1e-6
    @test 6                    * spec.Cd_trim * π * (sizing.r_fuel_dn_trim_mm * 1e-3)^2 * fdt.G ≈
          sizing.m_dot_fuel_kg_s * sizing.cooling.fuel_split_dn rtol = 1e-6
    # A wider printed gap must lower the fuel pressure drop
    wide = size_aerospike_engine(AerospikeSpec(gap_min_mm = 1.6); verbose = false)
    @test wide.gap_fuel_mm == 1.6 && wide.dp_fuel_inj_Pa < 0.5 * sizing.dp_fuel_inj_Pa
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
    @test length(model.lip_jet_centers)      == spec.n_cowl_downcomers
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
    vox_th = GaSdf._aerospike_voxel_throat_area(model)
    @test 0.97 <= vox_th.ratio_to_At <= 1.03
    # Physical minimum web between parallel CH₄ stub rings outside the split torus:
    # ΔP = 0 between upper/lower branches leaving the same 9 MPa torus; local bore hoop
    # stress p·r/t ≈ 9×0.73/1.5 = 4.4 MPa (Lamé ≈ 16 MPa << cold CuCrZr σ_y), so the
    # governing floor is 1.5 mm (≥ 3 voxels at 0.50 mm, ~2 voxels at 0.80 mm, > 2× LPBF min wall).
    @test verif.zero_split_clash
    @test verif.split_min_clearance_mm > 0.3
    @test verif.split_outside_wall_mm >= 1.5
    # Verify across alternative specs that upper/lower CH₄ split stubs stay collision-free & inside torus
    for alt_spec in (AerospikeSpec(p_c_Pa = 3.0e6),
                     AerospikeSpec(spike_split_z_mm = -20.0),
                     AerospikeSpec(spike_split_z_mm = -10.0))
        sa = GaSdf._aerospike_split_clearance(size_aerospike_engine(alt_spec; verbose = false))
        @test sa.ok && sa.n_clashes == 0 && sa.min_wall_outside_torus_mm >= 1.5
        @test sa.upper_in_torus_margin_mm > 0.3 && sa.lower_in_torus_margin_mm > 0.2
    end
    # Direct voxel-grid proof: solid CuCrZr wall ring between upper & lower stubs just outside the split torus
    stg = GaSdf._aerospike_split_torus_geom(sizing, spec)
    r_mid_wall = Float32(stg.r_c + stg.r_tor + 1.5)
    z_mid_wall = Float32(stg.z_sp - 0.5)
    @test all(0:71) do k
        φ = Float32(2π * k / 72)
        sparse_sample(model.solid, Vec3(r_mid_wall * cos(φ), r_mid_wall * sin(φ), z_mid_wall)) < 0f0
    end
    @test verif.fuel_spike_loop_to_plenum
    @test verif.channels_open_throat == spec.n_channels
    @test verif.lower_channels_open  == spec.n_lower_channels
    @test verif.return_risers_open   == 6
    @test verif.ox_cowl_loop_to_plenum
    @test verif.cowl_channels_open == spec.n_cowl_channels
    @test verif.lip_jets_open      == spec.n_cowl_downcomers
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

    # 3b. 3D metal temperature on the same voxels (rough channels, 25 % plume assumption)
    # LOX temperatures of the 1D sizing; solved on ±30° and read strictly on |θ| ≤ 22.5°
    map = aerospike_temperature_map(model; couple_lox = false, verbose = true)
    @test map.converged && map.energy_error < 1e-4 && map.n_unanchored < 1e-4 * map.n_solid
    @test map.read_energy_error < 0.03
    @test map.sector_half_deg == 30.0
    @test map.passes && map.over_mm2 == 0
    @test map.T_max_K == map.parts[:spike_upper].T_K
    @test 815 < map.T_max_K < 880                       # rounded ridge; the sharp one gives > 1000 K
    @test map.parts[:spike_lower].T_K < 780             # 5.5 mm split-torus band (well below 900 K)
    ridge = map.parts[:spike_upper].point
    @test 90 < hypot(ridge[1], ridge[2]) < 95 && 0 < ridge[3] < 8
    @test all(q -> abs(rad2deg(atan(q.point[2], q.point[1]))) <= 23.0, values(map.parts))
    @test 760 < map.parts[:lip].T_K < 840
    @test map.read_heat_in_W ≈ (sizing.cooling.Q_fuel_W + sizing.cooling.Q_ox_W) / 8 rtol = 0.25
    @test map.lox.trim_flow_ratio ≈ spec.ox_trim_oversize^2 rtol = 1e-3
    @test map.lox.p_out_Pa == map.lox.sizing_p_out_Pa
    mktempdir() do dir
        info = export_aerospike_temperature(map, model, joinpath(dir, "T.vtu"))
        @test info.n_tris > 10_000
    end
    surface = WallTemperature(map)
    @test all(w -> sparse_sample(surface, Vec3(model.solid.xs[w.open[1]], model.solid.ys[w.open[2]],
                                               model.solid.zs[w.open[3]])) > 0, map.walls[1:97:end])

    # 3c. Coupled map: the LOX fed at the lip keeps its pressure and the exit trims pass
    # the nominal flow. The former full-height downcomers took 260 kW and passed 23 %.
    coarse = build_aerospike_engine(sizing; resolution = 0.8f0, verbose = false)
    warm = aerospike_temperature_map(coarse; verbose = false)
    @test warm.converged && warm.lox.coupled && warm.passes
    @test warm.lox.Q_W.collector + warm.lox.Q_W.jets ≈ spec.Q_ox_feed_W rtol = 0.15
    @test warm.lox.Q_W.torus ≈ spec.Q_ox_torus_W rtol = 0.25
    @test warm.lox.p_out_Pa ≈ warm.lox.sizing_p_out_Pa rtol = 0.05
    @test 1.10 < warm.lox.trim_flow_ratio < 1.25
    @test warm.parts[:lip].T_K < 850
    # Hot gas on the flat rim of the collector is the open risk: hotter lip, less flow.
    # The oversized trims still pass the nominal flow in that severe case.
    rim = aerospike_temperature_map(coarse; rim_plume = 0.25, verbose = false)
    @test rim.converged && rim.passes
    @test rim.parts[:lip].T_K > warm.parts[:lip].T_K + 40
    @test 0.98 < rim.lox.trim_flow_ratio < warm.lox.trim_flow_ratio - 0.1
    # An insulating tile (C/C, 5 W/m·K through 3 mm) on that rim restores the margin.
    tiled = aerospike_temperature_map(coarse; rim_plume = 0.25, verbose = false,
                                      rim_tile = (; t_mm = 3, k_W_mK = 5, R_contact = 2e-4))
    @test tiled.passes && tiled.parts[:lip].T_K < rim.parts[:lip].T_K - 30
    @test 2000 < tiled.tile.T_hot_max_K < 2700 && tiled.tile.T_back_max_K < 700
    @test 20e3 < tiled.tile.heat_W < 45e3
    @test_throws ArgumentError aerospike_temperature_map(coarse; rim_tile = (; t_mm = 3, k_W_mK = 5, R_contact = 0.0))
    @test_throws ArgumentError aerospike_temperature_map(coarse; sector_half_deg = 20.0)
    # Enlarged-sector margin check: widening solved cuts from ±30° to ±34° moves lip & ridge < 2 K;
    # on coarse 0.80 mm voxels, cowl at z≈82-87 mm drops -50.7 K from ±22.5°→±30°, -4.0 K from ±30°→±34°
    # and -0.07 K from ±34°→±38° (kept < 5 K here to stay fast on coarse grids).
    m30 = aerospike_temperature_map(coarse; couple_lox = false, sector_half_deg = 30.0, verbose = false)
    m34 = aerospike_temperature_map(coarse; couple_lox = false, sector_half_deg = 34.0, verbose = false)
    @test m30.converged && m34.converged
    @test abs(m34.parts[:lip].T_K         - m30.parts[:lip].T_K)         < 2.0
    @test abs(m34.parts[:spike_upper].T_K - m30.parts[:spike_upper].T_K) < 2.0
    @test abs(m34.parts[:cowl].T_K        - m30.parts[:cowl].T_K)        < 5.0
    # The tile law: same flux through gas film and tile, no effect without resistance.
    @test_throws ErrorException AerospikeSpec(ox_trim_oversize = 0.9)
    wide = size_aerospike_engine(AerospikeSpec(ox_trim_oversize = 1.3); verbose = false)
    @test wide.r_ox_trim_mm == wide.spec.r_ch_cowl_mm && !wide.ox_trim.active   # capped by the channel
    gas = WallLaw(2000.0, 3300.0)
    bare, shield = GaSdf._shielded_law(gas, 1e-9), GaSdf._shielded_law(gas, 1e-3)
    @test GaSdf._wall_value(bare.h, 600.0) ≈ 2000.0 rtol = 1e-3
    @test GaSdf._wall_value(shield.h, 600.0) ≈ 1 / (1 / 2000.0 + 1e-3) rtol = 1e-6

    # 4. Native LPBF DFM verification (manifold-down, spike-tip-up: build_dir = -Z)
    # The ±Y LOX ports (Y ≈ 258 mm) exceed EOS M290 (250 mm); SLM 280 fits
    dfm = analyze_overhang(model.solid; build_dir = Vec3(0f0, 0f0, -1f0), max_pct = 2.0, verbose = true)
    @test dfm.overhang_pct < 2.0
    @test dfm.severe_pct   < 1.0
    @test dfm.passes
    @test !check_build_volume(dfm; machine = :eos_m290).fits
    @test check_build_volume(dfm; machine = :slm_280).fits
    @test check_build_volume(dfm; machine = :velo3d_sapphire).fits
    @test check_build_volume(dfm; machine = :eos_m400).fits
end
