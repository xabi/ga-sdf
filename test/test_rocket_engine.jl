using Test
using GaSdf

@testset "Monolithic Integrated Methalox Rocket Engine (Regen Nozzle + Swirl Injector)" begin
    spec = RocketEngineSpec(
        thrust_N     = 10_000.0,
        p_c_Pa       = 3.0e6,
        OF_ratio     = 3.2,
        n_elements   = 7,
        spiral_turns = 0.45,
    )

    # 1. Unified propulsion + regen cooling + injector sizing
    sizing = size_rocket_engine(spec; verbose=true)
    @test sizing.nozzle.feasible
    @test sizing.nozzle.T_wall_hot_K <= spec.T_wall_max_K
    @test sizing.nozzle.dp_Pa        <= spec.dp_regen_max_Pa
    @test isapprox(sizing.m_dot_ox_kg_s / sizing.m_dot_fuel_kg_s, spec.OF_ratio; rtol=1e-6)
    @test sizing.R_fuel_plenum_mm > sizing.nozzle.R_chamber_mm + spec.t_hot_mm
    @test sizing.swirl_number > 0.3
    @test sizing.feasible
    @test spec.fluid_fuel.ρ < 450.0                    # liquid CH₄, not LN₂
    @test sizing.ρ_fuel_inj_kg_m3 < 0.2 * spec.fluid_fuel.ρ   # injected hot after the jacket
    @test sizing.dp_fuel_trim_Pa >= 0.0
    @test sizing.dp_fuel_total_Pa ≈
          sizing.nozzle.dp_Pa + sizing.dp_fuel_trim_Pa + sizing.dp_fuel_inj_Pa
    ft = sizing.fuel_trim
    @test ft.active && ft.single_phase && !ft.choked
    @test 0.80 < sizing.r_fuel_trim_mm < sizing.nozzle.r_ch_max_mm
    A_ft = π * (sizing.r_fuel_trim_mm * 1e-3)^2
    @test sizing.nozzle.n_channels * spec.Cd_trim * A_ft * ft.G ≈ sizing.m_dot_fuel_kg_s rtol=1e-6

    # 2. Build monolithic 3D SparseGrid
    model = build_rocket_engine(sizing; resolution=0.45f0, verbose=true)
    @test length(model.throat_ch_centers) == sizing.nozzle.n_channels
    @test length(model.trim_ch_centers)   == sizing.nozzle.n_channels
    @test length(model.element_centers) == spec.n_elements
    @test length(model.bolt_centers) == spec.n_bolts
    @test sparse_volume_mm3(model.solid) > 100_000.0

    # 3. End-to-end 3D flood-fill safety & flow continuity verification
    safety = verify_rocket_engine(model; verbose=true)
    @test safety.fuel_regen_to_plenum
    @test safety.channels_open_throat == sizing.nozzle.n_channels
    @test safety.trim_orifices_open   == sizing.nozzle.n_channels
    # Verify the narrowed throat is physically carved (SDF at center < upstream channel radius)
    sdf_trim = model.solid[GaSdf._world_to_idx(model.solid, model.trim_ch_centers[1])...]
    @test 0.4 * sizing.r_fuel_trim_mm < sdf_trim < sizing.nozzle.r_ch_max_mm
    @test safety.fuel_reaches_chamber
    @test safety.ox_reaches_chamber
    @test safety.zero_internal_cross_leak
    @test safety.zero_wall_burn_through
    @test safety.zero_exterior_leak

    # 4. Native LPBF metal 3D-printing DFM verification (self-supporting + EOS M290 envelope)
    dfm = analyze_overhang(model.solid; build_dir=Vec3(0f0, 0f0, 1f0), max_pct=2.0, verbose=true)
    @test dfm.overhang_pct < 2.0
    @test dfm.severe_pct   < 1.0
    @test dfm.passes
    @test check_build_volume(dfm; machine=:eos_m290).fits
end
