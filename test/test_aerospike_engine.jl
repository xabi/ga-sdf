using Test
using GaSdf

@testset "Regeneratively-Cooled Toroidal Aerospike Engine (Prandtl-Meyer + LPBF)" begin
    spec   = AerospikeSpec()
    sizing = size_aerospike_engine(spec; verbose = true)

    # 1. Angelino Prandtl-Meyer propulsion & regenerative cooling sizing.
    #    The station-by-station cooling march (real CH₄/O₂ properties) finds that both
    #    default coolant loops boil before their outlet: the default design is not
    #    thermally feasible (see test_aerospike_cooling.jl). Geometry still builds.
    @test !sizing.feasible
    @test sizing.cooling.fuel.status === :boiling
    @test sizing.M_exit > 3.0
    @test sizing.Isp_s  > 320.0
    @test sizing.r_base_mm < sizing.r_throat_in_mm < sizing.R_e_mm
    @test sizing.z_tip_mm < 0.0 < sizing.z_throat_in_mm < sizing.z_face_mm < sizing.z_top_mm
    @test sizing.T_wall_cowl_K   > spec.T_wall_max_K              # sonic lip overheats
    @test sizing.dp_regen_Pa     <= spec.dp_regen_max_Pa
    @test sizing.dp_lox_regen_Pa <= spec.dp_regen_max_Pa
    @test isapprox(sizing.m_dot_ox_kg_s / sizing.m_dot_fuel_kg_s, spec.OF_ratio; rtol = 1e-6)

    # 2. Build monolithic 3D SparseGrid
    model = build_aerospike_engine(sizing; resolution = 0.50f0, verbose = true)
    @test length(model.throat_ch_centers) == spec.n_channels
    @test length(model.cowl_ch_centers)   == 2 * spec.n_cowl_pairs
    @test length(model.element_centers)   == spec.n_elements
    @test length(model.bolt_centers)      == spec.n_bolts
    @test sparse_volume_mm3(model.solid)  > 200_000.0

    # 3. End-to-end 3D flood-fill topological & sonic throat verification (BOTH CH₄ spike & LOX cowl!)
    verif = verify_aerospike_engine(model; verbose = true)
    @test verif.throat_unpinched
    @test 0.95 <= verif.throat_area_ratio <= 1.05
    @test verif.fuel_spike_loop_to_plenum
    @test verif.channels_open_throat == spec.n_channels
    @test verif.ox_cowl_loop_to_plenum
    @test verif.cowl_channels_open == 2 * spec.n_cowl_pairs
    @test verif.zero_lox_bypass
    @test verif.fuel_reaches_chamber
    @test verif.ox_reaches_chamber
    @test verif.zero_internal_cross_leak
    @test verif.zero_wall_burn_through
    @test verif.zero_exterior_leak
    @test verif.no_bbox_clipping

    # 4. Native LPBF DFM verification (manifold-down, spike-tip-up: build_dir = -Z)
    dfm = analyze_overhang(model.solid; build_dir = Vec3(0f0, 0f0, -1f0), max_pct = 2.0, verbose = true)
    @test dfm.overhang_pct < 2.0
    @test dfm.severe_pct   < 1.0
    @test dfm.passes
    @test check_build_volume(dfm; machine = :eos_m290).fits
end
