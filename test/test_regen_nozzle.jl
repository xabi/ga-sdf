using Test
using GaSdf

@testset "Regeneratively-Cooled Bell Rocket Nozzle (Bartz + PGA Helical Channels + Zero Leak)" begin
    spec = RegenNozzleSpec(
        thrust_N        = 10_000.0,
        p_c_Pa          = 3.0e6,
        expansion_ratio = 6.0,
        spiral_turns    = 0.45,
        coolant         = fluid(:ln2),
        λ_wall_W_mK     = 320.0,
    )

    # 1. Coupled propulsion + thermal + hydraulic sizing
    sizing = size_regen_nozzle(spec; verbose=true)
    @test sizing.feasible
    @test sizing.R_chamber_mm > sizing.R_throat_mm
    @test sizing.R_exit_mm    > sizing.R_throat_mm
    @test sizing.T_wall_hot_K <= spec.T_wall_max_K
    @test sizing.dp_Pa        <= spec.dp_max_Pa
    @test sizing.rib_throat_mm >= spec.rib_min_mm
    @test sizing.n_channels >= 8
    @test sizing.h_g_W_m2K > 1_000.0
    @test sizing.h_cool_W_m2K > 5_000.0

    # 2. Build 3D SparseGrid geometry with PGA helical channels + toroidal manifolds
    model = build_regen_nozzle(sizing; resolution=0.40f0, verbose=true)
    @test length(model.throat_ch_centers) == sizing.n_channels
    @test length(model.bolt_centers) == spec.n_bolts
    @test sparse_volume_mm3(model.solid) > 20_000.0

    # 3. 3D flood-fill verification: continuity + zero burn-through + 100% throat channels open
    topo = verify_nozzle_cooling(model; verbose=true)
    @test topo.coolant_connected
    @test topo.zero_hot_gas_leak
    @test topo.zero_exterior_leak
    @test topo.channels_open_throat == sizing.n_channels
    @test topo.coolant_voxels > 10_000
end
