using Test
using GaSdf

@testset "Compact TPMS Heat Exchanger (Coupled Physics + Zero-Leak Topology)" begin
    for tpms_kind in (:schwartz_d, :gyroid)
        @testset "TPMS = $tpms_kind" begin
            spec = CompactHXSpec(
                Q_target_W      = 5_000.0,
                fluid_hot       = fluid(:water_80C),
                T_hot_in_K      = 353.15,
                m_dot_hot_kg_s  = 0.12,
                dp_max_hot_Pa   = 25_000.0,
                fluid_cold      = fluid(:water_20C),
                T_cold_in_K     = 293.15,
                m_dot_cold_kg_s = 0.12,
                dp_max_cold_Pa  = 25_000.0,
                k_wall_W_mK     = 167.0,
                tpms            = tpms_kind,
                wall_t_mm       = 1.2,
                shell_t_mm      = 2.5,
            )

            # 1. Physics sizing checks
            sizing = size_compact_hx(spec; verbose=false)
            @test sizing.feasible
            @test sizing.Q_W >= spec.Q_target_W
            @test sizing.dp_hot_Pa  <= spec.dp_max_hot_Pa
            @test sizing.dp_cold_Pa <= spec.dp_max_cold_Pa
            @test sizing.Dh_mm >= spec.Dh_min_mm

            # Energy conservation: Q_hot == Q_cold == Q_W
            Q_hot  = spec.m_dot_hot_kg_s  * spec.fluid_hot.cp  * (spec.T_hot_in_K - sizing.T_hot_out_K)
            Q_cold = spec.m_dot_cold_kg_s * spec.fluid_cold.cp * (sizing.T_cold_out_K - spec.T_cold_in_K)
            @test isapprox(Q_hot,  sizing.Q_W; rtol=1e-6)
            @test isapprox(Q_cold, sizing.Q_W; rtol=1e-6)
            @test sizing.T_hot_out_K > spec.T_cold_in_K
            @test sizing.T_cold_out_K < spec.T_hot_in_K

            # 2. Build 3D SparseGrid geometry
            model = build_compact_hx(sizing; resolution=0.6f0, verbose=false)
            @test sparse_volume_mm3(model.solid) > 5_000.0
            @test occupancy(model.solid) < 0.75

            # 3. 3D Voxel flood-fill topological separation (ZERO LEAK!)
            topo = verify_hx_separation(model; verbose=true)
            @test topo.hot_connected
            @test topo.cold_connected
            @test topo.leak_free
            @test topo.hot_voxels  > 2_000
            @test topo.cold_voxels > 2_000
        end
    end
end
