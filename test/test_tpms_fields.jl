using Test, GaSdf
include(joinpath(@__DIR__, "..", "examples", "demo_tpms_fields.jl"))

@testset "Temperature-guided gyroid wall" begin
    (; before, after, hot) = TPMSFields.run_demo()
    @test before.mask == tpms_cell_mask(:gyroid; L_cell_mm=8, wall_t_mm=1.2, n=32)
    @test count(after.mask) < count(before.mask)
    @test all(after.mask .<= before.mask)
    @test !after.mask[before.target]
    @test all(I -> before.grid[Tuple(I)...] == after.grid[Tuple(I)...], findall(hot))
    for r in (before, after)
        @test r.flow.converged && r.heat.converged
        @test r.heat.energy_error < 1e-6
        @test r.flow.flow_m3_s ≈ TPMSFields.FLOW rtol=1e-6
        @test r.heat.flow_m3_s ≈ r.flow.flow_m3_s
        @test field_stats(r.velocity; mask=r.mask).mean[3] ≈ r.flow.mean_z_m_s
        @test field_stats(r.T; mask=r.mask).count == length(r.flow.sites)
        @test all(TPMSFields.wall_T(r.grid,I) - r.T[I] ≈ r.heat.deficit_K[j]
                  for (j,I) in enumerate(r.flow.sites))
        @test r.conductance_W_K ≈ r.heat.heat_W / r.heat.bulk_deficit_K
    end
    @test after.flow.dp_Pa > before.flow.dp_Pa
    @test after.heat.bulk_deficit_K < before.heat.bulk_deficit_K
    @test after.conductance_W_K > before.conductance_W_K

    # An artificial breach into the unchanged hot side must stop the demo.
    damaged = copy(after.grid)
    I = first(findall(hot))
    for d in TPMSFields.FACES
        J = TPMSFields.wrap(I+d, 32)
        hot[J] || (damaged[Tuple(J)...] = 1)
    end
    damaged[Tuple(I)...] = -1
    @test_throws ErrorException TPMSFields.passages(damaged, hot)
end
