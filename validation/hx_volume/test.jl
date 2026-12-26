using Test
include("search.jl")

@testset "Gyroid 5 kW screening" begin
    designs = candidates()
    flows = read_flows(joinpath(@__DIR__, "flows.csv"))
    results = search(designs, flows)
    best = last(results)
    s = best.s

    @test issorted(designs; by=d -> d.core_vol_cm3)
    @test all(r -> r.status === :hot_limit && r.hot.total > SPEC.dp_max_hot_Pa,
              results[1:end-1])
    @test best.status === :pass
    @test (s.L_cell_mm, s.R_core_mm, s.L_core_mm) == (8.0, 15.0, 122.2)
    @test s.core_vol_cm3 ≈ 86.37809 atol=1e-5
    @test s.Q_W ≈ 5003.51 atol=0.01
    @test s.dp_hot_Pa ≈ 24592.75 atol=0.01
    @test s.dp_cold_Pa ≈ 19604.19 atol=0.01

    cell = geometry(8.0)
    nominal = GaSdf._eval_hx_candidate(SPEC, 8.0, 15.0, 122.2, cell)
    @test s.h_hot_W_m2K ≈ 0.7 * nominal.h_hot_W_m2K
    @test s.h_cold_W_m2K ≈ 0.7 * nominal.h_cold_W_m2K
    @test sensitivity(best; h_factor=1.0).Q_W ≈ nominal.Q_W
    @test sensitivity(best).Q_W ≈ s.Q_W
    @test !sensitivity(best; h_factor=0.6).pass
    @test !sensitivity(best; dp_factor=1.1).pass
    @test sensitivity(best; dp_factor=1.1).dp_hot_Pa ≈ 1.1 * best.hot.core + best.hot.header

    derated = GaSdf._with_transport(cell, 1.0, 1.0, 0.7, 0.7)
    shorter = GaSdf._eval_hx_candidate(SPEC, 8.0, 15.0, 122.1, derated)
    @test shorter.Q_W < SPEC.Q_target_W
    @test isnothing(shortest(geometry(12.0), 12.0, 14.0))
    @test_throws ErrorException search(designs, empty(flows))
    high_cold = copy(flows)
    high_cold[(8.0, 15.0, :cold)] = (s.Re_cold, 2500.0)
    @test verify(nominal, high_cold).status === :cold_limit

    fallback = verify(shortest(cell, 8.0, 16.0), flows)
    @test sensitivity(fallback; dp_factor=1.2).pass
end
