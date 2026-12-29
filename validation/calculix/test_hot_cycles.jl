using Test, GaSdf
include("hot_cycles.jl")

@testset "Copper cycles on two wall sections" begin
    @test_throws ArgumentError HotCycles.material(:grcop42;lower=true)
    engine = redirect_stdout(() -> size_aerospike_engine(AerospikeSpec()),devnull)
    for c in (HotCycles.throat(engine),HotCycles.lip(engine))
        @test all(isfinite,c.T)
        @test minimum(c.T)>293.15
        # The elastic check uses the same ties, with an unreachable yield.
        s = only(HotCycles.history(c,:cucrzr;elastic=true,substeps=1))
        @test all(iszero,s.peeq)
        @test c.equilibrium(s,1) < 0.001
        if c.part == :throat
            @test maximum(s.mechanics.von_mises_MPa) ≈ 337 rtol=0.03
        else
            @test maximum(s.mechanics.von_mises_MPa) ≈ 448 rtol=0.05
        end
        states = HotCycles.history(c,:cucrzr;cycles=2,substeps=5)
        @test length(states)==4
        @test all(i -> c.equilibrium(states[i],i)<0.005,1:4)
        one,two = (HotCycles.metrics(c,states,i) for i in 1:2)
        @test one.peak_peeq > 0.001
        @test two.normal_range > 0
        @test 0 <= two.mean_increment <= two.increment
        if c.part == :throat
            @test two.increment < 1e-6
            # The held faces must contract with the cold metal and then
            # recover their original position, including after yielding.
            held = HotCycles.history(c,:cucrzr;mode=:held,cycles=1,substeps=5)
            i = findfirst(p -> p[1]==c.c.W,c.mesh.nodes_mm)
            Tc = c.c.s.T_cool_K
            u = c.c.W*copper_alloy(:cucrzr).alpha_mean(Tc)*(Tc-ThroatSlice.T0)
            @test held[1].mechanics.displacement_mm[1,i] ≈ u rtol=1e-6
            @test abs(held[2].mechanics.displacement_mm[1,i]) < 1e-10
            @test maximum(held[2].peeq) > one.peak_peeq
        else
            @test two.increment > 1e-4
        end
    end
end
