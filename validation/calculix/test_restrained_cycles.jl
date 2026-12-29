using Test, GaSdf
include("restrained_cycles.jl")
using .RestrainedCycles: project_strains, reference, loading, check_planes, run_case, report
using .HotCycles: PlaneStrains, throat, history

@testset "Total minus thermal strain from the quarter model" begin
    header = join(RestrainedCycles.COLUMNS,",")*"\n"
    row = "test,30,40,0.004,0.003,0.005,590,2,1,0,free"
    s = only(RestrainedCycles.samples(IOBuffer(header*row)))
    @test s.hoop ≈ -0.001
    @test s.meridian ≈ -0.002
    @test s.free_fine == 0.005
    @test s.hoop_total == 0.004
    @test s.bride == "free"
    # Default samples() reads the merged throat_restraint.csv reference set (5 unique zones)
    ref_rows = RestrainedCycles.samples()
    @test length(ref_rows) == 5 && allunique(r.name for r in ref_rows)
    @test all(r -> r.block == 2.0 && r.power == 1.0 && r.pressure == 2.0 && r.bride == "free", ref_rows)
    for bad in (header, row, header*row*",", header*replace(row,"590"=>"NaN"),
                header*replace(row,"test"=>"../test"),header*replace(row,"30,40"=>"40,30"),
                header*replace(row,"free"=>"clamped"),
                replace(header,"hoop_total"=>"hoop")*row)
        @test_throws ErrorException RestrainedCycles.samples(IOBuffer(bad))
    end
    @test_throws ArgumentError RestrainedCycles.benchmark("",[s,s])
end

@testset "Hoop and meridional strain in channel coordinates" begin
    @test project_strains(1.,2.,0.) == (across=1.,along=2.,shear=0.)
    @test project_strains(1.,2.,90.) == (across=2.,along=1.,shear=0.)
    p = project_strains(0.002,-0.001,45.)
    @test p.across ≈ 0.0005
    @test p.along ≈ 0.0005
    @test p.shear ≈ 0.003
    for β in (0.,45.,72.66,90.,-30.)
        t = project_strains(-0.002,-0.001,β)
        @test t.across+t.along ≈ -0.003
        @test t.across*t.along - (t.shear/2)^2 ≈ 2e-6
        @test iszero(project_strains(0.001,0.001,β).shear)
    end
    @test_throws ArgumentError project_strains(NaN,0.,60.)
    @test_throws ArgumentError PlaneStrains(0.,Inf)
end

@testset "Elastic patch and cyclic transfer to the throat" begin
    a = redirect_stdout(() -> size_aerospike_engine(AerospikeSpec()),devnull)
    c = throat(a)
    ref = reference(c)
    @test c.beta_deg ≈ 72.66 atol=0.1
    @test ref.base.x ≈ 0.0049114 atol=1e-5
    @test ref.base.z ≈ 0.0048912 atol=1e-5
    # In elasticity a zero mismatch must recover the full free stress
    # field. The analogous identity is not assumed after yielding.
    hot = loading(c,ref.base,(;hoop=0.,meridian=0.)).hot
    @test hot == ref.base
    replay = history(c,:cucrzr;mode=hot,elastic=true,substeps=1)
    check_planes(c,replay,hot)
    @test maximum(abs,only(replay).mechanics.stress_MPa - ref.free.mechanics.stress_MPa) < 0.01
    # Both imposed hot strains equal to the old cold-metal limit must
    # reproduce that limit on both faces, including symmetry-plane nodes.
    Tc = c.c.s.T_cool_K
    cold = copper_alloy(:cucrzr).alpha_mean(Tc)*(Tc-ThroatSlice.T0)
    held = c.supports(:cucrzr,:held)
    limit = c.supports(:cucrzr,PlaneStrains(cold,cold))
    @test all(held.prescribed_mm(i,id,k)==limit.prescribed_mm(i,id,k)
              for i in 1:2, id in eachindex(c.mesh.nodes_mm), k in 1:3)
    # Deliberately unequal *mechanical* strains, in fractions.
    data = (;hoop=-0.001,meridian=-0.002)
    (;load,states) = run_case(c,ref,data;cycles=2,substeps=5)
    @test ref.base.x-0.002 < load.hot.x < ref.base.x-0.0015
    @test ref.base.z-0.0015 < load.hot.z < ref.base.z-0.001
    @test length(states)==4
    second = report(c,states,2)
    @test 0<=second.mean_increment<=second.increment
    @test second.peak_peeq >= maximum(states[2].peeq)
    @test second.normal_range > 0
    @test all(isfinite,values(second))
    @test_throws ErrorException check_planes(c,states,PlaneStrains(0.,0.))
end
