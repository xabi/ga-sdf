using Test, GaSdf
include("thermal.jl")

@testset "3D conduction, C3D10 nodal loads and free expansion" begin
    mktempdir() do dir
        (; measures, radial, localized) = TubeHeat.benchmark(dir)
        @test 0 < measures.surface < measures.nodes
        @test measures.rms_K < 0.3
        @test measures.surface_rms_K < 0.4
        @test measures.max_error_K < 3.0
        for r in (radial,localized)
            @test 300 < r.min_K < r.max_K < 460
            @test r.strain ≈ r.expected rtol=1e-5
            @test r.max_stress_MPa > 1
            @test r.max_U_mm > 0
            @test r.max_vm_MPa > 1
            @test r.n_mapped/(r.n_mapped+r.n_unmapped) > 0.96
            @test isfile(joinpath(dir,r.name*".dat"))
            header = first(split(read(joinpath(dir,r.name*".vtu"),String),"<AppendedData";limit=2))
            @test occursin("Name=\"T_K\"",header)
            @test occursin("Name=\"U_mm\" NumberOfComponents=\"3\"",header)
            @test occursin("Name=\"von_mises_max_MPa\"",header)
        end
        @test localized.strain < radial.strain
        @test localized.max_K < radial.max_K

        # A quadratic element has 6 edge nodes. Raising all and only these
        # by 10 K gives 12 K at every integration point of the four-point rule.
        g = TubeMesh.tube_grid(16;layers=8)
        m = tetra_mesh(g;size_mm=0.4)
        T = fill(300.,length(m.nodes_mm))
        for ids in m.elements, i in 5:10
            T[ids[i]] = 310.
        end
        mids = TubeHeat.solve(dir,g,m,T,"mids")
        @test mids.strain ≈ 3*CalculixSlab.ALPHA*12 rtol=1e-5
        @test mids.max_stress_MPa < 1e-5
        uniform = TubeHeat.solve(dir,g,m,fill(375.,length(T)),"uniform")
        @test uniform.strain ≈ 3*CalculixSlab.ALPHA*75 rtol=1e-5
        @test uniform.max_stress_MPa < 1e-5
    end
end
