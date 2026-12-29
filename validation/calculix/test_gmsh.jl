using Test
include("compare_meshes.jl")

@testset "Gmsh quarter cylinder, CalculiX and Lamé" begin
    mktempdir() do dir
        rows = CompareMeshes.benchmark(dir; levels=(4,8), repeats=1)
        @test length(rows) == 8
        vox, linear, curved, flat = rows[5:end]
        @test curved.dof == flat.dof
        @test curved.elements == flat.elements == linear.elements
        @test abs(curved.rel_volume) < 1e-6
        @test flat.rel_volume ≈ linear.rel_volume atol=1e-9
        @test curved.inner < linear.inner
        @test flat.inner < 0.005
        @test curved.inner < 0.005
        @test curved.ur < 0.001
        @test curved.radial < 0.005
        @test curved.hoop < 0.001
        @test curved.axial < 0.005
        @test 9.9 < curved.wall_min <= curved.wall_max < 10.1
        @test abs(curved.wall_max-10) < abs(rows[3].wall_max-10)
        @test 9.9 < flat.wall_min <= flat.wall_max < 10.1
        @test isapprox(vox.peak, 12.168; atol=0.01)
        @test all(r -> r.dof > 0 && r.MiB > 0 && r.seconds > 0, rows)
    end
end
