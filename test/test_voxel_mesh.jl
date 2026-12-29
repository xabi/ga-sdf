using Test, GaSdf, LinearAlgebra

@testset "SparseGrid volume mesh" begin
    function check_mesh(g, m)
        @test length(m.elements) == length(m.voxels) == length(m.component)
        @test Set(m.voxels) == Set(Tuple(I) for I in CartesianIndices(axes(g)) if g[Tuple(I)...] < 0)
        @test length(m.elements)*m.spacing_mm^3 ≈ sparse_volume_mm3(g) rtol=1e-5
        @test sort(unique(collect(Iterators.flatten(m.elements)))) == eachindex(m.nodes_mm)
        corners = ((0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1))
        @test all(enumerate(m.elements)) do (e, ids)
            x,y,z = m.voxels[e]
            center = Vec3(g.xs[x], g.ys[y], g.zs[z])
            all(1:8) do c
                p = m.nodes_mm[ids[c]]
                isapprox(p, center .+ m.spacing_mm .* (corners[c] .- 0.5); atol=1e-6)
            end
        end
        @test all(m.elements) do ids
            a,b,_,d,h = m.nodes_mm[collect(ids[1:5])]
            dot(cross(b-a,d-a),h-a) ≈ m.spacing_mm^3
        end
    end

    @testset "Shared faces across full, implicit and clipped blocks" begin
        g = SparseGrid((5,4,3), -1:0.5:1, 2:0.5:3.5, 0:0.5:1; block_size=2, bg_value=-1)
        full = voxel_mesh(g)
        check_mesh(g, full)
        @test length(full.nodes_mm) == 6*5*4
        @test all(==(1), full.component)
        g.bg_blocks[(1,0,0)] = 1
        g[3,1,1] = -1
        g[1,2,2] = 0
        check_mesh(g, voxel_mesh(g))
        g = SparseGrid((5,4,3), 1:5, 1:4, 1:3; block_size=2)
        g.bg_blocks[(0,0,0)] = -1
        g[3,1,1] = -1
        g[5,4,3] = -1
        m = voxel_mesh(g)
        check_mesh(g, m)
        @test sort(m.component) == [ones(Int,9); 2]
        @test length(m.nodes_mm) == 27+4+8
        @test voxel_mesh(copy(g)).elements == m.elements
    end

    @testset "No artificial weld at edges or corners" begin
        for other in ((2,2,1), (2,2,2))
            g = SparseGrid((2,2,2), 1:2, 1:2, 1:2)
            g[1,1,1] = g[other...] = -1
            m = voxel_mesh(g)
            @test m.component == [1,2]
            @test length(m.nodes_mm) == 16
            @test isempty(intersect(m.elements...))
        end
        # The tips touch diagonally but connect via a U-shaped detour.
        g = SparseGrid((4,3,1), 1:4, 1:3, 0:0)
        for (i,j) in ((2,1),(1,1),(1,2),(1,3),(2,3),(3,3),(3,2))
            g[i,j,1] = -1
        end
        m = voxel_mesh(g)
        @test all(==(1), m.component)
        ids(i,j) = m.elements[findfirst(==((i,j,1)),m.voxels)]
        @test isempty(intersect(ids(2,1), ids(3,2)))
        @test length(intersect(ids(1,1), ids(2,1))) == 4
    end

    @testset "Single brick, input deck and volume VTU" begin
        g = SparseGrid((2,2,2), 0:1, 0:1, 0:1)
        @test_throws ArgumentError voxel_mesh(g)
        g[1,1,1] = -1
        mesh = voxel_mesh(g)
        @test mesh.nodes_mm[1] == [-0.5,-0.5,-0.5]
        @test mesh.nodes_mm[7] == [0.5,0.5,0.5]
        mktempdir() do dir
            path = joinpath(dir, "brick.inp")
            @test export_calculix(mesh, path) == (n_nodes=8, n_elements=1)
            lines = readlines(path)
            @test lines[1] == "*NODE,NSET=NALL"
            @test lines[10] == "*ELEMENT,TYPE=C3D8,ELSET=SOLID"
            @test lines[11] == "1, 1, 2, 3, 4, 5, 6, 7, 8"
            vtk = joinpath(dir,"brick.vtu")
            @test export_vtk(mesh, vtk) == (n_nodes=8, n_elements=1)
            header = first(split(read(vtk,String), "<AppendedData"; limit=2))
            @test occursin("NumberOfCells=\"1\"",header)
            @test occursin("NumberOfPoints=\"8\"",header)
            @test occursin("Name=\"component\"",header)
        end
        g[2,1,1] = NaN
        @test_throws ArgumentError voxel_mesh(g)
        @test_throws ArgumentError voxel_mesh(SparseGrid((2,2,2), 1:2, 1:2, [1,3]; bg_value=-1))
    end
end

@testset "Hollow tube, geometric refinement" begin
    include(joinpath(@__DIR__, "..", "examples", "demo_voxel_mesh.jl"))
    coarse = TubeMesh.tube(4)
    fine = TubeMesh.tube(8)
    volume(m) = length(m.elements)*m.spacing_mm^3
    @test volume(coarse) == 78.0
    @test volume(fine) == 75.5
    @test abs(volume(fine) - 24π) < abs(volume(coarse) - 24π)
    @test all(==(1), fine.component)
    @test all(p -> hypot(p[1],p[2]) > 1.8, fine.nodes_mm)
end
