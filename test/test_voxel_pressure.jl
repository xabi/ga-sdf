using Test, GaSdf

@testset "Pressure on exposed C3D8 faces" begin
    # In a 3×3×3 block a closed central cavity exposes all six directions.
    grid = SparseGrid((3,3,3), -0.5:0.5:0.5, -0.5:0.5:0.5, -0.5:0.5:0.5;
                      block_size=2, bg_value=-1)
    grid[2,2,2] = 1
    mesh = voxel_mesh(grid)
    io = IOBuffer()
    cavity(f) = f.neighbor == (2,2,2)
    loads = export_calculix_pressure(mesh, io, f -> cavity(f) ? 4.0 : 0.0)
    @test loads.n_faces == 6
    @test loads.area_mm2 == 1.5
    @test all(iszero, loads.force_N)
    lines = split(chomp(String(take!(io))), '\n')
    @test first(lines) == "*DLOAD"
    @test length(lines) == 7
    # Independent check from the local node lists in the CCX manual.
    faces = ((1,2,3,4), (5,8,7,6), (1,5,6,2), (2,6,7,3), (3,7,8,4), (4,8,5,1))
    seen = Set{Int}()
    for line in lines[2:end]
        id, label, p = split(line, ", ")
        side = parse(Int, label[2:end])
        push!(seen, side)
        @test parse(Float64,p) == 4.0
        e = parse(Int,id)
        center = sum(k -> mesh.nodes_mm[mesh.elements[e][k]], faces[side])/4
        @test center == 0.25 .* (collect(mesh.voxels[e]) .- 2)
    end
    @test seen == Set(1:6)
    total = export_calculix_pressure(mesh, IOBuffer(), _ -> 1.0)
    @test total.n_faces == 6*9 + 6
    # The right-hand solid is pushed toward +X by the fluid on its -X face.
    one = export_calculix_pressure(mesh, io, f -> cavity(f) && f.center_mm[1] > 0 ? 6 : 0)
    @test one.n_faces == 1
    @test one.force_N == [1.5,0,0]
    @test occursin(", P6, 6", String(take!(io)))
    for invalid in (0.0, -1.0, NaN, Inf)
        @test_throws ArgumentError export_calculix_pressure(mesh, io, _ -> invalid)
        @test position(io) == 0
    end
    # A bad pressure after valid loads must not leave a partial card.
    @test_throws ArgumentError export_calculix_pressure(mesh, io, f -> f.element > 1 ? -1 : 1)
    @test position(io) == 0
end
