using Test, GaSdf, LinearAlgebra, StaticArrays

@testset "Quadratic tetrahedra without external mesher" begin
    points = [SVector(0.,0.,0.),SVector(1.,0.,0.),SVector(0.,1.,0.),SVector(0.,0.,1.)]
    m = GaSdf._quadratic_mesh(copy(points),[(1,2,3,4)])
    @test m.elements == [Tuple(1:10)]
    @test m.volumes_mm3 == [1/6]
    @test m.nodes_mm[9] == [0.5,0,0.5]
    @test m.nodes_mm[10] == [0,0.5,0.5]
    @test GaSdf._tet_surface_nodes(m) == collect(1:10)
    @test_throws ErrorException GaSdf._quadratic_mesh(copy(points),[(1,3,2,4)])
    @test_throws ErrorException GaSdf._quadratic_mesh(copy(points),[(1,2,3,4)]; expected_euler=0)
    @test_throws ArgumentError GaSdf._check_shell([(1,2,3)])
    @test_throws ArgumentError GaSdf._check_shell([(1,2,3),(1,2,4)])
    @test_throws ArgumentError GaSdf._check_shell([GaSdf._TET_FACES...,
        (5,6,7),(5,8,6),(6,8,7),(7,8,5)])
    pair = GaSdf._quadratic_mesh([points; [SVector(0.,0.,-1.)]],[(1,2,3,4),(1,3,2,5)])
    @test length(pair.nodes_mm) == 14
    @test length(pair.boundary) == 6
    @test all(p -> p[2] != 1,pair.boundary)
    @test length(intersect(pair.elements...)) == 6

    # Mid-edge motion inverts the mapping at vertex 1 even though all four
    # integration points remain positive. Damping recovers a valid element.
    target = copy(m.nodes_mm)
    target[5] = SVector(0.2,0.,0.)
    @test all(1:4) do i
        L = ntuple(j -> i == j ? 0.5854101966 : 0.1381966011,4)
        det(GaSdf._tet_gradient(target,L)) > 0
    end
    @test GaSdf._tet_bound(target) < 0
    safe = GaSdf._guard_projection(m,target)
    @test safe.min_det_ratio ≈ 0.4
    @test safe.limited_nodes == 1
    @test safe.nodes_mm[5][1] == 0.35
    @test m.nodes_mm[5][1] == 0.5
    @test only(safe.volumes_mm3) ≈ 1/6
    g_proj = SparseGrid((3,3,3),0:2,0:2,0:2)
    g_proj[1,2,2] = -1
    @test_throws ArgumentError project_tetra_mesh(safe, g_proj)
    g_aniso = SparseGrid((3,3,3),0:2,0:0.5:1,0:2)
    g_aniso[1,2,2] = -1
    @test_throws ArgumentError project_tetra_mesh(m, g_aniso)
    @test_throws ErrorException project_tetra_mesh(m, g_proj)

    for mesh in (m,safe,pair)
        total = export_calculix_pressure(mesh,IOBuffer(),f -> 3.)
        @test norm(total.force_N) < 1e-12
        @test total.n_faces == length(mesh.boundary)
    end
    io = IOBuffer()
    load = export_calculix_pressure(m,io,f -> f.normal[3] < -0.99 ? 3 : 0)
    @test load.force_N ≈ [0,0,1.5]
    @test load.area_mm2 ≈ 0.5
    @test occursin("1, P1, 3",String(take!(io)))
    @test export_calculix(m,io) == (n_nodes=10,n_elements=1)
    @test occursin("*ELEMENT,TYPE=C3D10,ELSET=SOLID",String(take!(io)))
    mktempdir() do dir
        path = joinpath(dir,"curved.vtu")
        @test export_vtk(safe,path) == (n_nodes=10,n_elements=1)
        @test occursin("volume_mm3",first(split(read(path,String),"<AppendedData";limit=2)))
    end
    g = SparseGrid((3,3,3),0:2,0:2,0:2)
    @test_throws ArgumentError tetra_mesh(g;size_mm=0)
    @test_throws ArgumentError tetra_mesh(g;size_mm=1)
    g[1,2,2] = -1
    @test_throws ArgumentError tetra_mesh(g;size_mm=1)
end
