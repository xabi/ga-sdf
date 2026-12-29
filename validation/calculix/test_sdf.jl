using Test, GaSdf, LinearAlgebra
include("sdf_mesh.jl")

@testset "SparseGrid → remeshed C3D10 → CalculiX" begin
    mktempdir() do dir
        flat,curved = SdfMesh.benchmark(dir)
        @test flat.dof == curved.dof
        @test flat.elements == curved.elements
        @test flat.loaded == curved.loaded > 0
        @test flat.sampled == curved.sampled > 0
        @test max(flat.force_xy,curved.force_xy) < 1e-5
        @test curved.min_det_ratio >= 0.1
        @test curved.mean_mm < flat.mean_mm
        @test curved.max_mm <= 0.125
        @test abs(curved.volume-12π) < abs(flat.volume-12π)
        @test curved.inner < 0.08
        @test curved.hoop < 0.05
        @test curved.ur < 0.05
        @test 7.5 < curved.wall_min <= curved.wall_max < 13.
    end
end

@testset "Thin torus, through hole and thickness rejection" begin
    g = SdfMesh.torus_grid()
    m = tetra_mesh(g;size_mm=0.32,min_wall_mm=0.85)
    @test sum(m.volumes_mm3) ≈ 2π^2*2*0.51^2 rtol=0.02
    @test m.min_det_ratio >= 0.1
    @test minimum(SdfMesh.radius,m.nodes_mm) > 1.4
    @test norm(export_calculix_pressure(m,IOBuffer(),f -> 1.).force_N) < 1e-9
    @test_throws ArgumentError tetra_mesh(g;size_mm=0.32,min_wall_mm=1.1)
end

@testset "Sparse solid with two through bores and rounded mouths" begin
    grid = make_grid(Vec3(-3,-3,-3), Vec3(3,3,3),0.125f0)
    g = voxelize_on(grid) do p
        x,y,_ = p
        sphere = norm(p)-2.51f0
        holes = hypot(abs(x)-1f0,y)-0.56f0
        -sdf_smooth_union(-sphere,holes,0.4f0)
    end
    m = tetra_mesh(g;size_mm=0.25,angle_deg=60)
    @test m.min_det_ratio >= 0.1
    @test minimum(p -> hypot(abs(p[1])-1,p[2]),m.nodes_mm) > 0.50
    @test sum(m.volumes_mm3) ≈ sparse_volume_mm3(g) rtol=0.03
    @test norm(export_calculix_pressure(m,IOBuffer(),f -> 1.).force_N) < 1e-9
end
