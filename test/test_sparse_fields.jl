using Test, GaSdf, StaticArrays

@testset "Sparse physical fields" begin
    @testset "Independent sparse storage and edges" begin
        g = SparseGrid((513,257,129), 1:513, 1:257, 1:129; block_size=8)
        f = ScalarField(g; bg_value=2.0)
        u = VectorField(g)
        @test f.xs === g.xs && f.ys === g.ys && f.zs === g.zs
        @test size(f) == size(u) == g.dims
        @test f.block_size == u.block_size == 8
        @test eltype(f) === Float64 && eltype(u) === SVector{3,Float64}
        @test f[9,9,9] == 2 && u[1,2,3] == zero(SVector{3,Float64})
        f[1,1,1] = 2
        @test n_active(f) == 0
        f[513,257,129] = 7
        u[CartesianIndex(8,8,8)] = (1,2,3)
        @test n_active(f) == n_active(u) == 1 && n_active(g) == 0
        @test memory_bytes(u) < 16_000
        @test field_stats(f).sum == 2length(f) + 5
        @test field_stats(u).sum == SVector(1,2,3)
        @test sparse_sample(f, Vec3(513,257,129)) == 7
        @test sparse_sample(u, Vec3(8.5,8.5,8.5)) == SVector(1,2,3)/8
        @test_throws BoundsError f[514,1,1]
        @test_throws BoundsError u[0,1,1] = (1,2,3)
    end

    @testset "Trilinear values, gradients and VTK" begin
        g = SparseGrid((5,5,5), -1:0.5:1, 0:0.5:2, 1:0.5:3; block_size=2)
        f = ScalarField(g; bg_value=-1)
        u = VectorField(g; bg_value=(9,8,7))
        for I in CartesianIndices(axes(g))
            x, y, z = g.xs[I[1]], g.ys[I[2]], g.zs[I[3]]
            g[Tuple(I)...] = x - 0.1
            f[I] = x*y*z + 3x - y
            u[I] = (z, -x, 2y)
        end
        for p in (Vec3(-0.25,0.75,1.75), Vec3(1,2,3), Vec3(-1,0,1))
            x, y, z = p
            @test sparse_sample(f, p) ≈ x*y*z + 3x - y
            @test field_gradient(f, p) ≈ SVector(y*z+3, x*z-1, x*y)
            @test sparse_sample(u, p) ≈ SVector(z,-x,2y)
        end
        @test sparse_sample(f, Vec3(2,1,1)) == -1
        @test field_gradient(f, Vec3(2,1,1)) == zero(SVector{3,Float64})
        shifted = empty_like(g)
        shifted.xs .+= 1
        @test_throws DimensionMismatch field_stats(f, shifted; region=:solid)
        mktempdir() do dir
            path = joinpath(dir, "fields.vtu")
            @test_throws DimensionMismatch export_vtk(shifted, path; fields=(T=f,))
            info = export_vtk(g, path; fields=(T=f, velocity=u))
            @test info.n_tris > 0
            header = first(split(read(path, String), "<AppendedData"; limit=2))
            @test occursin("<PointData", header)
            @test occursin("Name=\"T\"", header)
            @test occursin(r"Name=\"velocity\"[^>]*NumberOfComponents=\"3\"", header)
        end
    end

    @testset "Empty isosurface with point fields" begin
        g = SparseGrid((4,4,4), 1:4, 1:4, 1:4)
        mktempdir() do dir
            path = joinpath(dir, "empty.vtu")
            info = export_vtk(g, path; fields=(T=ScalarField(g), velocity=VectorField(g)))
            @test info == (n_verts=0, n_tris=0)
            header = first(split(read(path, String), "<AppendedData"; limit=2))
            @test occursin("NumberOfPoints=\"0\"", header)
            @test !occursin("<PointData", header)
        end
    end

    @testset "Implicit blocks, masks and solid sign" begin
        g = SparseGrid((5,4,3), 1:5, 1:4, 1:3; block_size=2)
        g.bg_blocks[(0,0,0)] = -1
        g[3,1,1] = -1
        g[4,1,1] = 0
        f = ScalarField(g; bg_value=5)
        f[1,1,1] = 3
        f[5,4,3] = 9
        @test field_stats(f, g; region=:solid) ==
              (count=9, sum=43., mean=43/9, minimum=3., maximum=5.)
        @test field_stats(f, g; region=:fluid).sum == 51*5 + 4
        mask = falses(g.dims)
        @test ismissing(field_stats(f; mask).mean)
        mask[1,1,1] = mask[5,4,3] = true
        @test field_stats(f; mask).mean == 6
        @test field_stats(f, g; region=:fluid, mask).minimum == 9
        u = VectorField(g; bg_value=(0,1,0))
        u[1,1,1] = (1,-2,3)
        @test field_stats(u; mask).minimum == SVector(0,-2,0)
        @test field_stats(u; mask).mean == SVector(0.5,-0.5,1.5)
        @test_throws DimensionMismatch field_stats(f; mask=falses(1,1,1))
        @test_throws ArgumentError field_stats(f; region=:solid)
        @test_throws ArgumentError field_stats(f, g; region=:unknown)
    end
end
