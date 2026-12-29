using Test, GaSdf, LinearAlgebra, StaticArrays

@testset "Conduction to FE node temperatures" begin
    # Distinct cells touch at a corner but exchange no heat.
    g = SparseGrid((4,4,4),0:3,0:3,0:3)
    g[2,2,2] = g[3,3,3] = -1
    m = voxel_mesh(g)
    r = solve_solid_conduction(g,[WallLaw(1e4,300.),WallLaw(1e4,500.)],
        (p,I) -> sum(I) < 8 ? 1 : 2; k_W_mK=50.,T_tol_K=1e-6)
    T = nodal_temperatures(m,g,r)
    @test m.nodes_mm[7] == m.nodes_mm[9]
    @test maximum(abs,T[1:8] .- 300.) < 1e-5
    @test maximum(abs,T[9:16] .- 500.) < 1e-5
    for bad_I in ((0,2,2),(5,2,2),(2,0,2),(2,2,5))
        voxels = copy(m.voxels)
        voxels[1] = bad_I
        bad = VoxelMesh(m.nodes_mm, m.elements, voxels, m.component, m.exposed, m.spacing_mm)
        @test_throws ArgumentError nodal_temperatures(bad, g, r)
    end
    @test_throws ArgumentError nodal_temperatures(m,g,merge(r,(;converged=false)))
    @test_throws ArgumentError nodal_temperatures(m,g,merge(r,(;n_unanchored=1)))
    shifted = SparseGrid((4,4,4),1:4,0:3,0:3)
    @test_throws DimensionMismatch nodal_temperatures(m,shifted,r)
    r.T[2,2,2] = NaN
    @test_throws ArgumentError nodal_temperatures(m,g,r)
    io = IOBuffer()
    for bad in (NaN,Inf,-1.)
        @test_throws ArgumentError export_calculix_temperature(m,io,[T[1:end-1];bad])
    end
    @test_throws DimensionMismatch export_calculix_temperature(m,io,T[2:end])
    @test position(io) == 0
    stats = export_calculix_temperature(m,io,T)
    @test stats.n_nodes == 16
    @test (stats.min_K,stats.max_K) == extrema(T)
    lines = split(chomp(String(take!(io))),'\n')
    @test lines[1] == "*TEMPERATURE"
    @test parse.(Int,first.(split.(lines[2:end],','))) == 1:16
    @test parse.(Float64,last.(split.(lines[2:end],','))) ≈ T
    mktempdir() do dir
        file = joinpath(dir,"heat.vtu")
        export_vtk(m,file;temperature_K=T)
        @test occursin("Name=\"T_K\"",first(split(read(file,String),"<AppendedData";limit=2)))
    end
end

@testset "Affine 3D field at interior, wall and mid-edge nodes" begin
    # Metal at z>=1 and wall crossing at z=0.25, off the half-voxel plane.
    g = SparseGrid((7,7,5),0:6,0:6,0:4;block_size=2)
    T = ScalarField(g;bg_value=NaN)
    exact(p) = 400 + 3p[1] - 4p[2] + 20p[3]
    for I in CartesianIndices(axes(g))
        i,j,k = Tuple(I)
        g[i,j,k] = 0.25-(k-1)
        k > 1 && (T[I] = exact((i-1,j-1,k-1)))
    end
    walls = [(; solid=(i,j,2), open=(i,j,1), T_K=exact((i-1,j-1,0.25)), area_mm2=1.)
             for i in 1:7 for j in 1:7]
    result = (; T,walls,converged=true,n_unanchored=0)
    pts = [SVector(2.,2.,0.25),SVector(3.5,2.,0.25),
           SVector(2.,3.5,0.25),SVector(2.,2.,2.5)]
    mesh = GaSdf._quadratic_mesh(copy(pts),[(1,2,3,4)])
    nodes = nodal_temperatures(mesh,g,result)
    @test length(nodes) == 10
    @test maximum(abs,nodes.-exact.(mesh.nodes_mm)) < 1e-9
    @test nodes[1] == only(w.T_K for w in walls if w.solid == (3,3,2))
    @test isnan(sparse_sample(T,Vec3(pts[1])))
    # A finite fluid background must not affect reconstruction.
    T[3,3,1] = 9000
    @test nodal_temperatures(mesh,g,result) == nodes
    T[3,3,2] = NaN
    @test_throws ArgumentError nodal_temperatures(mesh,g,result)
    mesh.nodes_mm[1] = SVector(-1.,0.,0.)
    @test_throws ArgumentError nodal_temperatures(mesh,g,result)
end

@testset "Thin adiabatic stencil and slit" begin
    g = SparseGrid((5,5,5),0:4,0:4,0:4)
    T = ScalarField(g;bg_value=NaN)
    for i in (2,4), j in 1:5, k in 1:5
        g[i,j,k] = -1
        T[i,j,k] = (i == 2 ? 300. : 900.)+j+k
    end
    walls = NamedTuple{(:solid,:open,:T_K,:area_mm2),
                       Tuple{NTuple{3,Int},NTuple{3,Int},Float64,Float64}}[]
    r = (; T,walls,converged=true,n_unanchored=0)
    pts = [SVector(1.,2.,2.),SVector(1.5,2.,2.),SVector(1.,2.5,2.),SVector(1.,2.,2.5)]
    mesh = GaSdf._quadratic_mesh(pts,[(1,2,3,4)])
    @test nodal_temperatures(mesh,g,r) ≈ [302+p[2]+p[3] for p in mesh.nodes_mm]
end

@testset "C3D8 lateral gradients and mixed walls" begin
    g = SparseGrid((5,5,5),0:4,0:4,0:4)
    T = ScalarField(g;bg_value=NaN)
    for i in 2:4, j in 2:4, k in 2:4
        g[i,j,k] = -1
        T[i,j,k] = 300 + 2i + 3j + 4k
    end
    m = voxel_mesh(g)
    walls = [(; solid=(2,2,2), open=(1,2,2), T_K=400., area_mm2=0.25),
             (; solid=(2,2,2), open=(2,1,2), T_K=500., area_mm2=0.75)]
    r = (;T,walls,converged=true,n_unanchored=0)
    v = nodal_temperatures(m,g,r)
    @test v[m.elements[1][1]] == 475
    @test v[m.elements[1][2]] == 500
    @test v[m.elements[1][4]] == 400
    for (i,p) in enumerate(m.nodes_mm)
        all(x -> 1 < x < 3,p) || continue
        @test v[i] ≈ 309 + 2p[1] + 3p[2] + 4p[3]
    end
end
