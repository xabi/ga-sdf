using Test, Printf, GaSdf
include("lame.jl")
using .CalculixSlab: solve, read_dat, temperatures, H, FILM, K, TREF, E, NU, ALPHA

# Independent 1D continuum solution. The two in-plane strains vanish,
# σzz = -p, and the imposed thermal strain is linear in z.
function check_slab(n, hot_K, p)
    (; T, mesh, u, s) = solve(n, hot_K, p)
    dx = mesh.spacing_mm
    q = (hot_K - TREF) / (2/FILM + H*1e-3/K)
    ΔT(z) = q * (1/FILM + z*1e-3/K)
    lateral(z) = -(NU*p + E*ALPHA*ΔT(z))/(1-NU)
    uz(z) = z * (ALPHA*ΔT(z/2) - (p + 2NU*lateral(z/2))/E)

    @test maximum(abs(T[i] - TREF - ΔT(x[3])) for (i,x) in enumerate(mesh.nodes_mm)) < 1e-6
    @test maximum(abs, u[1:2,:]) < 1e-9
    @test maximum(abs, s[4:6,:,:]) < 1e-6
    # Compare averages over the eight equally weighted integration points.
    # An element spans a finite layer of the continuous stress profile.
    for k in 0:n
        nodes = findall(p -> p[3] ≈ k*dx, mesh.nodes_mm)
        @test maximum(abs, u[3,nodes] .- uz(k*dx)) < 1e-9
    end
    for k in 1:n
        σ = lateral((k-0.5)*dx)
        ids = findall(I -> I[3] == k+1, mesh.voxels)
        avg = sum(s[:,:,ids], dims=2) ./ 8
        @test maximum(abs, avg[1:2,:,:] .- σ) < 1e-4
        @test maximum(abs, avg[3,:,:] .+ p) < 1e-4
    end
    last_layer = findall(I -> I[3] == n+1, mesh.voxels)
    top = findall(p -> p[3] ≈ H, mesh.nodes_mm)
    peak_error = abs(sum(s[1,:,last_layer])/(8length(last_layer)) - lateral(H))
    @printf("%3d elements, fluid %.0f K, p %.1f MPa, uz %.6f µm, |σxx(last layer) − σxx(surface)| %.6f MPa\n",
            length(mesh.elements), hot_K, p, 1000maximum(u[3,top]), peak_error)
    peak_error
end

@testset "GaSdf → CalculiX, constrained plate" begin
    @test_throws ArgumentError temperatures(3, 460.0)
    mktemp() do path, io
        write(io, " displacements (vx,vy,vz) for set NALL\n1 0 0 0\n")
        close(io)
        @test_throws ErrorException read_dat(path, voxel_mesh(CalculixSlab.slab_grid(4)))
    end
    check_slab(4, TREF, 6.0)
    check_slab(4, 460.0, 0.0)
    coarse = check_slab(4, 460.0, 6.0)
    fine = check_slab(8, 460.0, 6.0)
    @test coarse > 0
    @test fine ≈ coarse/2 atol=1e-4
end

@testset "CalculiX axial patch test on a hollow voxel tube" begin
    tube = TubeMesh.tube()
    @test all(==(1), tube.component)
    strain = -0.001
    result = CalculixSlab.run_ccx() do io
        export_calculix(tube, io)
        println(io, "*MATERIAL,NAME=TEST\n*ELASTIC\n$E, $NU")
        println(io, "*SOLID SECTION,ELSET=SOLID,MATERIAL=TEST\n*STEP\n*STATIC\n*BOUNDARY")
        for (i,(x,y,z)) in enumerate(tube.nodes_mm)
            x == 0 && println(io, i, ", 1, 1")
            y == 0 && println(io, i, ", 2, 2")
            z == 0 && println(io, i, ", 3, 3")
            z == 2 && println(io, i, ", 3, 3, ", strain*z)
        end
        export_calculix_output(io)
        println(io, "*END STEP")
        tube
    end
    # Uniform axial strain with free lateral contraction is exact even
    # on the stepped cross-section, whose lateral faces are parallel to Z.
    @test all(enumerate(tube.nodes_mm)) do (i, (x,y,z))
        isapprox(result.u[:,i], strain .* [-NU*x, -NU*y, z]; atol=1e-9)
    end
    @test maximum(abs, result.mechanics.von_mises_MPa .- abs(E*strain)) < 1e-4
    @test maximum(abs, result.s[3,:,:] .- E*strain) < 1e-4
    @test maximum(abs, result.s[[1,2,4,5,6],:,:]) < 1e-5
end

@testset "Hydrostatic pressure on all six face orientations" begin
    grid = SparseGrid((2,2,2), -0.5:0.5, -0.5:0.5, -0.5:0.5; bg_value=-1)
    cube = voxel_mesh(grid)
    result = CalculixSlab.run_ccx() do io
        export_calculix(cube, io)
        println(io, "*MATERIAL,NAME=TEST\n*ELASTIC\n$E, $NU")
        println(io, "*SOLID SECTION,ELSET=SOLID,MATERIAL=TEST\n*STEP\n*STATIC\n*BOUNDARY")
        for (i,p) in enumerate(cube.nodes_mm), j in 1:3
            p[j] == 0 && println(io, i, ", ", j, ", ", j)
        end
        export_calculix_pressure(cube, io, _ -> 6.0)
        export_calculix_output(io)
        println(io, "*END STEP")
        cube
    end
    @test maximum(result.mechanics.von_mises_MPa) < 1e-5
    @test maximum(abs, result.s[1:3,:,:] .+ 6) < 1e-5
    @test maximum(abs, result.s[4:6,:,:]) < 1e-5
    @test all(enumerate(cube.nodes_mm)) do (i, p)
        isapprox(result.u[:,i], (-6*(1-2NU)/E)*p; atol=1e-10)
    end
end

@testset "Thick tube under bore pressure, plane strain" begin
    @test LameTube.exact(2.0).radial == -6.0
    @test LameTube.exact(2.0).hoop == 10.0
    @test LameTube.exact(4.0).radial == 0.0
    # Resultant on half the bore equals pressure times projected area.
    mesh = TubeMesh.tube(8)
    half = export_calculix_pressure(mesh, IOBuffer(),
        f -> LameTube.bore(f) && f.center_mm[1] > 0 ? LameTube.P : 0.0)
    @test half.force_N == [6*4*2,0,0]
    coarse, medium, fine, finest = map(LameTube.check, (4,8,16,32))
    for metric in (:ur, :radial, :hoop, :axial)
        @test finest[metric] < 0.025
        @test finest[metric] < fine[metric] < medium[metric]
        @test finest[metric] < coarse[metric]/3
    end
end
