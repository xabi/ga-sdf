include("lame.jl")
include("gmsh_tube.jl")

module CompareMeshes
using GaSdf, Printf, LinearAlgebra, StaticArrays
using Statistics: median
using ..GmshTube, ..LameTube, ..TubeMesh, ..CalculixSlab

# Evaluate the strain from the FE displacement gradient at the parametric
# centre of each loaded face. This is separate from the CCX integration-
# point stresses averaged per element in LameTube.compare.
function face_stress(x, du)
    t = normalize(SVector(-x[2], x[1], 0.0))
    E, ν = CalculixSlab.E, CalculixSlab.NU
    E/(1+ν) * (dot(t,du*t) + ν/(1-2ν)*tr(du))
end

function wall_values(mesh::GmshTube.TetMesh{N}, u) where N
    map(mesh.bore) do (e,side)
        ids = mesh.elements[e]
        p = map(i -> mesh.nodes_mm[i], ids)
        v = map(i -> SVector{3,Float64}(u[:,i]), ids)
        face = GmshTube.FACES[side]
        L = ntuple(i -> i in face ? 1/3 : 0., 4)
        if N == 4
            x = sum(i -> L[i]*p[i], 1:4)
            grad(a) = sum(i -> a[i]*GmshTube.DL[i]', 1:4)
            return face_stress(x, grad(v)/grad(p))
        end
        x = sum(i -> L[i]*(2L[i]-1)*p[i], 1:4)
        for (k,(i,j)) in enumerate(GmshTube.EDGES)
            x += 4L[i]*L[j]*p[4+k]
        end
        face_stress(x, GmshTube.gradient(v,L)/GmshTube.gradient(p,L))
    end
end

function wall_values(mesh::VoxelMesh, u)
    values = Float64[]
    for f in GaSdf._exposed_faces(mesh)
        LameTube.bore(f) || continue
        # Trilinear basis on [0,1]^3, differentiated at the face centre.
        local_x = (f.normal .+ 1) ./ 2
        du = zero(SMatrix{3,3,Float64,9})
        for (i,node) in enumerate(mesh.elements[f.element])
            c = GaSdf._HEX_OFFSETS[i]
            d = ntuple(3) do j
                prod(k -> k == j ? 2c[k]-1 : c[k] == 1 ? local_x[k] : 1-local_x[k], 1:3)
            end
            du += SVector{3,Float64}(u[:,node])*SVector(d)'
        end
        push!(values, face_stress(f.center_mm, du/mesh.spacing_mm))
    end
    values
end

# Measure only CCX (including its file I/O), never Julia compilation or parsing.
function solve(mesh, nip, deck; repeats=3)
    timer = Sys.which(get(ENV, "GNU_TIME", "time"))
    ccx = Sys.which(get(ENV, "CCX", "ccx"))
    isnothing(timer) && error("set GNU_TIME to GNU time")
    isnothing(ccx) && error("set CCX to CalculiX")
    mktempdir() do dir
        cp(deck, joinpath(dir, "case.inp"))
        cmd = addenv(Cmd(`$timer -f %M -o peak.txt $ccx -i case`; dir),
                     "OMP_NUM_THREADS"=>"1", "OPENBLAS_NUM_THREADS"=>"1")
        times = Float64[]
        memory = Int[]
        dof = 0
        for i in 1:repeats
            elapsed = @elapsed log = read(cmd, String)
            occursin("Job finished", log) && !occursin("*ERROR",log) || error(log)
            dof = parse(Int, only(match(r"number of equations\s+(\d+)",log).captures))
            push!(times, elapsed)
            push!(memory, parse(Int, strip(read(joinpath(dir,"peak.txt"),String))))
        end
        fields = CalculixSlab.read_dat(joinpath(dir,"case.dat"),mesh; nip)
        metrics = LameTube.compare((; mesh, fields...))
        wall_min, wall_max = extrema(wall_values(mesh, fields.u))
        (; dof, seconds=median(times), MiB=maximum(memory)/1024, metrics..., wall_min, wall_max)
    end
end

function benchmark(out; levels=(4,8,16,32), repeats=3, matched=false)
    mkpath(out)
    rows = NamedTuple[]
    # n=13 gives the quadratic mesh about as many free DOFs as n=32
    # for the other two families. Keep the matched case separate.
    for n in (matched ? (levels...,13) : levels), kind in (:C3D8, :C3D4, :C3D10, :C3D10_flat)
        matched && n == 13 && kind != :C3D10 && continue
        h = (LameTube.B-LameTube.A)/n
        base = joinpath(out, "$(kind)_$n")
        mesh = if kind == :C3D8
            TubeMesh.tube(n; layers=1, quarter=true)
        elseif kind == :C3D10_flat
            nt = ceil(Int, π*(LameTube.A+LameTube.B)/4/h)
            curved = GmshTube.read_tets(joinpath(out,"C3D10_$n.msh"), Val(10), nt)
            GmshTube.straighten(curved)
        else
            GmshTube.generate(n, kind == :C3D4 ? 1 : 2, base*".msh")
        end
        loads = open(io -> LameTube.write_deck(io,mesh), base*".inp", "w")
        if kind == :C3D8
            loads.force_N ≈ [LameTube.P*LameTube.A*h,LameTube.P*LameTube.A*h,0] ||
                error("incorrect pressure on the quarter tube")
        end
        nip = kind == :C3D8 ? 8 : kind == :C3D4 ? 1 : 4
        stats = solve(mesh, nip, base*".inp"; repeats)
        volume = kind == :C3D8 ? length(mesh.elements)*h^3 : sum(mesh.volumes)
        rel_volume = volume/(π/4*(LameTube.B^2-LameTube.A^2)*h)-1
        row = (; kind, n, h, elements=length(mesh.elements), nodes=length(mesh.nodes_mm),
               rel_volume, stats...)
        push!(rows, row)
        @printf("%5s n=%2d %6d eq. %6.3f s %6.1f MiB | L2 hoop %.3f%% inner %.3f%% | peak %.4f MPa | wall %.4f..%.4f MPa\n",
                kind,n,row.dof,row.seconds,row.MiB,100row.hoop,100row.inner,row.peak,row.wall_min,row.wall_max)
        flush(stdout)
    end
    open(joinpath(out,"comparison.csv"),"w") do io
        println(io, join(keys(first(rows)),","))
        for row in rows
            println(io, join(values(row),","))
        end
    end
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark("output/calculix/compare"; matched=true)
end
end
