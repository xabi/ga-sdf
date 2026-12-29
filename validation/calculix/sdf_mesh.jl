include("compare_meshes.jl")

module SdfMesh
using GaSdf, LinearAlgebra, Printf, StaticArrays
using ..TubeMesh, ..LameTube, ..GmshTube, ..CompareMeshes
using ..CalculixSlab: E, NU
using ..LameTube: A, B, P

radius(p) = hypot(p[1],p[2])

# Tangential supports at three separated nodes remove only the in-plane
# rigid modes. The analytical radial displacement satisfies all three.
function anchors(mesh)
    map((0.,2π/3,4π/3)) do θ
        target = SVector(B*cos(θ),B*sin(θ),0.5)
        argmin(p -> norm(mesh.nodes_mm[p]-target),eachindex(mesh.nodes_mm))
    end
end

function deck(io,mesh,fix,loaded)
    println(io,"*HEADING\nSparseGrid tube, plane strain, mm N MPa")
    export_calculix(mesh,io)
    println(io,"*MATERIAL,NAME=TEST\n*ELASTIC\n$E, $NU")
    println(io,"*SOLID SECTION,ELSET=SOLID,MATERIAL=TEST")
    for id in fix
        x,y,_ = mesh.nodes_mm[id]
        i,j = abs(y)>abs(x) ? (1,2) : (2,1)
        t = (-y,x)
        @printf(io,"*EQUATION\n2\n%d,%d,%.12g,%d,%d,%.12g\n",id,i,t[i],id,j,t[j])
    end
    println(io,"*STEP\n*STATIC\n*BOUNDARY\nNALL, 3, 3")
    loads = export_calculix_pressure(mesh,io,f -> (f.element,f.side) in loaded ? P : 0.)
    export_calculix_output(io)
    println(io, "*END STEP")
    loads
end

function benchmark(out; n=16, size_mm=0.4, angle_deg=40)
    mkpath(out)
    iseven(n) || throw(ArgumentError("use an even n for a 1 mm tube"))
    g = TubeMesh.tube_grid(n; layers=n÷2)
    flat = tetra_mesh(g; size_mm,angle_deg,project=false,min_wall_mm=0.65)
    curved = project_tetra_mesh(flat,g)
    fix = anchors(flat)
    # Include the rounded lip up to a circle on the flat end planes.
    # Pressure on a flat cap does no work since u_z=0 at every node.
    loaded = Set((f.element,f.side) for f in GaSdf._exposed_faces(flat)
                 if radius(f.center_mm) < (A+B)/2)
    bore = [(f.element,f.side) for f in GaSdf._exposed_faces(flat)
            if (f.element,f.side) in loaded && abs(f.center_mm[3]-0.5)<0.2 && abs(f.normal[3])<0.1]
    ids = GaSdf._tet_surface_nodes(flat)
    rows = NamedTuple[]
    for (name,m) in (("flat",flat),("projected",curved))
        path = joinpath(out,name)
        loads = open(io -> deck(io,m,fix,loaded),path*".inp","w")
        export_vtk(m,path*".vtu")
        sampled = GmshTube.TetMesh(m.nodes_mm,m.elements,bore,m.volumes_mm3)
        r = CompareMeshes.solve(sampled,4,path*".inp"; repeats=1)
        residual = [abs(Float64(sparse_sample(g,Vec3(m.nodes_mm[i])))) for i in ids]
        row = (; name, dx_mm=2/n, size_mm, elements=length(m.elements), r.dof, loaded=loads.n_faces, sampled=length(bore),
                force_xy=norm(loads.force_N[1:2]), volume=sum(m.volumes_mm3),
                m.min_det_ratio, surface_nodes=length(ids), m.limited_nodes, mean_mm=sum(residual)/length(ids),
                max_mm=maximum(residual), r.ur, r.hoop, r.inner, r.wall_min,r.wall_max)
        push!(rows,row)
        println(row)
        flush(stdout)
    end
    rows
end

function comparison(out)
    rows = vcat(benchmark(joinpath(out,"coarse")),benchmark(joinpath(out,"fine");size_mm=0.3))
    open(joinpath(out,"sdf_comparison.csv"),"w") do io
        println(io,join(keys(first(rows)),","))
        for r in rows
            println(io,join(values(r),","))
        end
    end
    rows
end

function torus_grid()
    x = -3f0:0.1f0:3f0
    g = SparseGrid((61,61,61),x,x,x)
    for I in CartesianIndices(axes(g))
        i,j,k = Tuple(I)
        g[i,j,k] = hypot(hypot(x[i],x[j])-2,x[k])-0.51
    end
    g
end

if abspath(PROGRAM_FILE) == @__FILE__
    comparison("output/calculix/sdf")
end
end
