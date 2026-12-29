# Focused MSH 2.2 ASCII reader for the two physical groups in quarter.geo.
module GmshTube
using LinearAlgebra, StaticArrays, Printf
import GaSdf
using ..LameTube: A, B, P
import ..LameTube: write_mesh, write_pressure, sample_center

struct TetMesh{N}
    nodes_mm::Vector{SVector{3,Float64}}
    elements::Vector{NTuple{N,Int}}
    bore::Vector{Tuple{Int,Int}}
    volumes::Vector{Float64}
end

# CalculiX local face and edge numbers. Gmsh swaps the last two edges.
const FACES = GaSdf._TET_FACES
const EDGES = GaSdf._TET_EDGES
const DL = GaSdf._TET_DL
const GAUSS = ntuple(i -> ntuple(j -> i == j ? 0.5854101966249685 : 0.1381966011250105, 4), 4)

const gradient = GaSdf._tet_gradient
jacobian(p, L) = det(gradient(p,L))

function volume(points, ids)
    p = map(i -> points[i], ids)
    if length(ids) == 4
        d = dot(p[2]-p[1], cross(p[3]-p[1],p[4]-p[1]))
        d > 0 || error("inverted linear tetrahedron")
        return d/6
    end
    # Guard the Gmsh/CCX ordering even for curved mid-edge nodes.
    for (k,(i,j)) in enumerate(EDGES)
        norm(p[k+4] - (p[i]+p[j])/2) < 0.15norm(p[i]-p[j]) || error("misplaced mid-edge node")
    end
    d = map(L -> jacobian(p,L), GAUSS)
    minimum(d) > 0 || error("non-positive integration-point Jacobian")
    # Degree-three tetrahedral rule integrates the quadratic map's det J.
    v = GaSdf._tet_volume(p)
    v > 0 || error("non-positive tetrahedron volume")
    v
end

function read_tets(path, ::Val{N}, nt) where N
    tri, tet = N == 4 ? (2,4) : (9,11)
    points = SVector{3,Float64}[]
    cells = NTuple{N,Int}[]
    surface = Set{NTuple{3,Int}}()
    open(path) do io
        readuntil(io, "\$Nodes\n")
        for id in 1:parse(Int,readline(io))
            row = split(readline(io))
            parse(Int,row[1]) == id || error("expected consecutive node ids")
            push!(points, SVector{3,Float64}(map(x -> abs(x) < 1e-12 ? 0.0 : x,
                                                parse.(Float64,row[2:4]))))
        end
        readuntil(io, "\$Elements\n")
        for _ in 1:parse(Int,readline(io))
            row = parse.(Int,split(readline(io)))
            kind, tags, group = row[2:4]
            ids = row[4+tags:end]
            if kind == tri && group == 1
                all(i -> hypot(points[i][1],points[i][2]) ≈ A, ids) ||
                    error("off-bore pressure node")
                push!(surface, Tuple(sort(ids[1:3])))
            elseif kind == tet && group == 2
                N == 10 && ((ids[9],ids[10]) = (ids[10],ids[9]))
                push!(cells, Tuple(ids))
            else
                error("unexpected element type or physical group")
            end
        end
    end
    length(surface) == 2nt || error("incomplete bore")
    bore = Tuple{Int,Int}[]
    for (e, ids) in enumerate(cells), (side, face) in enumerate(FACES)
        key = Tuple(sort([ids[i] for i in face]))
        key in surface || continue
        delete!(surface, key)
        push!(bore, (e,side))
    end
    isempty(surface) || error("bore did not match solid faces")
    TetMesh(points, cells, bore, [volume(points,ids) for ids in cells])
end

function generate(n, order, path; gmsh=get(ENV,"GMSH","gmsh"))
    order in (1,2) || throw(ArgumentError("expected order 1 or 2"))
    nt = ceil(Int, π*(A+B)/4 * n/(B-A))
    geo = joinpath(@__DIR__, "quarter.geo")
    run(`$gmsh $geo -3 -order $order -nt 1 -v 2 -format msh2 -o $path
        -setnumber a $A -setnumber b $B -setnumber n $n -setnumber nt $nt`)
    mesh = read_tets(path, Val(order == 1 ? 4 : 10), nt)
    length(mesh.elements) == 6n*nt || error("unexpected tetrahedral subdivision")
    mesh
end

# Control with identical topology, pressure faces and degrees of freedom.
# Only the positions of mid-edge nodes change.
function straighten(mesh::TetMesh{10})
    pts = copy(mesh.nodes_mm)
    for ids in mesh.elements, (k,(i,j)) in enumerate(EDGES)
        pts[ids[4+k]] = (pts[ids[i]] + pts[ids[j]])/2
    end
    TetMesh(pts, mesh.elements, mesh.bore, [volume(pts,ids) for ids in mesh.elements])
end

write_mesh(io, mesh::TetMesh{N}) where N = GaSdf._write_ccx(mesh,io,N)

function write_pressure(io, mesh::TetMesh)
    println(io, "*DLOAD")
    for (e,side) in mesh.bore
        println(io, e, ", P", side, ", ", P)
    end
end

function sample_center(mesh::TetMesh{N}, e, u) where N
    ids = mesh.elements[e]
    # Isoparametric interpolation at L1=L2=L3=L4=1/4.
    weights = ntuple(i -> N == 10 && i <= 4 ? -0.125 : 0.25, N)
    x,y,_ = sum(i -> weights[i]*mesh.nodes_mm[ids[i]], 1:N)
    ux,uy = ntuple(j -> sum(i -> weights[i]*u[j,ids[i]], 1:N), 2)
    (; x,y,ux,uy,volume=mesh.volumes[e])
end

end
