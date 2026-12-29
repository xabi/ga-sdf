# C3D8 and VTK_HEXAHEDRON use the same corner order.
const _HEX_OFFSETS = ((0,0,0), (1,0,0), (1,1,0), (0,1,0),
                      (0,0,1), (1,0,1), (1,1,1), (0,1,1))
# Corner pairs across the negative x, y and z faces.
const _HEX_JOINS = (((1,2), (4,3), (5,6), (8,7)),
                    ((1,4), (2,3), (5,8), (6,7)),
                    ((1,5), (2,6), (3,7), (4,8)))
# CalculiX P1..P6 outward directions. Bits 0..5 indicate exposed faces.
const _HEX_NORMALS = ((0,0,-1), (0,0,1), (0,-1,0), (1,0,0), (0,1,0), (-1,0,0))
const _HEX_OPPOSITES = ((6,4), (3,5), (1,2)) # minus, plus along each axis
_hex_bit(side) = 0x01 << (side-1)

"""Conforming eight-node bricks, with 1-based connectivity and source voxel indices."""
struct VoxelMesh
    nodes_mm::Vector{SVector{3,Float64}}
    elements::Vector{NTuple{8,Int32}}
    voxels::Vector{NTuple{3,Int}}
    component::Vector{Int32}
    exposed::Vector{UInt8}
    spacing_mm::Float64
end

function _mesh_spacing(g)
    g.block_size > 0 && all(>(0), g.dims) || throw(ArgumentError("invalid grid dimensions"))
    axes_mm = (g.xs, g.ys, g.zs)
    map(length, axes_mm) == g.dims || throw(DimensionMismatch("invalid grid axes"))
    # Use the full span to avoid accumulating Float32 roundoff over long axes.
    a = axes_mm[argmax(g.dims)]
    length(a) > 1 || throw(ArgumentError("cannot infer spacing from a single sample"))
    dx = (Float64(last(a))-first(a))/(length(a)-1)
    isfinite(dx) && dx > 0 || throw(ArgumentError("invalid grid spacing"))
    for axis in axes_mm
        all(isfinite, axis) && all(i -> abs(Float64(axis[i+1])-axis[i]-dx) <= 1e-3dx,
                                   1:length(axis)-1) || throw(ArgumentError("expected cubic voxels"))
    end
    dx
end

function _mesh_voxels(g)
    B = g.block_size
    # A negated grid may be solid even outside all explicitly stored blocks.
    blocks = if g.bg_value < 0
        (Tuple(I) .- 1 for I in CartesianIndices(cld.(g.dims, B)))
    else
        sort!(union(collect(keys(g.blocks)), collect(keys(g.bg_blocks))); by=reverse)
    end
    voxels = NTuple{3,Int}[]
    for key in blocks
        blk = get(g.blocks, key, nothing)
        bg = _bg_for_key(g, key)
        isnothing(blk) && bg >= 0 && continue
        lo = key .* B
        for I in CartesianIndices(min.(B, g.dims .- lo))
            v = isnothing(blk) ? bg : blk[I]
            isnan(v) && throw(ArgumentError("NaN in voxel grid"))
            v < 0 && push!(voxels, lo .+ Tuple(I))
        end
    end
    voxels
end

# Merge corner copies only through shared faces. This preserves a slit even
# when its two sides are connected elsewhere in the same component.
function _mesh_root!(parents, i)
    while parents[i] != i
        parents[i] = parents[parents[i]]
        i = parents[i]
    end
    i
end

function _mesh_join!(parents, i, j)
    a, b = _mesh_root!(parents, i), _mesh_root!(parents, j)
    parents[max(a,b)] = min(a,b)
end

# The smallest index is the representative. After compression each entry
# points to itself or an earlier entry whose final number is already known.
function _mesh_number!(parents)
    for i in eachindex(parents)
        parents[i] = _mesh_root!(parents, i)
    end
    count = 0
    for i in eachindex(parents)
        if parents[i] == i
            count += 1
            parents[i] = count
        else
            parents[i] = parents[parents[i]]
        end
    end
    count
end

"""
    voxel_mesh(g::SparseGrid) -> VoxelMesh

Build one cubic C3D8 element per negative sample. Axes in mm locate voxel
centres, including at the grid limits. Only face neighbours share nodes.
Element e has connectivity `elements[e]`, source index `voxels[e]` and
face-connected component `component[e]`. Each component needs its own
supports in a static analysis. The stair-stepped boundary is not smoothed.
"""
function voxel_mesh(g::SparseGrid)
    dx = _mesh_spacing(g)
    isnan(g.bg_value) && throw(ArgumentError("NaN grid background"))
    voxels = _mesh_voxels(g)
    n = length(voxels)
    n > 0 || throw(ArgumentError("no solid voxels"))
    8n <= typemax(Int32) || throw(ArgumentError("too many voxel corners"))
    ids = SparseField{Int32}(g)
    corners = collect(Int32(1):Int32(8n))
    component = collect(Int32(1):Int32(n))
    exposed = fill(0x3f, n)
    # Blocks and their samples are visited in increasing z/y/x order.
    for (e, I) in enumerate(voxels)
        ids[I...] = e
        for axis in 1:3
            I[axis] == 1 && continue
            J = Base.setindex(I, I[axis]-1, axis)
            j = Int(ids[J...])
            j == 0 && continue
            minus, plus = _HEX_OPPOSITES[axis]
            exposed[e] &= ~_hex_bit(minus)
            exposed[j] &= ~_hex_bit(plus)
            _mesh_join!(component, e, j)
            for (a,b) in _HEX_JOINS[axis]
                _mesh_join!(corners, 8(e-1)+a, 8(j-1)+b)
            end
        end
    end
    _mesh_number!(component)
    nn = _mesh_number!(corners)
    nodes = SVector{3,Float64}[]
    sizehint!(nodes, nn)
    elements = Vector{NTuple{8,Int32}}(undef, n)
    origin = SVector{3,Float64}(first(g.xs), first(g.ys), first(g.zs)) .- dx/2
    for (e, I) in enumerate(voxels)
        elements[e] = ntuple(8) do c
            id = corners[8(e-1)+c]
            if id > length(nodes)
                offset = I .- 1 .+ _HEX_OFFSETS[c]
                push!(nodes, origin .+ dx .* offset)
            end
            id
        end
    end
    VoxelMesh(nodes, elements, voxels, component, exposed, dx)
end

"""
    export_calculix(mesh::VoxelMesh, filename)
    export_calculix(mesh::VoxelMesh, io::IO)

Write mesh cards for a CalculiX input deck (sets NALL and SOLID).
Materials, supports, loads and steps belong to the calling model.
"""
export_calculix(mesh::VoxelMesh, io::IO) = _write_ccx(mesh,io,8)

function _write_ccx(mesh,io,n)
    println(io, "*NODE,NSET=NALL")
    for (i,p) in enumerate(mesh.nodes_mm)
        @printf(io, "%d, %.12g, %.12g, %.12g\n", i, p...)
    end
    println(io, "*ELEMENT,TYPE=C3D$n,ELSET=SOLID")
    for (i,c) in enumerate(mesh.elements)
        println(io, i, ", ", join(c,", "))
    end
    (; n_nodes=length(mesh.nodes_mm), n_elements=length(mesh.elements))
end

export_calculix(mesh::VoxelMesh, filename::AbstractString) = _ccx_path(mesh,filename)

function _ccx_path(mesh,filename)
    mkpath(dirname(abspath(filename)))
    open(io -> export_calculix(mesh, io), filename, "w")
end

function _exposed_faces(mesh::VoxelMesh)
    dx = mesh.spacing_mm
    function face(e, side)
        solid = mesh.voxels[e]
        center = mesh.nodes_mm[mesh.elements[e][1]] .+ dx/2
        normal = _HEX_NORMALS[side]
        neighbor = solid .+ normal
        center_mm = center .+ (dx/2) .* normal
        (; element=e, side, center_mm, normal, solid, neighbor)
    end
    (face(e,side) for (e,mask) in enumerate(mesh.exposed) if !iszero(mask)
                  for side in 1:6 if !iszero(mask & _hex_bit(side)))
end

"""
    export_calculix_pressure(mesh, io, pressure_MPa)

Write a *DLOAD block inside a CalculiX step. Called once per exposed face,
`pressure_MPa(face)` returns a positive pressure in MPa or zero to skip it.
The face has `element`, `side` (1..6), `center_mm`, outward unit `normal`,
`solid` and `neighbor` voxel indices. The neighbor may lie outside the grid.
Select the fluid explicitly, including any exclusions at model cuts.

Returns the loaded face count, stair-step area in mm² and resultant in N.
Pressure acts into the solid. An empty selection is an error.
"""
export_calculix_pressure(mesh::VoxelMesh, io::IO, pressure_MPa) = _write_pressure(mesh,io,pressure_MPa)

_face_area(mesh::VoxelMesh,f) = (mesh.spacing_mm^2, mesh.spacing_mm^2 .* f.normal)

function _write_pressure(mesh,io,pressure_MPa::F) where F
    area_mm2 = 0.0
    force = zero(SVector{3,Float64})
    loads = Tuple{Int,Int,Float64}[]
    for face in _exposed_faces(mesh)
        p = Float64(pressure_MPa(face))
        isfinite(p) && p >= 0 ||
            throw(ArgumentError("invalid pressure at element $(face.element) P$(face.side)"))
        iszero(p) && continue
        push!(loads, (face.element, face.side, p))
        area, oriented = _face_area(mesh,face)
        area_mm2 += area
        force = force .- p .* oriented
    end
    isempty(loads) && throw(ArgumentError("no loaded face"))
    println(io, "*DLOAD")
    for (e, side, p) in loads
        @printf(io, "%d, P%d, %.12g\n", e, side, p)
    end
    (; n_faces=length(loads), area_mm2, force_N=force)
end
