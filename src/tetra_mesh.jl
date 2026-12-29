# C3D10 connectivity. Face triples point inward for a positive determinant.
const _TET_FACES = ((1,2,3), (1,4,2), (2,4,3), (3,4,1))
const _TET_EDGES = ((1,2), (2,3), (3,1), (1,4), (2,4), (3,4))
const _TET_DL = (SVector(-1.,-1.,-1.), SVector(1.,0.,0.), SVector(0.,1.,0.), SVector(0.,0.,1.))

"""Quadratic tetrahedra with CalculiX (element, side) boundary pairs."""
struct TetraMesh
    nodes_mm::Vector{SVector{3,Float64}}
    elements::Vector{NTuple{10,Int}}
    boundary::Vector{Tuple{Int,Int}}
    volumes_mm3::Vector{Float64}
    min_det_ratio::Float64
    limited_nodes::Int
end

function _check_shell(tris)
    isempty(tris) && throw(ArgumentError("empty isosurface"))
    parents = collect(eachindex(tris))
    edges = Dict{Tuple{Int,Int},Int}()
    for (i,t) in enumerate(tris)
        a,b,c = Int.(Tuple(t))
        for edge in ((a,b),(b,c),(c,a))
            haskey(edges,edge) && throw(ArgumentError("non-manifold or inconsistent surface"))
            edges[edge] = i
            j = get(edges,reverse(edge),0)
            j == 0 || _mesh_join!(parents,i,j)
        end
    end
    all(e -> haskey(edges,reverse(e)), keys(edges)) ||
        throw(ArgumentError("open isosurface, pad the grid with exterior samples"))
    _mesh_number!(parents) == 1 || throw(ArgumentError("expected one connected shell"))
    # Euler characteristic of the connected, oriented triangle shell.
    length(Set(Iterators.flatten(tris))) - length(edges)÷2 + length(tris)
end

# Only a physical volume is requested, so every exported MSH 2.2 element
# must be a four-node tet. Elevate in Julia to keep one node per shared edge.
function _read_gmsh_volume(io)
    readline(io) == "\$MeshFormat" && readline(io) == "2.2 0 8" || error("expected ASCII MSH 2.2")
    readuntil(io, "\$Nodes\n")
    points = SVector{3,Float64}[]
    for i in 1:parse(Int,readline(io))
        row = split(readline(io))
        parse(Int,row[1]) == i || error("nonconsecutive Gmsh node ids")
        push!(points,SVector{3,Float64}(parse.(Float64,row[2:4])))
    end
    readuntil(io, "\$Elements\n")
    tets = NTuple{4,Int}[]
    for _ in 1:parse(Int,readline(io))
        row = parse.(Int,split(readline(io)))
        row[2] == 4 && length(row) == 7+row[3] || error("expected C3D4 from Gmsh")
        push!(tets,Tuple(row[end-3:end]))
    end
    isempty(tets) && error("empty Gmsh volume")
    points, tets
end

_tet_det(p) = dot(p[2]-p[1],cross(p[3]-p[1],p[4]-p[1]))

function _quadratic_mesh(points, tets; expected_euler=nothing)
    n = length(points)
    edges = Dict{Tuple{Int,Int},Int}()
    faces = Dict{NTuple{3,Int},Tuple{Int,Int}}()
    cells = NTuple{10,Int}[]
    volumes = Float64[]
    for (e,t) in enumerate(tets)
        all(i -> 1 <= i <= n, t) || error("invalid Gmsh connectivity")
        d = _tet_det(map(i -> points[i],t))
        isfinite(d) && d > 0 || error("invalid linear tetrahedron $e")
        push!(volumes,d/6)
        for (side,f) in enumerate(_TET_FACES)
            key = Tuple(sort(SVector(map(i -> t[i],f))))
            old = get(faces,key,nothing)
            old == (0,0) && error("non-manifold volume")
            faces[key] = isnothing(old) ? (e,side) : (0,0)
        end
        mids = map(_TET_EDGES) do (i,j)
            a,b = minmax(t[i],t[j])
            get!(edges,(a,b)) do
                push!(points,(points[a]+points[b])/2)
                length(points)
            end
        end
        push!(cells,(t...,mids...))
    end
    boundary = sort!([v for v in values(faces) if v != (0,0)])
    euler = _check_shell([map(i -> cells[e][i],_TET_FACES[s]) for (e,s) in boundary])
    isnothing(expected_euler) || euler == expected_euler || error("Gmsh changed shell topology")
    TetraMesh(points,cells,boundary,volumes,1.,0)
end

function _tet_interpolate(p,L)
    x = sum(i -> L[i]*(2L[i]-1)*p[i],1:4)
    for (k,(i,j)) in enumerate(_TET_EDGES)
        x += 4L[i]*L[j]*p[4+k]
    end
    x
end

function _tet_gradient(p, L)
    J = sum(i -> (4L[i]-1) * p[i] * _TET_DL[i]', 1:4)
    for (k,(i,j)) in enumerate(_TET_EDGES)
        J += 4p[k+4] * (L[i]*_TET_DL[j] + L[j]*_TET_DL[i])'
    end
    J
end

# J is affine in barycentric coordinates. Multilinearity of det expands
# det(J) as a convex combination of 64 mixed determinants with weights
# L_i L_j L_k. Their minimum bounds det(J) everywhere, including corners.
function _tet_bound(p)
    J = ntuple(i -> _tet_gradient(p,ntuple(j -> Float64(i==j),4)),4)
    lower = Inf
    for i in 1:4, j in 1:4
        v = cross(J[i][:,1],J[j][:,2])
        for k in 1:4
            lower = min(lower,dot(v,J[k][:,3]))
        end
    end
    lower
end

# Degree-three quadrature for the volume of a quadratic tetrahedron.
function _tet_volume(p)
    d(i) = det(_tet_gradient(p,ntuple(j -> i == j ? 0.5 : 1/6,4)))
    (0.45sum(d,1:4) - 0.8det(_tet_gradient(p,ntuple(_ -> 0.25,4))))/6
end

function _tet_surface_nodes(mesh)
    mask = falses(length(mesh.nodes_mm))
    for (e,side) in mesh.boundary
        f = _TET_FACES[side]
        c = mesh.elements[e]
        for i in f
            mask[c[i]] = true
        end
        for (k,(i,j)) in enumerate(_TET_EDGES)
            i in f && j in f && (mask[c[4+k]] = true)
        end
    end
    findall(mask)
end

function _guard_projection(mesh, target)
    pts = copy(target)
    limited = falses(length(pts))
    for pass in 1:12
        bad = falses(length(pts))
        ratio = Inf
        for (e,ids) in enumerate(mesh.elements)
            r = _tet_bound(map(i -> pts[i],ids))/(6mesh.volumes_mm3[e])
            ratio = min(ratio,r)
            r >= 0.1 && continue
            for i in ids
                bad[i] = pts[i] != mesh.nodes_mm[i]
            end
        end
        if ratio >= 0.1
            v = [_tet_volume(map(i -> pts[i],ids)) for ids in mesh.elements]
            return TetraMesh(pts,mesh.elements,mesh.boundary,v,ratio,count(limited))
        end
        for i in findall(bad)
            pts[i] = (pts[i]+mesh.nodes_mm[i])/2
            limited[i] = true
        end
    end
    error("unable to certify positive C3D10 Jacobians, refine the mesh")
end

"""
    project_tetra_mesh(mesh, g)

Return a curved copy of a straight C3D10 mesh. Project exterior vertices
and edge nodes onto the local trilinear zero. Limit each move to one voxel
and halve moves near poorly shaped tets until det J is bounded below by
10% of the original determinant everywhere. Connectivity is unchanged.
The input mesh must still be straight, and `g` must have cubic voxels.
"""
function project_tetra_mesh(mesh::TetraMesh, g::SparseGrid)
    mesh.min_det_ratio == 1. && iszero(mesh.limited_nodes) ||
        throw(ArgumentError("expected a straight C3D10 mesh"))
    for ids in mesh.elements, (k,(i,j)) in enumerate(_TET_EDGES)
        mesh.nodes_mm[ids[4+k]] == (mesh.nodes_mm[ids[i]] + mesh.nodes_mm[ids[j]]) / 2 ||
            throw(ArgumentError("expected a straight C3D10 mesh"))
    end
    dx = Float32(_mesh_spacing(g))
    target = copy(mesh.nodes_mm)
    for i in _tet_surface_nodes(mesh)
        p = Vec3(target[i])
        q = _project_to_iso(g,p,0f0,dx,1f-5dx)
        norm(q-p) <= dx && abs(sparse_sample(g,q)) < 1f-3dx ||
            error("surface node $i too far from the SDF, refine the mesh")
        target[i] = q
    end
    _guard_projection(mesh,target)
end

# Probe the actual grid, not the straight-sided tetrahedral approximation.
function _check_tet_walls(mesh,g,limit)
    dx = voxel_size(g)
    for (e,side) in mesh.boundary
        ids = mesh.elements[e]
        p = Vec3(sum(i -> mesh.nodes_mm[ids[i]],_TET_FACES[side])/3)
        q = _project_to_iso(g,p,0f0,dx,1f-5dx)
        f,grad = _sparse_sample_and_grad(g,q)
        norm(q-p) <= dx ||
            error("face $e/P$side would move $(norm(q-p)) mm (> $dx mm), refine the mesh")
        abs(f) <= 1f-3dx && norm(grad) > 1f-5 ||
            error("unresolved SDF zero at $e/P$side (residual $f), refine the mesh")
        dot(grad,_tet_face(mesh,e,side).normal) > 0 ||
            error("surface faces the wrong wall at element $e, refine the mesh")
        inward = -normalize(grad)
        offset = 0.02f0dx
        origin = q + offset*inward
        sparse_sample(g,origin) < 0 || error("ambiguous wall at element $e")
        hit = sparse_raycast(g,origin,inward; t_max=limit-offset, step=0.25f0dx)
        hit.hit && hit.t+offset < limit-1f-3dx &&
            throw(ArgumentError("inward chord $(hit.t+offset) mm below $limit mm at $e/P$side near $q"))
    end
end

"""
    tetra_mesh(g::SparseGrid; size_mm, min_wall_mm=2voxel_size(g), project=true,
               gmsh=get(ENV,"GMSH","gmsh"), angle_deg=40)

Remesh a single closed SparseGrid surface with the external Gmsh CLI.
Through holes are allowed. Disconnected shells (including sealed voids)
are rejected. Probe wall thickness along inward SDF normals at remeshed
face centres. This is a sampled guard, not a global thickness certificate.
Use project=false for straight C3D10s before calling project_tetra_mesh.
"""
function tetra_mesh(g::SparseGrid; size_mm::Real, min_wall_mm::Real=2voxel_size(g),
                    project::Bool=true, gmsh=get(ENV,"GMSH","gmsh"), angle_deg::Real=40)
    dx = _mesh_spacing(g)
    h, angle = Float64(size_mm), Float64(angle_deg)
    isfinite(h) && h > 0 && 0 < angle < 180 && isfinite(min_wall_mm) &&
        min_wall_mm >= voxel_size(g) || throw(ArgumentError("invalid mesh size, angle or wall limit"))
    v,t = weld_mesh(extract_mesh(g)...; tol=dx*1e-4)
    expected_euler = _check_shell(t)
    executable = Sys.which(gmsh)
    isnothing(executable) && throw(ArgumentError("install Gmsh or set GMSH to its executable"))
    mesh = mktempdir() do dir
        _write_stl(v,t,joinpath(dir,"surface.stl"); verbose=false)
        write(joinpath(dir,"part.geo"), """
            Merge "surface.stl";
            ClassifySurfaces{$angle * Pi/180, 1, 1, Pi};
            CreateGeometry;
            Surface Loop(1) = Surface{:};
            Volume(1) = {1};
            Physical Volume(1) = {1};
            Mesh.MeshSizeMin = $h;
            Mesh.MeshSizeMax = $h;
            """)
        cmd = Cmd(`$executable part.geo -3 -nt 1 -v 2 -format msh2 -o part.msh`;dir)
        open(joinpath(dir,"gmsh.log"),"w+") do log
            process = run(pipeline(ignorestatus(cmd); stdout=log, stderr=log))
            seekstart(log)
            messages = read(log,String)
            print(stderr,messages)
            success(process) || error("Gmsh failed to mesh the surface, check angle_deg and size_mm")
            # Gmsh 4.15 can exit successfully with invalid surface elements.
            occursin(r"elements? remain[s]? invalid in surface"i,messages) &&
                error("Gmsh reported invalid surface elements, refine the mesh")
        end
        _quadratic_mesh(open(_read_gmsh_volume,joinpath(dir,"part.msh"))...; expected_euler)
    end
    _check_tet_walls(mesh,g,min_wall_mm)
    for (e,ids) in enumerate(mesh.elements)
        x = sum(i -> mesh.nodes_mm[ids[i]],1:4)/4
        sparse_sample(g,Vec3(x)) <= 0.25dx || error("element $e outside the solid, refine the mesh")
    end
    project ? project_tetra_mesh(mesh,g) : mesh
end

export_calculix(mesh::TetraMesh, io::IO) = _write_ccx(mesh,io,10)
export_calculix(mesh::TetraMesh, filename::AbstractString) = _ccx_path(mesh,filename)

# Tangents in reference coordinates. Reverse the inward face order.
function _tet_area_vector(p,f,L)
    J = _tet_gradient(p,L)
    a,b,c = map(i -> i == 1 ? zero(_TET_DL[1]) : _TET_DL[i],f)
    cross(J*(c-a), J*(b-a))/2
end

function _tet_face(mesh,e,side)
    p = map(i -> mesh.nodes_mm[i],mesh.elements[e])
    f = _TET_FACES[side]
    L = ntuple(i -> i in f ? 1/3 : 0.,4)
    center_mm = _tet_interpolate(p,L)
    normal = normalize(_tet_area_vector(p,f,L))
    (; element=e,side,center_mm,normal)
end

_exposed_faces(m::TetraMesh) = (_tet_face(m,e,s) for (e,s) in m.boundary)

function _face_area(mesh::TetraMesh,face)
    p = map(i -> mesh.nodes_mm[i],mesh.elements[face.element])
    f = _TET_FACES[face.side]
    # Degree-two triangle rule integrates the oriented area exactly.
    vectors = map(f) do k
        L = ntuple(i -> i == k ? 2/3 : i in f ? 1/6 : 0.,4)
        _tet_area_vector(p,f,L)
    end
    sum(norm,vectors)/3, sum(vectors)/3
end

"""Select C3D10 faces by element, side, center_mm and outward normal.
Return quadrature area in mm² and integrated pressure resultant in N."""
export_calculix_pressure(mesh::TetraMesh, io::IO, pressure_MPa) =
    _write_pressure(mesh,io,pressure_MPa)
