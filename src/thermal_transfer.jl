# One-way transfer from the cell-centred conduction solver to FE nodes.
_valid_kelvin(t) = isfinite(t) && t >= 0

function _check_nodal_temperature(mesh, T_K)
    axes(T_K) == (eachindex(mesh.nodes_mm),) ||
        throw(DimensionMismatch("one temperature per mesh node required"))
    all(_valid_kelvin,T_K) || throw(ArgumentError("invalid nodal temperature in K"))
end

"""
    nodal_temperatures(mesh, g::SparseGrid, result) -> Vector{Float64}

Transfer a converged solve_solid_conduction result to all C3D8 or C3D10
nodes in mesh order, in K. Use the same geometry grid as for the solve.
Undefined metal temperatures are rejected. Fluid samples are never used.
"""
function nodal_temperatures(mesh, g::SparseGrid, result)
    _check_field_grid(result.T,g)
    result.converged || throw(ArgumentError("conduction solve did not converge"))
    result.n_unanchored == 0 || throw(ArgumentError("thermally unanchored solid"))
    all(w -> _valid_kelvin(w.T_K) && isfinite(w.area_mm2) && w.area_mm2 > 0, result.walls) ||
        throw(ArgumentError("invalid wall data"))
    T = _transfer_temperature(mesh,g,result)
    _check_nodal_temperature(mesh,T)
    T
end

function _metal_temperature(T,I)
    t = T[I...]
    _valid_kelvin(t) || throw(ArgumentError("missing or invalid metal temperature at $I"))
    t
end

# Use connectivity rather than coordinate lookup. Two separate solids can
# share geometric corners without sharing a displacement or a temperature.
function _transfer_temperature(mesh::VoxelMesh,g,result)
    n = length(mesh.nodes_mm)
    totals, weights = zeros(n), zeros(n)
    wall_sum, area = zeros(n), zeros(n)
    wall = Dict((w.solid,w.open) => (w.T_K,w.area_mm2) for w in result.walls)
    dx = mesh.spacing_mm
    isapprox(_mesh_spacing(g),dx; rtol=1e-5) || throw(DimensionMismatch("wrong voxel size"))
    for (e,I) in enumerate(mesh.voxels)
        ids = mesh.elements[e]
        all(a -> 1 <= I[a] <= g.dims[a], 1:3) && g[I...] < 0 &&
            norm(mesh.nodes_mm[ids[1]] .+ dx/2 .- _voxel_point(g,I)) < 0.01dx ||
            throw(ArgumentError("voxel mesh does not match grid at $I"))
        t = _metal_temperature(result.T,I)
        for id in ids
            totals[id] += t
            weights[id] += 1
        end
        for side in 1:6
            iszero(mesh.exposed[e] & _hex_bit(side)) && continue
            normal = _HEX_NORMALS[side]
            data = get(wall,(I,I .+ normal),nothing)
            isnothing(data) && continue
            Tw,A = data
            axis = findfirst(!iszero,normal)
            for (j,id) in enumerate(ids)
                2*_HEX_OFFSETS[j][axis]-1 == normal[axis] || continue
                wall_sum[id] += A*Tw
                area[id] += A
            end
        end
    end
    [area[i] > 0 ? wall_sum[i]/area[i] : totals[i]/weights[i] for i in 1:n]
end

# Keep the stencil on the metal side of the nearest grid corner. Two
# face-neighbour steps supply tangential samples even near a convex edge.
function _thermal_stencil!(indices,g,p,lo)
    empty!(indices)
    d2 = Inf
    for offset in _HEX_OFFSETS
        I = lo .+ offset
        g[I...] < 0 || continue
        d = sum(abs2,p-_voxel_point(g,I))
        if d < d2
            d2 = d
            empty!(indices)
            push!(indices,I)
        end
    end
    isempty(indices) && throw(ArgumentError("no adjacent metal at $p"))
    first = 1
    for _ in 1:2
        last = length(indices)
        for i in first:last, step in _FACE_STEPS
            I = indices[i] .+ step
            all(a -> 1 <= I[a] <= g.dims[a],1:3) || continue
            g[I...] < 0 && !(I in indices) && push!(indices,I)
        end
        first = last+1
    end
    indices
end

# Centred weighted affine least squares. The covariance pseudoinverse
# leaves unresolved gradient components zero on thin / planar stencils.
function _boundary_temperature(g,w,p,lo,indices)
    dx = Float64(voxel_size(g))
    s = t = 0.0
    v = b = zero(SVector{3,Float64})
    M = zero(SMatrix{3,3,Float64,9})
    low, high = Inf, -Inf
    for I in _thermal_stencil!(indices,g,p,lo)
        center = SVector{3,Float64}(_voxel_point(g,I))
        for side in 0:6
            if side == 0
                temp = _metal_temperature(w.T,I)
                q = center
            else
                J = I .+ _FACE_STEPS[side]
                temp = get(w.faces,(I,J),nothing)
                isnothing(temp) && continue
                # Same zero crossing as the edge used by WallTemperature.
                a, c = Float64(g[I...]), Float64(g[J...])
                c >= 0 || throw(ArgumentError("inconsistent wall at $I, $J"))
                q = center + (a/(a-c))*(_voxel_point(g,J)-center)
            end
            x = (q-p)/dx
            r2 = dot(x,x)
            r2 < 1e-14 && return temp
            weight = 1/r2
            s += weight
            t += weight*temp
            v += weight*x
            b += (weight*temp)*x
            M += weight*x*x'
            low,high = min(low,temp),max(high,temp)
        end
    end
    low == high && return low
    C = M - v*v'/s
    rhs = b - v*(t/s)
    slope = det(C) > 1e-9*tr(C)^3 ? C \ rhs : pinv(C;rtol=1e-8)*rhs
    clamp((t-dot(v,slope))/s,low,high)
end

function _transfer_temperature(mesh::TetraMesh,g,result)
    w = WallTemperature(result)
    indices = NTuple{3,Int}[]
    axes_mm = (g.xs,g.ys,g.zs)
    map(mesh.nodes_mm) do p
        all(a -> length(a) >= 2,axes_mm) &&
            all(i -> first(axes_mm[i]) <= p[i] <= last(axes_mm[i]),1:3) ||
            throw(ArgumentError("node outside thermal grid at $p"))
        cell = map(_field_axis,axes_mm,Tuple(p))
        lo = map(first,cell)
        if all(<(0),_cell_corners(g,lo...))
            T = _cell_corners(w.T,lo...)
            all(_valid_kelvin,T) || throw(ArgumentError("incomplete thermal field near $p"))
            return _trilinear(T, map(c -> c[2],cell)...)
        end
        _boundary_temperature(g,w,p,lo,indices)
    end
end

"""
    export_calculix_temperature(mesh, io, T_K)

Write one *TEMPERATURE card inside a mechanical step. Supply absolute
temperatures in K. The calling deck sets *INITIAL CONDITIONS and *EXPANSION.
"""
function export_calculix_temperature(mesh::Union{VoxelMesh,TetraMesh}, io::IO,
                                     T_K::AbstractVector{<:Real})
    _check_nodal_temperature(mesh,T_K)
    println(io,"*TEMPERATURE")
    for (id,t) in enumerate(T_K)
        @printf(io,"%d, %.12g\n",id,t)
    end
    (; n_nodes=length(T_K), min_K=minimum(T_K), max_K=maximum(T_K))
end
