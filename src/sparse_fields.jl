# Physical fields share the coordinate axes of a SparseGrid, but allocate
# independent blocks: temperature and velocity need not follow the SDF band.
struct SparseField{T} <: AbstractBlockGrid{T}
    block_size::Int
    dims::NTuple{3,Int}
    blocks::Dict{NTuple{3,Int},Array{T,3}}
    bg_value::T
    xs::Vector{Float32}
    ys::Vector{Float32}
    zs::Vector{Float32}
end

"""ScalarField(grid; bg_value=0.0) stores Float64 samples in the grid frame."""
const ScalarField = SparseField{Float64}

"""VectorField(grid; bg_value=(0,0,0)) stores three Float64 components per sample."""
const VectorField = SparseField{SVector{3,Float64}}

function SparseField{T}(g::SparseGrid; bg_value=zero(T)) where T
    g.block_size > 0 || throw(ArgumentError("expected a positive block size"))
    for (n, axis) in zip(g.dims, (g.xs, g.ys, g.zs))
        length(axis) == n || throw(DimensionMismatch("axis length does not match grid"))
        all(isfinite, axis) && all(i -> axis[i] < axis[i+1], 1:n-1) ||
            throw(ArgumentError("expected finite increasing coordinates"))
    end
    SparseField{T}(g.block_size, g.dims, Dict{NTuple{3,Int},Array{T,3}}(),
                   T(bg_value), g.xs, g.ys, g.zs)
end

Base.eltype(::SparseField{T}) where T = T
Base.eltype(::Type{SparseField{T}}) where T = T
_bg_for_key(f::SparseField, key) = f.bg_value
memory_bytes(f::SparseField{T}) where T = n_active(f) * (sizeof(T) * f.block_size^3 + 50)

@inline Base.getindex(f::SparseField, I::CartesianIndex{3}) = f[Tuple(I)...]
@inline Base.setindex!(f::SparseField, v, I::CartesianIndex{3}) = setindex!(f, v, Tuple(I)...)

function Base.setindex!(f::SparseField{T}, v, i::Int, j::Int, k::Int) where T
    @boundscheck (1 <= i <= f.dims[1] && 1 <= j <= f.dims[2] && 1 <= k <= f.dims[3]) ||
        throw(BoundsError(f, (i,j,k)))
    value = T(v)
    key = _block_key(f, i, j, k)
    block = get(f.blocks, key, nothing)
    if isnothing(block)
        isequal(value, f.bg_value) && return f
        block = fill(f.bg_value, f.block_size, f.block_size, f.block_size)
        f.blocks[key] = block
    end
    @inbounds block[_local_idx(f, i, j, k)...] = value
    f
end

function _check_field_grid(f::SparseField, g::SparseGrid)
    f.dims == g.dims && f.block_size == g.block_size &&
        f.xs == g.xs && f.ys == g.ys && f.zs == g.zs ||
        throw(DimensionMismatch("field and grid must share coordinates and block layout"))
end

# Use actual axis coordinates, including the final node, rather than accumulating
# the rounding error of a Float32 step over a long axis.
@inline function _field_axis(axis, x)
    i = min(searchsortedlast(axis, x), length(axis)-1)
    dx = Float64(axis[i+1]) - axis[i]
    i, (Float64(x) - axis[i])/dx, inv(dx)
end

@inline function _field_cell(f, p)
    all(n -> n >= 2, f.dims) && first(f.xs) <= p[1] <= last(f.xs) &&
        first(f.ys) <= p[2] <= last(f.ys) && first(f.zs) <= p[3] <= last(f.zs) ||
        return nothing
    i, tx, ix = _field_axis(f.xs, p[1])
    j, ty, iy = _field_axis(f.ys, p[2])
    k, tz, iz = _field_axis(f.zs, p[3])
    (_cell_corners(f, i, j, k), tx, ty, tz, SVector(ix, iy, iz))
end

"""
    sparse_sample(field, p::Vec3)

Trilinear value at world coordinates in mm. Unwritten voxels, positions
outside the axes and grids without a full 3D cell use the field background.
"""
function sparse_sample(f::SparseField, p::Vec3)
    c = _field_cell(f, p)
    isnothing(c) ? f.bg_value : _trilinear(c[1], c[2], c[3], c[4])
end

"""
    field_gradient(field::ScalarField, p::Vec3)

Analytical gradient of the trilinear interpolant in field units per mm.
Use the cell on the positive side of a knot, the last cell at the upper
boundary, and zero outside the grid.
"""
function field_gradient(f::ScalarField, p::Vec3)
    c = _field_cell(f, p)
    isnothing(c) ? zero(SVector{3,Float64}) : last(_trilinear_grad(c...))
end

@inline function _accumulate_field(acc, value, n=1)
    lo = acc.count == 0 ? value : min.(acc.lo, value)
    hi = acc.count == 0 ? value : max.(acc.hi, value)
    (; count=acc.count+n, total=acc.total+n*value, lo, hi)
end

"""
    field_stats(f [, grid]; region=:all, mask=nothing)

Count, sum, mean, minimum and maximum (componentwise for vectors), including
unwritten background voxels. Intersect an optional Boolean mask with the
selected region. Pass the aligned SDF for :solid (< 0) or :fluid (>= 0,
including exterior voids). Empty selections have zero sum and missing extrema
and mean. Without a mask only blocks carrying data or SDF overrides are visited.
"""
function field_stats(f::SparseField{T}, grid::Union{Nothing,SparseGrid}=nothing;
                     region=:all, mask::Union{Nothing,AbstractArray{Bool,3}}=nothing) where T
    region in (:all, :solid, :fluid) || throw(ArgumentError("invalid region"))
    !isnothing(grid) && _check_field_grid(f, grid)
    region !== :all && isnothing(grid) && throw(ArgumentError("region requires a grid"))
    selected(sdf) = region === :all || (region === :solid ? sdf < 0 : sdf >= 0)
    acc = (count=0, total=zero(T), lo=zero(T), hi=zero(T))
    if !isnothing(mask)
        axes(mask) == axes(f) || throw(DimensionMismatch("mask axes must match field"))
        for I in CartesianIndices(mask)
            mask[I] || continue
            region === :all || selected(grid[Tuple(I)...]) || continue
            acc = _accumulate_field(acc, f[I])
        end
    else
        keys_to_visit = region === :all ? keys(f.blocks) :
            union(keys(f.blocks), keys(grid.blocks), keys(grid.bg_blocks))
        remaining = length(f)
        for key in keys_to_visit
            offset = key .* f.block_size
            dims = min.(f.dims .- offset, f.block_size)
            remaining -= prod(dims)
            for I in CartesianIndices(dims)
                idx = offset .+ Tuple(I)
                region === :all || selected(grid[idx...]) || continue
                acc = _accumulate_field(acc, f[idx...])
            end
        end
        if remaining > 0 && (region === :all || selected(grid.bg_value))
            acc = _accumulate_field(acc, f.bg_value, remaining)
        end
    end
    (; acc.count, sum=acc.total, mean=acc.count == 0 ? missing : acc.total/acc.count,
       minimum=acc.count == 0 ? missing : acc.lo, maximum=acc.count == 0 ? missing : acc.hi)
end
