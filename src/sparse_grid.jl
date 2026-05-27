# ============================================================
#  sparse_grid.jl — Block-sparse 3D voxel grid (VDB-style)
# ============================================================
#
#  Stores Float32 values in chunks of size B³ (default B=16).
#  Chunks are allocated only when at least one voxel deviates
#  significantly from the background value — typically only
#  the chunks near the SDF zero-surface.
#
#  Memory: O(N_active_chunks × B³) instead of O(nx*ny*nz).
#  Typical reduction: 5-10× on aerospike junction geometries.
#
#  This type is intentionally minimal: getindex/setindex! +
#  densify/sparsify for interop with existing dense-grid code.
#  Carving/painting operations should densify() first; the
#  benefit is at the storage end (voxelize output, .jls files,
#  marching cubes input) rather than during compute.

const SPARSE_BLOCK_SIZE = 16

"""
    SparseGrid(dims, xs, ys, zs; bg_value=1f0, block_size=16)

Block-sparse 3D scalar grid. Logical dimensions are `dims=(nx,ny,nz)`;
only chunks `block_size³` containing values that differ from `bg_value`
are physically allocated.

Indexing is 1-based and dense-compatible: `g[i,j,k]` returns `bg_value`
when the containing chunk is not allocated. Writes auto-allocate.
"""
mutable struct SparseGrid
    block_size::Int
    dims::NTuple{3,Int}
    blocks::Dict{NTuple{3,Int}, Array{Float32,3}}
    # Per-block background value for non-allocated blocks. Lets us distinguish
    # "deep inside" (large negative) from "far outside" (large positive) when
    # neighbour MC reads cross a block boundary — without it, a global
    # bg_value=0 creates phantom zero-crossings at active/inactive interfaces.
    bg_blocks::Dict{NTuple{3,Int}, Float32}
    bg_value::Float32
    xs::Vector{Float32}
    ys::Vector{Float32}
    zs::Vector{Float32}
end

function SparseGrid(dims::NTuple{3,Int}, xs, ys, zs;
                    bg_value::Real = 1f0,
                    block_size::Int = SPARSE_BLOCK_SIZE)
    SparseGrid(block_size, dims,
               Dict{NTuple{3,Int}, Array{Float32,3}}(),
               Dict{NTuple{3,Int}, Float32}(),
               Float32(bg_value),
               collect(Float32, xs), collect(Float32, ys), collect(Float32, zs))
end

@inline _bg_for_key(g::SparseGrid, key::NTuple{3,Int}) =
    get(g.bg_blocks, key, g.bg_value)

# ── Array-like API ────────────────────────────────────────────────────────────

Base.size(g::SparseGrid) = g.dims
Base.size(g::SparseGrid, d::Int) = g.dims[d]
Base.length(g::SparseGrid) = prod(g.dims)
Base.axes(g::SparseGrid) = (Base.OneTo(g.dims[1]), Base.OneTo(g.dims[2]), Base.OneTo(g.dims[3]))
Base.eltype(::SparseGrid) = Float32
Base.eltype(::Type{SparseGrid}) = Float32

@inline function _block_key(g::SparseGrid, i::Int, j::Int, k::Int)
    B = g.block_size
    ((i - 1) ÷ B, (j - 1) ÷ B, (k - 1) ÷ B)
end

@inline function _local_idx(g::SparseGrid, i::Int, j::Int, k::Int)
    B = g.block_size
    ((i - 1) % B + 1, (j - 1) % B + 1, (k - 1) % B + 1)
end

@inline function Base.getindex(g::SparseGrid, i::Int, j::Int, k::Int)
    @boundscheck (1 <= i <= g.dims[1] && 1 <= j <= g.dims[2] && 1 <= k <= g.dims[3]) ||
        throw(BoundsError(g, (i, j, k)))
    key = _block_key(g, i, j, k)
    blk = get(g.blocks, key, nothing)
    blk === nothing && return _bg_for_key(g, key)
    li, lj, lk = _local_idx(g, i, j, k)
    @inbounds blk[li, lj, lk]
end

@inline function Base.setindex!(g::SparseGrid, val::Real, i::Int, j::Int, k::Int)
    @boundscheck (1 <= i <= g.dims[1] && 1 <= j <= g.dims[2] && 1 <= k <= g.dims[3]) ||
        throw(BoundsError(g, (i, j, k)))
    key = _block_key(g, i, j, k)
    blk = get(g.blocks, key, nothing)
    if blk === nothing
        blk = fill(_bg_for_key(g, key), g.block_size, g.block_size, g.block_size)
        g.blocks[key] = blk
    end
    li, lj, lk = _local_idx(g, i, j, k)
    @inbounds blk[li, lj, lk] = Float32(val)
    val
end

# ── Stats / introspection ────────────────────────────────────────────────────

"""
    active_blocks(g::SparseGrid) → iterator of (key, block_array) pairs
"""
active_blocks(g::SparseGrid) = pairs(g.blocks)

"""
    n_active(g::SparseGrid) → Int

Number of allocated chunks.
"""
n_active(g::SparseGrid) = length(g.blocks)

"""
    occupancy(g::SparseGrid) → Float64

Fraction of total chunks that are allocated. 1.0 = fully dense.
"""
function occupancy(g::SparseGrid)
    B = g.block_size
    n_total = cld(g.dims[1], B) * cld(g.dims[2], B) * cld(g.dims[3], B)
    n_total == 0 ? 0.0 : Float64(n_active(g)) / Float64(n_total)
end

"""
    memory_bytes(g::SparseGrid) → Int

Approximate bytes used by the sparse storage (block data + Dict overhead).
"""
function memory_bytes(g::SparseGrid)
    block_bytes = sizeof(Float32) * g.block_size^3
    # Dict overhead: roughly key + value pointer + hash slot, ~50 bytes per entry
    active_bytes = block_bytes * n_active(g) + 50 * n_active(g)
    bg_bytes     = (sizeof(Float32) + 50) * length(g.bg_blocks)
    active_bytes + bg_bytes
end

function Base.show(io::IO, g::SparseGrid)
    B = g.block_size
    n_total = cld(g.dims[1], B) * cld(g.dims[2], B) * cld(g.dims[3], B)
    occ_pct = round(100 * occupancy(g), digits=1)
    mb = memory_bytes(g) / 1024^2
    dense_mb = (prod(g.dims) * sizeof(Float32)) / 1024^2
    @printf(io, "SparseGrid %d×%d×%d  chunks %d/%d (%.1f%%)  %.1f MB (dense=%.1f MB)",
        g.dims[1], g.dims[2], g.dims[3],
        n_active(g), n_total, occ_pct, mb, dense_mb)
end

# ── Conversion ────────────────────────────────────────────────────────────────

"""
    densify(g::SparseGrid) → Array{Float32,3}

Materialise a full dense array. Empty regions are filled with `bg_value`.
"""
function densify(g::SparseGrid)
    arr = fill(g.bg_value, g.dims...)
    B = g.block_size
    # First fill non-allocated blocks with their per-block bg
    for (key, bg) in g.bg_blocks
        haskey(g.blocks, key) && continue
        bi, bj, bk = key
        i0 = bi * B + 1; i1 = min(i0 + B - 1, g.dims[1])
        j0 = bj * B + 1; j1 = min(j0 + B - 1, g.dims[2])
        k0 = bk * B + 1; k1 = min(k0 + B - 1, g.dims[3])
        @inbounds arr[i0:i1, j0:j1, k0:k1] .= bg
    end
    # Then overlay allocated blocks
    for (key, blk) in g.blocks
        bi, bj, bk = key
        i0 = bi * B + 1; i1 = min(i0 + B - 1, g.dims[1])
        j0 = bj * B + 1; j1 = min(j0 + B - 1, g.dims[2])
        k0 = bk * B + 1; k1 = min(k0 + B - 1, g.dims[3])
        li_max = i1 - i0 + 1
        lj_max = j1 - j0 + 1
        lk_max = k1 - k0 + 1
        @inbounds arr[i0:i1, j0:j1, k0:k1] .= @view blk[1:li_max, 1:lj_max, 1:lk_max]
    end
    arr
end

"""
    sparsify(arr::Array{Float32,3}, xs, ys, zs; bg_value=1f0, threshold=1f-4, block_size=16)
        → SparseGrid

Convert a dense grid to sparse storage. A block is allocated iff any voxel
within it differs from `bg_value` by more than `threshold`.
"""
function sparsify(arr::Array{Float32,3}, xs, ys, zs;
                  bg_value::Real = 1f0,
                  threshold::Real = 1f-4,
                  block_size::Int = SPARSE_BLOCK_SIZE)
    bg = Float32(bg_value)
    th = Float32(threshold)
    nx, ny, nz = size(arr)
    g = SparseGrid((nx, ny, nz), xs, ys, zs; bg_value=bg, block_size=block_size)
    B = block_size
    for bk in 0:cld(nz, B)-1, bj in 0:cld(ny, B)-1, bi in 0:cld(nx, B)-1
        i0 = bi * B + 1; i1 = min(i0 + B - 1, nx)
        j0 = bj * B + 1; j1 = min(j0 + B - 1, ny)
        k0 = bk * B + 1; k1 = min(k0 + B - 1, nz)
        # Check if any voxel in block differs from bg
        active = false
        @inbounds for k in k0:k1, j in j0:j1, i in i0:i1
            if abs(arr[i,j,k] - bg) > th
                active = true; break
            end
        end
        if active
            blk = fill(bg, B, B, B)
            li_max = i1 - i0 + 1
            lj_max = j1 - j0 + 1
            lk_max = k1 - k0 + 1
            @inbounds blk[1:li_max, 1:lj_max, 1:lk_max] .= @view arr[i0:i1, j0:j1, k0:k1]
            g.blocks[(bi, bj, bk)] = blk
        end
    end
    g
end

# ── Block-wise merge ─────────────────────────────────────────────────────────

"""
    sparse_min!(dst::SparseGrid, src::SparseGrid)

In-place element-wise min: `dst[i,j,k] = min(dst[i,j,k], src[i,j,k])`.
Requires both grids to share dims and block_size. Iterates blocks of `src`:
allocates dst blocks where src is active but dst is not. bg_blocks are
honoured for the unallocated side.
"""
function sparse_min!(dst::SparseGrid, src::SparseGrid)
    dst.dims == src.dims || error("sparse_min! dim mismatch: $(dst.dims) vs $(src.dims)")
    dst.block_size == src.block_size || error("sparse_min! block_size mismatch")
    B = dst.block_size

    # Visit every block touched by src (both active and bg_blocks).
    keys_seen = Set{NTuple{3,Int}}()
    for key in keys(src.blocks); push!(keys_seen, key); end
    for key in keys(src.bg_blocks); push!(keys_seen, key); end

    for key in keys_seen
        src_blk = get(src.blocks, key, nothing)
        src_bg  = get(src.bg_blocks, key, src.bg_value)
        dst_blk = get(dst.blocks, key, nothing)
        dst_bg  = get(dst.bg_blocks, key, dst.bg_value)

        if src_blk === nothing
            # src is uniform src_bg at this block — only update dst if src_bg < dst's value somewhere.
            if dst_blk === nothing
                # Both uniform: take min of bg values; only store if it changes dst.
                new_bg = min(dst_bg, src_bg)
                new_bg < dst_bg && (dst.bg_blocks[key] = new_bg)
            else
                # dst has data, src uniform: per-voxel min with the constant.
                @inbounds for i in eachindex(dst_blk)
                    v = dst_blk[i]
                    if src_bg < v
                        dst_blk[i] = src_bg
                    end
                end
            end
        else
            # src has data.
            if dst_blk === nothing
                # Allocate dst block initialized to dst_bg, then take min with src.
                new_blk = fill(dst_bg, B, B, B)
                @inbounds for i in eachindex(new_blk)
                    new_blk[i] = min(new_blk[i], src_blk[i])
                end
                dst.blocks[key] = new_blk
            else
                @inbounds for i in eachindex(dst_blk)
                    v = src_blk[i]
                    if v < dst_blk[i]
                        dst_blk[i] = v
                    end
                end
            end
        end
    end
    dst
end

"""
    sparse_erase_where_negative!(dst::SparseGrid, mask::SparseGrid, fill_val::Real)

For each voxel of `mask` whose value is < 0, set `dst[i,j,k] = fill_val`.
Used to "punch out" channel paths from a solid grid during assembly.
"""
function sparse_erase_where_negative!(dst::SparseGrid, mask::SparseGrid, fill_val::Real)
    dst.dims == mask.dims || error("sparse_erase_where_negative! dim mismatch")
    dst.block_size == mask.block_size || error("block_size mismatch")
    fv = Float32(fill_val)

    for (key, mblk) in mask.blocks
        # Skip blocks that have no negative voxel
        any_neg = false
        @inbounds for v in mblk
            if v < 0f0; any_neg = true; break; end
        end
        any_neg || continue

        dst_blk = get(dst.blocks, key, nothing)
        if dst_blk === nothing
            # Need to materialise dst block at its current bg, then punch.
            dst_blk = fill(get(dst.bg_blocks, key, dst.bg_value), dst.block_size, dst.block_size, dst.block_size)
            dst.blocks[key] = dst_blk
        end
        @inbounds for i in eachindex(mblk)
            mblk[i] < 0f0 && (dst_blk[i] = fv)
        end
    end
    dst
end
