# ============================================================
#  sparse_grid.jl — Block-sparse 3D voxel grid (PicoGK/VDB-style)
# ============================================================
#
#  Stores Float32 SDF values (negative = inside solid, positive = outside)
#  in chunks of size B³ (default B=16). Chunks are allocated only near the
#  zero-surface narrow band; unallocated chunks carry a per-block background
#  value (`bg_blocks`) preserving inside/outside sign across block boundaries.
#
#  Provides PicoGK-style voxel-domain operations directly in sparse storage:
#    - Booleans    : sparse_union!, sparse_intersect!, sparse_subtract!,
#                    sparse_smooth_union!, sparse_negate! (+ non-mutating)
#    - Morphology  : sparse_redistance!, sparse_offset, sparse_double_offset,
#                    sparse_fillet, sparse_round, sparse_smooth, sparse_shell
#    - Queries     : sparse_sample, sparse_normal, sparse_closest_point,
#                    sparse_raycast, sparse_volume_mm3, sparse_surface_area_mm2,
#                    sparse_bbox
#    - Maintenance : empty_like, copy, sparse_compact!, voxel_size

const SPARSE_BLOCK_SIZE = 16

# Shared indexing and block layout. Only SparseGrid carries SDF semantics.
abstract type AbstractBlockGrid{T} end

"""
    SparseGrid(dims, xs, ys, zs; bg_value=1f0, block_size=16)

Block-sparse 3D scalar grid. Logical dimensions are `dims=(nx,ny,nz)`;
only chunks `block_size³` containing active narrow-band voxels are allocated.
Indexing is 1-based and dense-compatible: `g[i,j,k]` returns the block's
background value when unallocated; writes auto-allocate.
"""
mutable struct SparseGrid <: AbstractBlockGrid{Float32}
    block_size::Int
    dims::NTuple{3,Int}
    blocks::Dict{NTuple{3,Int}, Array{Float32,3}}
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

"""
    voxel_size(g::SparseGrid) → Float32

Uniform grid spacing Δx [mm].
"""
voxel_size(g::AbstractBlockGrid) = length(g.xs) > 1 ? Float32(g.xs[2] - g.xs[1]) : 1f0

"""
    empty_like(g::SparseGrid; bg_value=1f0) → SparseGrid

Create an empty `SparseGrid` with the same coordinates, dimensions, and block size.
"""
function empty_like(g::SparseGrid; bg_value::Real = 1f0)
    SparseGrid(g.block_size, g.dims,
               Dict{NTuple{3,Int}, Array{Float32,3}}(),
               Dict{NTuple{3,Int}, Float32}(),
               Float32(bg_value),
               copy(g.xs), copy(g.ys), copy(g.zs))
end

function Base.copy(g::SparseGrid)
    blocks_copy = Dict{NTuple{3,Int}, Array{Float32,3}}()
    sizehint!(blocks_copy, length(g.blocks))
    for (k, blk) in g.blocks
        blocks_copy[k] = copy(blk)
    end
    SparseGrid(g.block_size, g.dims, blocks_copy, copy(g.bg_blocks),
               g.bg_value, copy(g.xs), copy(g.ys), copy(g.zs))
end

# ── Array-like API ────────────────────────────────────────────────────────────

Base.size(g::AbstractBlockGrid) = g.dims
Base.size(g::AbstractBlockGrid, d::Int) = g.dims[d]
Base.length(g::AbstractBlockGrid) = prod(g.dims)
Base.axes(g::AbstractBlockGrid) = (Base.OneTo(g.dims[1]), Base.OneTo(g.dims[2]), Base.OneTo(g.dims[3]))
Base.eltype(::SparseGrid) = Float32
Base.eltype(::Type{SparseGrid}) = Float32

@inline function _block_key(g::AbstractBlockGrid, i::Int, j::Int, k::Int)
    B = g.block_size
    ((i - 1) ÷ B, (j - 1) ÷ B, (k - 1) ÷ B)
end

@inline function _local_idx(g::AbstractBlockGrid, i::Int, j::Int, k::Int)
    B = g.block_size
    ((i - 1) % B + 1, (j - 1) % B + 1, (k - 1) % B + 1)
end

@inline function Base.getindex(g::AbstractBlockGrid, i::Int, j::Int, k::Int)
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

active_blocks(g::AbstractBlockGrid) = pairs(g.blocks)
n_active(g::AbstractBlockGrid) = length(g.blocks)

function occupancy(g::AbstractBlockGrid)
    B = g.block_size
    n_total = cld(g.dims[1], B) * cld(g.dims[2], B) * cld(g.dims[3], B)
    n_total == 0 ? 0.0 : Float64(n_active(g)) / Float64(n_total)
end

function memory_bytes(g::SparseGrid)
    block_bytes = sizeof(Float32) * g.block_size^3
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

# ── Conversion & Compaction ──────────────────────────────────────────────────

function densify(g::SparseGrid)
    arr = fill(g.bg_value, g.dims...)
    B = g.block_size
    for (key, bg) in g.bg_blocks
        haskey(g.blocks, key) && continue
        bi, bj, bk = key
        i0 = bi * B + 1; i1 = min(i0 + B - 1, g.dims[1])
        j0 = bj * B + 1; j1 = min(j0 + B - 1, g.dims[2])
        k0 = bk * B + 1; k1 = min(k0 + B - 1, g.dims[3])
        @inbounds arr[i0:i1, j0:j1, k0:k1] .= bg
    end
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

"""
    sparse_compact!(g::SparseGrid; min_abs=2f0 * voxel_size(g))

Deallocate blocks that are strictly inside or strictly outside with all voxel
magnitudes exceeding `min_abs`, moving their sign-preserving representative
value into `g.bg_blocks`. Frees memory after booleans and morphological ops.
"""
function sparse_compact!(g::SparseGrid; min_abs::Real = 2f0 * voxel_size(g))
    th = Float32(min_abs)
    B  = g.block_size
    nx, ny, nz = g.dims
    to_drop = Tuple{NTuple{3,Int}, Float32}[]

    for (key, blk) in g.blocks
        bi, bj, bk = key
        li_max = min(B, nx - bi * B)
        lj_max = min(B, ny - bj * B)
        lk_max = min(B, nz - bk * B)
        all_pos = true
        all_neg = true
        min_mag = Inf32
        @inbounds for lk in 1:lk_max, lj in 1:lj_max, li in 1:li_max
            v = blk[li, lj, lk]
            v >= 0f0 ? (all_neg = false) : (all_pos = false)
            av = abs(v)
            av < min_mag && (min_mag = av)
        end
        if (all_pos || all_neg) && min_mag > th
            rep = all_neg ? -min_mag : min_mag
            push!(to_drop, (key, rep))
        end
    end

    for (key, rep) in to_drop
        delete!(g.blocks, key)
        if rep == g.bg_value
            delete!(g.bg_blocks, key)
        else
            g.bg_blocks[key] = rep
        end
    end
    g
end

# ── Generic block-wise binary combine helper ──────────────────────────────────

function _sparse_combine!(dst::SparseGrid, src::SparseGrid, op)
    dst.dims == src.dims || error("SparseGrid dim mismatch: $(dst.dims) vs $(src.dims)")
    dst.block_size == src.block_size || error("SparseGrid block_size mismatch")
    B = dst.block_size

    old_dst_bg = dst.bg_value
    old_src_bg = src.bg_value
    new_global_bg = Float32(op(old_dst_bg, old_src_bg))

    # Every block explicitly referenced by either grid (allocated or bg_blocks)
    keys_seen = Set{NTuple{3,Int}}()
    for k in keys(dst.blocks);    push!(keys_seen, k); end
    for k in keys(dst.bg_blocks); push!(keys_seen, k); end
    for k in keys(src.blocks);    push!(keys_seen, k); end
    for k in keys(src.bg_blocks); push!(keys_seen, k); end

    for key in keys_seen
        dst_blk = get(dst.blocks, key, nothing)
        src_blk = get(src.blocks, key, nothing)
        dst_bg  = get(dst.bg_blocks, key, old_dst_bg)
        src_bg  = get(src.bg_blocks, key, old_src_bg)

        if dst_blk === nothing && src_blk === nothing
            v = Float32(op(dst_bg, src_bg))
            if v == new_global_bg
                delete!(dst.bg_blocks, key)
            else
                dst.bg_blocks[key] = v
            end
        elseif dst_blk !== nothing && src_blk === nothing
            @inbounds for i in eachindex(dst_blk)
                dst_blk[i] = Float32(op(dst_blk[i], src_bg))
            end
            delete!(dst.bg_blocks, key)
        elseif dst_blk === nothing && src_blk !== nothing
            new_blk = Array{Float32,3}(undef, B, B, B)
            @inbounds for i in eachindex(new_blk)
                new_blk[i] = Float32(op(dst_bg, src_blk[i]))
            end
            dst.blocks[key] = new_blk
            delete!(dst.bg_blocks, key)
        else
            @inbounds for i in eachindex(dst_blk)
                dst_blk[i] = Float32(op(dst_blk[i], src_blk[i]))
            end
            delete!(dst.bg_blocks, key)
        end
    end

    dst.bg_value = new_global_bg
    dst
end

# ── PicoGK-style Sparse Booleans ─────────────────────────────────────────────

"""
    sparse_min!(dst::SparseGrid, src::SparseGrid)
    sparse_union!(dst::SparseGrid, src::SparseGrid)
    sparse_union(a::SparseGrid, b::SparseGrid) → SparseGrid

Boolean union (`min(a, b)`) on `SparseGrid`.
"""
sparse_min!(dst::SparseGrid, src::SparseGrid)   = _sparse_combine!(dst, src, min)
sparse_union!(dst::SparseGrid, src::SparseGrid) = _sparse_combine!(dst, src, min)
sparse_union(a::SparseGrid, b::SparseGrid)      = sparse_union!(copy(a), b)

"""
    sparse_intersect!(dst::SparseGrid, src::SparseGrid)
    sparse_intersect(a::SparseGrid, b::SparseGrid) → SparseGrid

Boolean intersection (`max(a, b)`) on `SparseGrid`.
"""
sparse_intersect!(dst::SparseGrid, src::SparseGrid) = _sparse_combine!(dst, src, max)
sparse_intersect(a::SparseGrid, b::SparseGrid)      = sparse_intersect!(copy(a), b)

"""
    sparse_subtract!(dst::SparseGrid, src::SparseGrid)
    sparse_subtract(a::SparseGrid, b::SparseGrid) → SparseGrid

Boolean subtraction (`max(a, -b)`): removes `src` from `dst`.
"""
sparse_subtract!(dst::SparseGrid, src::SparseGrid) =
    _sparse_combine!(dst, src, (a, b) -> max(a, -b))
sparse_subtract(a::SparseGrid, b::SparseGrid) = sparse_subtract!(copy(a), b)

"""
    sparse_smooth_union!(dst::SparseGrid, src::SparseGrid, k::Real)
    sparse_smooth_union(a::SparseGrid, b::SparseGrid, k::Real) → SparseGrid

Polynomial smooth union (fillet radius `k` mm) directly on `SparseGrid`.
"""
function sparse_smooth_union!(dst::SparseGrid, src::SparseGrid, k::Real)
    kf = Float32(k)
    kf <= 0f0 && return sparse_union!(dst, src)
    _sparse_combine!(dst, src, (a, b) -> begin
        h = clamp(0.5f0 + 0.5f0 * (b - a) / kf, 0f0, 1f0)
        b * (1f0 - h) + a * h - kf * h * (1f0 - h)
    end)
end
sparse_smooth_union(a::SparseGrid, b::SparseGrid, k::Real) =
    sparse_smooth_union!(copy(a), b, k)

"""
    sparse_negate!(g::SparseGrid)
    sparse_negate(g::SparseGrid) → SparseGrid

Invert solid and void (`g -> -g`).
"""
function sparse_negate!(g::SparseGrid)
    for blk in values(g.blocks)
        @inbounds for i in eachindex(blk)
            blk[i] = -blk[i]
        end
    end
    for k in keys(g.bg_blocks)
        g.bg_blocks[k] = -g.bg_blocks[k]
    end
    g.bg_value = -g.bg_value
    g
end
sparse_negate(g::SparseGrid) = sparse_negate!(copy(g))

"""
    sparse_erase_where_negative!(dst::SparseGrid, mask::SparseGrid, fill_val::Real)

For each voxel of `mask` whose value is `< 0`, set `dst[i,j,k] = fill_val`.
"""
function sparse_erase_where_negative!(dst::SparseGrid, mask::SparseGrid, fill_val::Real)
    dst.dims == mask.dims || error("sparse_erase_where_negative! dim mismatch")
    dst.block_size == mask.block_size || error("block_size mismatch")
    fv = Float32(fill_val)

    for (key, mblk) in mask.blocks
        any_neg = false
        @inbounds for v in mblk
            if v < 0f0; any_neg = true; break; end
        end
        any_neg || continue

        dst_blk = get(dst.blocks, key, nothing)
        if dst_blk === nothing
            dst_blk = fill(_bg_for_key(dst, key), dst.block_size, dst.block_size, dst.block_size)
            dst.blocks[key] = dst_blk
        end
        @inbounds for i in eachindex(mblk)
            mblk[i] < 0f0 && (dst_blk[i] = fv)
        end
    end
    dst
end

# ── Narrow-Band Godunov Eikonal Re-distanciation ──────────────────────────────

@inline function _solve_eikonal_3d(ux::Float32, uy::Float32, uz::Float32, h::Float32)
    # Sort a <= b <= c
    a, b, c = ux, uy, uz
    if a > b; a, b = b, a; end
    if b > c; b, c = c, b; end
    if a > b; a, b = b, a; end

    # 1D update
    u = a + h
    u <= b && return u

    # 2D update: (u-a)^2 + (u-b)^2 = h^2
    disc2 = 2f0 * h * h - (a - b) * (a - b)
    u2 = 0.5f0 * (a + b + sqrt(max(disc2, 0f0)))
    u2 <= c && return u2

    # 3D update: (u-a)^2 + (u-b)^2 + (u-c)^2 = h^2
    s = a + b + c
    disc3 = s * s - 3f0 * (a * a + b * b + c * c - h * h)
    (s + sqrt(max(disc3, 0f0))) / 3f0
end

"""
    sparse_redistance!(g::SparseGrid; band_mm=4f0 * voxel_size(g), sweeps=2)

Rebuild an accurate Euclidean signed distance field (`|∇g| = 1`) in a narrow
band of width `band_mm` around the zero isosurface of `g`, directly on the
block-sparse grid via sub-voxel seeding + 3D Godunov Eikonal Fast Sweeping.

Never densifies the full grid: only allocates blocks within `band_mm` of the
surface and stores sign-consistent sentinels in `bg_blocks` elsewhere.
"""
function sparse_redistance!(g::SparseGrid;
                            band_mm::Real = 4f0 * voxel_size(g),
                            sweeps::Int = 2)
    B = g.block_size
    nx, ny, nz = g.dims
    nbx = cld(nx, B); nby = cld(ny, B); nbz = cld(nz, B)
    dx = voxel_size(g)
    band = max(Float32(band_mm), 2.5f0 * dx)
    far_val = band + 2f0 * dx

    # ── 1. Find all interface blocks (blocks containing or bordering a sign change)
    interface_blocks = Set{NTuple{3,Int}}()
    # Check allocated blocks + their 6-neighbors
    for (key, blk) in g.blocks
        bi, bj, bk = key
        li_max = min(B, nx - bi * B)
        lj_max = min(B, ny - bj * B)
        lk_max = min(B, nz - bk * B)
        has_pos = false; has_neg = false
        @inbounds for lk in 1:lk_max, lj in 1:lj_max, li in 1:li_max
            v = blk[li, lj, lk]
            v < 0f0 ? (has_neg = true) : (has_pos = true)
            (has_pos && has_neg) && break
        end
        if has_pos && has_neg
            push!(interface_blocks, key)
        else
            # Check if block sign differs from any 6-neighbor block
            s0 = has_neg
            for (di, dj, dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
                nb = (bi + di, bj + dj, bk + dk)
                (0 <= nb[1] < nbx && 0 <= nb[2] < nby && 0 <= nb[3] < nbz) || continue
                nb_blk = get(g.blocks, nb, nothing)
                if nb_blk === nothing
                    if (_bg_for_key(g, nb) < 0f0) != s0
                        push!(interface_blocks, key)
                        push!(interface_blocks, nb)
                    end
                else
                    # Neighbor might have opposite sign on shared face; mark conservatively
                    push!(interface_blocks, key)
                    break
                end
            end
        end
    end
    # Also detect sign flips purely between unallocated bg_blocks
    for (key, bg) in g.bg_blocks
        haskey(g.blocks, key) && continue
        bi, bj, bk = key
        s0 = bg < 0f0
        for (di, dj, dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
            nb = (bi + di, bj + dj, bk + dk)
            (0 <= nb[1] < nbx && 0 <= nb[2] < nby && 0 <= nb[3] < nbz) || continue
            haskey(g.blocks, nb) && continue
            if (_bg_for_key(g, nb) < 0f0) != s0
                push!(interface_blocks, key)
                push!(interface_blocks, nb)
            end
        end
    end

    isempty(interface_blocks) && return g

    # ── 2. Dilate interface block set by r_blocks to cover `band`
    r_blocks = max(1, cld(ceil(Int, band / dx) + 2, B))
    active_set = Set{NTuple{3,Int}}()
    for (bi, bj, bk) in interface_blocks
        for dk in -r_blocks:r_blocks, dj in -r_blocks:r_blocks, di in -r_blocks:r_blocks
            ni, nj, nk = bi + di, bj + dj, bk + dk
            if 0 <= ni < nbx && 0 <= nj < nby && 0 <= nk < nbz
                push!(active_set, (ni, nj, nk))
            end
        end
    end

    # ── 3. Snapshot sign + sub-voxel seeded unsigned distance on active_set
    signs = Dict{NTuple{3,Int}, BitArray{3}}()
    dists = Dict{NTuple{3,Int}, Array{Float32,3}}()
    frozen = Dict{NTuple{3,Int}, BitArray{3}}()
    sizehint!(signs, length(active_set))
    sizehint!(dists, length(active_set))
    sizehint!(frozen, length(active_set))

    # Materialize sign & initial distance arrays
    active_keys = collect(active_set)
    for key in active_keys
        bi, bj, bk = key
        i0 = bi * B + 1; i1 = min(i0 + B - 1, nx)
        j0 = bj * B + 1; j1 = min(j0 + B - 1, ny)
        k0 = bk * B + 1; k1 = min(k0 + B - 1, nz)
        li_max = i1 - i0 + 1; lj_max = j1 - j0 + 1; lk_max = k1 - k0 + 1

        s_arr = falses(B, B, B)
        d_arr = fill(far_val, B, B, B)
        f_arr = falses(B, B, B)
        orig_blk = get(g.blocks, key, nothing)
        if orig_blk === nothing
            bg_neg = _bg_for_key(g, key) < 0f0
            if bg_neg
                fill!(s_arr, true)
            end
        else
            @inbounds for lk in 1:lk_max, lj in 1:lj_max, li in 1:li_max
                s_arr[li, lj, lk] = orig_blk[li, lj, lk] < 0f0
            end
        end
        signs[key]  = s_arr
        dists[key]  = d_arr
        frozen[key] = f_arr
    end

    # Seed interface voxels with sub-voxel distance along crossing edges
    for key in active_keys
        bi, bj, bk = key
        i0 = bi * B + 1; i1 = min(i0 + B - 1, nx)
        j0 = bj * B + 1; j1 = min(j0 + B - 1, ny)
        k0 = bk * B + 1; k1 = min(k0 + B - 1, nz)
        d_arr = dists[key]
        f_arr = frozen[key]

        for k in k0:k1, j in j0:j1, i in i0:i1
            v0 = g[i, j, k]
            s0 = v0 < 0f0
            best = far_val
            crossed = false
            for (di, dj, dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
                ii, jj, kk = i + di, j + dj, k + dk
                (1 <= ii <= nx && 1 <= jj <= ny && 1 <= kk <= nz) || continue
                v1 = g[ii, jj, kk]
                if (v1 < 0f0) != s0
                    crossed = true
                    denom = abs(v0) + abs(v1)
                    frac = denom > 1f-12 ? abs(v0) / denom : 0.5f0
                    d_est = clamp(frac, 0f0, 1f0) * dx
                    d_est < best && (best = d_est)
                end
            end
            if crossed
                li = i - i0 + 1; lj = j - j0 + 1; lk = k - k0 + 1
                @inbounds d_arr[li, lj, lk] = best
                @inbounds f_arr[li, lj, lk] = true
            end
        end
    end

    # Helper to read unsigned distance across blocks
    @inline function read_d(ii::Int, jj::Int, kk::Int)
        (1 <= ii <= nx && 1 <= jj <= ny && 1 <= kk <= nz) || return far_val
        nb = ((ii - 1) ÷ B, (jj - 1) ÷ B, (kk - 1) ÷ B)
        arr = get(dists, nb, nothing)
        arr === nothing && return far_val
        @inbounds arr[(ii - 1) % B + 1, (jj - 1) % B + 1, (kk - 1) % B + 1]
    end

    # ── 4. 8-octant Godunov Eikonal Fast Sweeping over active blocks
    sweep_dirs = (
        ( 1,  1,  1), (-1,  1,  1), ( 1, -1,  1), (-1, -1,  1),
        ( 1,  1, -1), (-1,  1, -1), ( 1, -1, -1), (-1, -1, -1),
    )

    for _ in 1:sweeps
        for (sx, sy, sz) in sweep_dirs
            sort!(active_keys; by = k -> (sz * k[3], sy * k[2], sx * k[1]))
            for key in active_keys
                bi, bj, bk = key
                i0 = bi * B + 1; i1 = min(i0 + B - 1, nx)
                j0 = bj * B + 1; j1 = min(j0 + B - 1, ny)
                k0 = bk * B + 1; k1 = min(k0 + B - 1, nz)
                d_arr = dists[key]
                f_arr = frozen[key]

                irange = sx > 0 ? (i0:i1) : (i1:-1:i0)
                jrange = sy > 0 ? (j0:j1) : (j1:-1:j0)
                krange = sz > 0 ? (k0:k1) : (k1:-1:k0)

                @inbounds for k in krange
                    lk = k - k0 + 1
                    for j in jrange
                        lj = j - j0 + 1
                        for i in irange
                            li = i - i0 + 1
                            f_arr[li, lj, lk] && continue
                            ux = min(
                                li > 1 ? d_arr[li-1, lj, lk] : read_d(i-1, j, k),
                                li < (i1 - i0 + 1) ? d_arr[li+1, lj, lk] : read_d(i+1, j, k),
                            )
                            uy = min(
                                lj > 1 ? d_arr[li, lj-1, lk] : read_d(i, j-1, k),
                                lj < (j1 - j0 + 1) ? d_arr[li, lj+1, lk] : read_d(i, j+1, k),
                            )
                            uz = min(
                                lk > 1 ? d_arr[li, lj, lk-1] : read_d(i, j, k-1),
                                lk < (k1 - k0 + 1) ? d_arr[li, lj, lk+1] : read_d(i, j, k+1),
                            )
                            min_n = min(ux, uy, uz)
                            min_n >= far_val && continue
                            u_new = _solve_eikonal_3d(ux, uy, uz, dx)
                            if u_new < d_arr[li, lj, lk]
                                d_arr[li, lj, lk] = min(u_new, far_val)
                            end
                        end
                    end
                end
            end
        end
    end

    # ── 5. Write signed narrow-band blocks back into g and preserve far bg signs
    # For old blocks outside active_set, collapse them into bg_blocks
    for key in collect(keys(g.blocks))
        if !(key in active_set)
            blk = g.blocks[key]
            g.bg_blocks[key] = blk[1] < 0f0 ? -far_val : far_val
            delete!(g.blocks, key)
        end
    end
    for (key, bg) in g.bg_blocks
        g.bg_blocks[key] = bg < 0f0 ? -far_val : far_val
    end
    g.bg_value = g.bg_value < 0f0 ? -far_val : far_val

    for key in active_keys
        s_arr = signs[key]
        d_arr = dists[key]
        bi, bj, bk = key
        li_max = min(B, nx - bi * B)
        lj_max = min(B, ny - bj * B)
        lk_max = min(B, nz - bk * B)
        out_blk = fill(g.bg_value, B, B, B)
        @inbounds for lk in 1:lk_max, lj in 1:lj_max, li in 1:li_max
            d = d_arr[li, lj, lk]
            out_blk[li, lj, lk] = s_arr[li, lj, lk] ? -d : d
        end
        g.blocks[key] = out_blk
        delete!(g.bg_blocks, key)
    end

    sparse_compact!(g; min_abs = band)
    g
end

# ── PicoGK-style Morphological Operators ─────────────────────────────────────

"""
    sparse_offset(g::SparseGrid, δ::Real; redistance=true) → SparseGrid

Offset a `SparseGrid` surface by `δ` mm:
- `δ > 0` : outward dilation (expands solid)
- `δ < 0` : inward erosion (shrinks solid)

When `redistance=true` (default), re-distances the narrow band to `|δ| + 3·Δx`
first so offsets remain geometrically accurate even after arbitrary booleans.
"""
function sparse_offset(g::SparseGrid, δ::Real; redistance::Bool = true)
    df = Float32(δ)
    out = copy(g)
    df == 0f0 && return out
    dx = voxel_size(out)
    if redistance
        sparse_redistance!(out; band_mm = abs(df) + 3f0 * dx)
    end
    for blk in values(out.blocks)
        @inbounds for i in eachindex(blk)
            blk[i] -= df
        end
    end
    for k in keys(out.bg_blocks)
        out.bg_blocks[k] -= df
    end
    out.bg_value -= df
    sparse_compact!(out; min_abs = 2f0 * dx)
    out
end

"""
    sparse_double_offset(g::SparseGrid, δ1::Real, δ2::Real) → SparseGrid

Two-stage morphological offset (PicoGK `DoubleOffset`): applies `δ1` then `δ2`.
"""
function sparse_double_offset(g::SparseGrid, δ1::Real, δ2::Real)
    g1 = sparse_offset(g, δ1; redistance=true)
    sparse_offset(g1, δ2; redistance=true)
end

"""
    sparse_fillet(g::SparseGrid, r::Real) → SparseGrid

Morphological closing (`+r` then `-r`, PicoGK `Fillet`): fills internal sharp
corners with radius `r` mm without shrinking the overall volume.
"""
sparse_fillet(g::SparseGrid, r::Real) = sparse_double_offset(g, abs(r), -abs(r))

"""
    sparse_round(g::SparseGrid, r::Real) → SparseGrid

Morphological opening (`-r` then `+r`): rounds external sharp corners/protrusions
with radius `r` mm.
"""
sparse_round(g::SparseGrid, r::Real) = sparse_double_offset(g, -abs(r), abs(r))

"""
    sparse_smooth(g::SparseGrid, r::Real) → SparseGrid

Three-stage morphological smoothing (PicoGK `TripleOffset`: `+r`, `-2r`, `+r`).
Smooths both concave and convex sharp features while preserving overall size.
"""
function sparse_smooth(g::SparseGrid, r::Real)
    rf = abs(Float32(r))
    g1 = sparse_offset(g, rf; redistance=true)
    g2 = sparse_offset(g1, -2f0 * rf; redistance=true)
    sparse_offset(g2, rf; redistance=true)
end

"""
    sparse_shell(g::SparseGrid, thickness::Real; mode=:inward) → SparseGrid

Hollow shell of wall thickness `thickness` mm (PicoGK `Shell`):
- `mode = :inward`    : `g \\ offset(g, -thickness)` (outer dimensions preserved)
- `mode = :outward`   : `offset(g, +thickness) \\ g` (inner cavity preserved)
- `mode = :symmetric` : `offset(g, +t/2) \\ offset(g, -t/2)`
"""
function sparse_shell(g::SparseGrid, thickness::Real; mode::Symbol = :inward)
    t = abs(Float32(thickness))
    if mode === :inward
        inner = sparse_offset(g, -t; redistance=true)
        return sparse_subtract(g, inner)
    elseif mode === :outward
        outer = sparse_offset(g, t; redistance=true)
        return sparse_subtract(outer, g)
    elseif mode === :symmetric
        outer = sparse_offset(g,  0.5f0 * t; redistance=true)
        inner = sparse_offset(g, -0.5f0 * t; redistance=true)
        return sparse_subtract(outer, inner)
    else
        error("sparse_shell: mode must be :inward, :outward, or :symmetric (got :$mode)")
    end
end

# ── Queries on SparseGrid (PicoGK-style) ─────────────────────────────────────

# Collect all block keys (bi, bj, bk) whose (B+1)³ tile may straddle `iso`,
# including halo neighbors of allocated blocks and sign changes across `bg_blocks`.
function _surface_candidate_blocks(g::SparseGrid, iso::Float32)
    B = g.block_size
    nx, ny, nz = g.dims
    nbx = cld(nx, B); nby = cld(ny, B); nbz = cld(nz, B)

    candidate_set = Set{NTuple{3,Int}}(keys(g.blocks))
    for (bi, bj, bk) in keys(g.blocks)
        for dk in -1:0, dj in -1:0, di in -1:0
            (di == 0 && dj == 0 && dk == 0) && continue
            ni, nj, nk = bi + di, bj + dj, bk + dk
            if 0 <= ni < nbx && 0 <= nj < nby && 0 <= nk < nbz
                push!(candidate_set, (ni, nj, nk))
            end
        end
    end
    for (key, bg) in g.bg_blocks
        haskey(g.blocks, key) && continue
        bi, bj, bk = key
        if bg == iso
            for dk in -1:0, dj in -1:0, di in -1:0
                ni, nj, nk = bi + di, bj + dj, bk + dk
                if 0 <= ni < nbx && 0 <= nj < nby && 0 <= nk < nbz
                    push!(candidate_set, (ni, nj, nk))
                end
            end
            continue
        end
        s0 = bg < iso
        # High-side (+x/+y/+z) neighbors read by `key`'s (B+1)³ tile
        for dk in 0:1, dj in 0:1, di in 0:1
            (di == 0 && dj == 0 && dk == 0) && continue
            nb = (bi + di, bj + dj, bk + dk)
            (nb[1] >= nbx || nb[2] >= nby || nb[3] >= nbz) && continue
            if haskey(g.blocks, nb) || (_bg_for_key(g, nb) < iso) != s0
                push!(candidate_set, key)
                break
            end
        end
        # Low-side (-x/-y/-z) unallocated neighbors whose tile reads `key`
        for dk in -1:0, dj in -1:0, di in -1:0
            (di == 0 && dj == 0 && dk == 0) && continue
            nb = (bi + di, bj + dj, bk + dk)
            (nb[1] < 0 || nb[2] < 0 || nb[3] < 0) && continue
            haskey(g.blocks, nb) && continue
            if (_bg_for_key(g, nb) < iso) != s0
                push!(candidate_set, nb)
            end
        end
    end
    collect(candidate_set)
end

@inline function _grid_bounds(g::SparseGrid)
    (Vec3(g.xs[1], g.ys[1], g.zs[1]),
     Vec3(g.xs[end], g.ys[end], g.zs[end]))
end

@inline function _clamp_to_grid(g::SparseGrid, p::Vec3)
    Vec3(clamp(p[1], g.xs[1], g.xs[end]),
         clamp(p[2], g.ys[1], g.ys[end]),
         clamp(p[3], g.zs[1], g.zs[end]))
end

# Read the 8 voxel corners of cell (i0..i0+1, j0..j0+1, k0..k0+1).
# Uses a single block lookup when all 8 corners live inside the same B³ block.
@inline function _cell_corners(g::AbstractBlockGrid, i0::Int, j0::Int, k0::Int)
    B = g.block_size
    bi = (i0 - 1) ÷ B
    bj = (j0 - 1) ÷ B
    bk = (k0 - 1) ÷ B
    if i0 ÷ B == bi && j0 ÷ B == bj && k0 ÷ B == bk
        key = (bi, bj, bk)
        blk = get(g.blocks, key, nothing)
        if blk === nothing
            v = _bg_for_key(g, key)
            return (v, v, v, v, v, v, v, v)
        end
        li = (i0 - 1) % B + 1
        lj = (j0 - 1) % B + 1
        lk = (k0 - 1) % B + 1
        @inbounds return (
            blk[li,   lj,   lk  ], blk[li+1, lj,   lk  ],
            blk[li,   lj+1, lk  ], blk[li+1, lj+1, lk  ],
            blk[li,   lj,   lk+1], blk[li+1, lj,   lk+1],
            blk[li,   lj+1, lk+1], blk[li+1, lj+1, lk+1],
        )
    end
    (g[i0,   j0,   k0  ], g[i0+1, j0,   k0  ],
     g[i0,   j0+1, k0  ], g[i0+1, j0+1, k0  ],
     g[i0,   j0,   k0+1], g[i0+1, j0,   k0+1],
     g[i0,   j0+1, k0+1], g[i0+1, j0+1, k0+1])
end

"""
    sparse_sample(g::SparseGrid, p::Vec3) → Float32

Trilinearly interpolate the SDF value of `g` at world position `p` [mm].
Returns `g.bg_value` outside grid bounds.
"""
function sparse_sample(g::SparseGrid, p::Vec3)
    nx, ny, nz = g.dims
    (nx < 2 || ny < 2 || nz < 2) && return g.bg_value
    dx = voxel_size(g)
    fx = (p[1] - g.xs[1]) / dx + 1f0
    fy = (p[2] - g.ys[1]) / dx + 1f0
    fz = (p[3] - g.zs[1]) / dx + 1f0
    (fx < 1f0 || fx > nx || fy < 1f0 || fy > ny || fz < 1f0 || fz > nz) && return g.bg_value

    i0 = clamp(floor(Int, fx), 1, nx - 1); tx = fx - i0
    j0 = clamp(floor(Int, fy), 1, ny - 1); ty = fy - j0
    k0 = clamp(floor(Int, fz), 1, nz - 1); tz = fz - k0

    _trilinear(_cell_corners(g, i0, j0, k0), tx, ty, tz)
end

@inline function _trilinear(corners, tx, ty, tz)
    c000, c100, c010, c110, c001, c101, c011, c111 = corners

    c00 = c000 * (1f0 - tx) + c100 * tx
    c10 = c010 * (1f0 - tx) + c110 * tx
    c01 = c001 * (1f0 - tx) + c101 * tx
    c11 = c011 * (1f0 - tx) + c111 * tx

    c0 = c00 * (1f0 - ty) + c10 * ty
    c1 = c01 * (1f0 - ty) + c11 * ty
    c0 * (1f0 - tz) + c1 * tz
end

# Exact trilinear value and analytical gradient ∇f(p) [1] inside grid bounds.
function _sparse_sample_and_grad(g::SparseGrid, p::Vec3)
    nx, ny, nz = g.dims
    (nx < 2 || ny < 2 || nz < 2) && return (g.bg_value, Vec3(0f0, 0f0, 0f0))
    dx = voxel_size(g)
    fx = (p[1] - g.xs[1]) / dx + 1f0
    fy = (p[2] - g.ys[1]) / dx + 1f0
    fz = (p[3] - g.zs[1]) / dx + 1f0
    (fx < 1f0 || fx > nx || fy < 1f0 || fy > ny || fz < 1f0 || fz > nz) &&
        return (g.bg_value, Vec3(0f0, 0f0, 0f0))

    i0 = clamp(floor(Int, fx), 1, nx - 1); tx = fx - i0
    j0 = clamp(floor(Int, fy), 1, ny - 1); ty = fy - j0
    k0 = clamp(floor(Int, fz), 1, nz - 1); tz = fz - k0

    _trilinear_grad(_cell_corners(g, i0, j0, k0), tx, ty, tz, 1f0 / dx)
end

@inline function _trilinear_grad(corners, tx, ty, tz, inv_dx)
    c000, c100, c010, c110, c001, c101, c011, c111 = corners

    ox = 1f0 - tx; oy = 1f0 - ty; oz = 1f0 - tz

    c00 = c000 * ox + c100 * tx
    c10 = c010 * ox + c110 * tx
    c01 = c001 * ox + c101 * tx
    c11 = c011 * ox + c111 * tx
    c0  = c00 * oy + c10 * ty
    c1  = c01 * oy + c11 * ty
    val = c0 * oz + c1 * tz

    gx = ((c100 - c000) * oy + (c110 - c010) * ty) * oz +
         ((c101 - c001) * oy + (c111 - c011) * ty) * tz
    gy = ((c10 - c00) * oz + (c11 - c01) * tz)
    gz = (c1 - c0)
    (val, SVector(gx, gy, gz) .* inv_dx)
end

"""
    sparse_normal(g::SparseGrid, p::Vec3; eps=voxel_size(g)) → Vec3

Unit outward surface normal estimated by central differences on `g`.
"""
function sparse_normal(g::SparseGrid, p::Vec3; eps::Real = voxel_size(g))
    e = Float32(eps)
    gx = sparse_sample(g, p + Vec3(e, 0f0, 0f0)) - sparse_sample(g, p - Vec3(e, 0f0, 0f0))
    gy = sparse_sample(g, p + Vec3(0f0, e, 0f0)) - sparse_sample(g, p - Vec3(0f0, e, 0f0))
    gz = sparse_sample(g, p + Vec3(0f0, 0f0, e)) - sparse_sample(g, p - Vec3(0f0, 0f0, e))
    v = Vec3(gx, gy, gz)
    n = norm(v)
    n > 1f-12 ? v / n : Vec3(0f0, 0f0, 1f0)
end

"""
    sparse_volume_mm3(g::SparseGrid) → Float64

Estimate enclosed solid volume (`v < 0`) in mm³ directly from the sparse blocks
and interior `bg_blocks` (without densifying).
"""
sparse_volume_mm3(g::SparseGrid) = _solid_voxel_count(g) * Float64(voxel_size(g))^3

function _solid_voxel_count(g::SparseGrid)
    B = g.block_size
    nx, ny, nz = g.dims
    nbx = cld(nx, B); nby = cld(ny, B); nbz = cld(nz, B)
    count_neg = 0

    for (key, blk) in g.blocks
        bi, bj, bk = key
        li_max = min(B, nx - bi * B)
        lj_max = min(B, ny - bj * B)
        lk_max = min(B, nz - bk * B)
        @inbounds for lk in 1:lk_max, lj in 1:lj_max, li in 1:li_max
            blk[li, lj, lk] < 0f0 && (count_neg += 1)
        end
    end
    for (key, bg) in g.bg_blocks
        haskey(g.blocks, key) && continue
        bg < 0f0 || continue
        bi, bj, bk = key
        li_max = min(B, nx - bi * B)
        lj_max = min(B, ny - bj * B)
        lk_max = min(B, nz - bk * B)
        count_neg += li_max * lj_max * lk_max
    end
    # Handle edge case where global bg_value itself is negative (e.g. after sparse_negate!)
    if g.bg_value < 0f0
        for bk in 0:nbz-1, bj in 0:nby-1, bi in 0:nbx-1
            key = (bi, bj, bk)
            (haskey(g.blocks, key) || haskey(g.bg_blocks, key)) && continue
            li_max = min(B, nx - bi * B)
            lj_max = min(B, ny - bj * B)
            lk_max = min(B, nz - bk * B)
            count_neg += li_max * lj_max * lk_max
        end
    end

    count_neg
end

"""
    sparse_bbox(g::SparseGrid) → (Vec3, Vec3)

Tight world-coordinate bounding box of solid (`v < 0`) voxels in `g`.
"""
function sparse_bbox(g::SparseGrid)
    B = g.block_size
    nx, ny, nz = g.dims
    i_min = nx + 1; i_max = 0
    j_min = ny + 1; j_max = 0
    k_min = nz + 1; k_max = 0

    for (key, blk) in g.blocks
        bi, bj, bk = key
        i0 = bi * B + 1; li_max = min(B, nx - bi * B)
        j0 = bj * B + 1; lj_max = min(B, ny - bj * B)
        k0 = bk * B + 1; lk_max = min(B, nz - bk * B)
        @inbounds for lk in 1:lk_max, lj in 1:lj_max, li in 1:li_max
            if blk[li, lj, lk] < 0f0
                i = i0 + li - 1; j = j0 + lj - 1; k = k0 + lk - 1
                i < i_min && (i_min = i); i > i_max && (i_max = i)
                j < j_min && (j_min = j); j > j_max && (j_max = j)
                k < k_min && (k_min = k); k > k_max && (k_max = k)
            end
        end
    end
    for (key, bg) in g.bg_blocks
        (haskey(g.blocks, key) || bg >= 0f0) && continue
        bi, bj, bk = key
        i0 = bi * B + 1; i1 = min(i0 + B - 1, nx)
        j0 = bj * B + 1; j1 = min(j0 + B - 1, ny)
        k0 = bk * B + 1; k1 = min(k0 + B - 1, nz)
        i0 < i_min && (i_min = i0); i1 > i_max && (i_max = i1)
        j0 < j_min && (j_min = j0); j1 > j_max && (j_max = j1)
        k0 < k_min && (k_min = k0); k1 > k_max && (k_max = k1)
    end
    i_max == 0 && return (Vec3(0f0, 0f0, 0f0), Vec3(0f0, 0f0, 0f0))
    (Vec3(g.xs[i_min], g.ys[j_min], g.zs[k_min]),
     Vec3(g.xs[i_max], g.ys[j_max], g.zs[k_max]))
end

"""
    sparse_surface_area_mm2(g::SparseGrid; iso=0f0) → Float64

Estimate the surface area of the `iso` isosurface of `g` in mm² directly over
active sparse blocks via block-wise Marching Cubes, without materializing the
full global triangle mesh in RAM. Peak memory is `O(threads × B³)`.
"""
function sparse_surface_area_mm2(g::SparseGrid; iso::Real = 0f0)
    iso_f = Float32(iso)
    keys_vec = _surface_candidate_blocks(g, iso_f)
    isempty(keys_vec) && return 0.0

    B = g.block_size
    nx, ny, nz = g.dims
    nthreads = Threads.maxthreadid()
    tl_area = zeros(Float64, nthreads)

    Threads.@threads :static for idx in eachindex(keys_vec)
        tid = Threads.threadid()
        bi, bj, bk = keys_vec[idx]
        i0 = bi * B + 1; i1 = min(i0 + B, nx)
        j0 = bj * B + 1; j1 = min(j0 + B, ny)
        k0 = bk * B + 1; k1 = min(k0 + B, nz)
        (i1 < i0 + 1 || j1 < j0 + 1 || k1 < k0 + 1) && continue

        ni = i1 - i0 + 1
        nj = j1 - j0 + 1
        nk = k1 - k0 + 1
        tile = Array{Float32,3}(undef, ni, nj, nk)
        all_pos = true; all_neg = true
        @inbounds for kk in 1:nk, jj in 1:nj, ii in 1:ni
            v = g[i0 + ii - 1, j0 + jj - 1, k0 + kk - 1]
            tile[ii, jj, kk] = v
            v > iso_f || (all_pos = false)
            v < iso_f || (all_neg = false)
        end
        (all_pos || all_neg) && continue

        xs_slice = @view g.xs[i0:i1]
        ys_slice = @view g.ys[j0:j1]
        zs_slice = @view g.zs[k0:k1]
        verts, tris = isosurface(tile, MarchingCubes(iso=iso_f), xs_slice, ys_slice, zs_slice)
        acc = 0.0
        @inbounds for t in tris
            v1 = verts[Int(t[1])]
            v2 = verts[Int(t[2])]
            v3 = verts[Int(t[3])]
            e1x = Float64(v2[1]) - Float64(v1[1])
            e1y = Float64(v2[2]) - Float64(v1[2])
            e1z = Float64(v2[3]) - Float64(v1[3])
            e2x = Float64(v3[1]) - Float64(v1[1])
            e2y = Float64(v3[2]) - Float64(v1[2])
            e2z = Float64(v3[3]) - Float64(v1[3])
            cx = e1y * e2z - e1z * e2y
            cy = e1z * e2x - e1x * e2z
            cz = e1x * e2y - e1y * e2x
            acc += 0.5 * sqrt(cx * cx + cy * cy + cz * cz)
        end
        tl_area[tid] += acc
    end

    sum(tl_area)
end

# ── Raycasting on SparseGrid ─────────────────────────────────────────────────

@inline function _ray_aabb(origin::Vec3, dir::Vec3, bmin::Vec3, bmax::Vec3,
                           t_min::Float32, t_max::Float32)
    t_enter = t_min
    t_exit  = t_max
    @inbounds for a in 1:3
        da = dir[a]
        oa = origin[a]
        if abs(da) < 1f-12
            (oa < bmin[a] || oa > bmax[a]) && return (false, Inf32, -Inf32)
        else
            inv_d = 1f0 / da
            t1 = (bmin[a] - oa) * inv_d
            t2 = (bmax[a] - oa) * inv_d
            if t1 > t2
                t1, t2 = t2, t1
            end
            t1 > t_enter && (t_enter = t1)
            t2 < t_exit  && (t_exit  = t2)
            t_enter > t_exit && return (false, Inf32, -Inf32)
        end
    end
    (true, t_enter, t_exit)
end

# True iff block (bi,bj,bk) and its (+0:1)³ halo are unallocated and strictly on
# side `s0` of `iso_f` by more than `tol_f` — guaranteeing zero crossings inside.
@inline function _ray_block_can_skip(g::SparseGrid, bi::Int, bj::Int, bk::Int,
                                     nbx::Int, nby::Int, nbz::Int,
                                     iso_f::Float32, s0::Bool, tol_f::Float32)
    for dk in 0:1
        nk = bk + dk
        nk >= nbz && continue
        for dj in 0:1
            nj = bj + dj
            nj >= nby && continue
            for di in 0:1
                ni = bi + di
                ni >= nbx && continue
                nb = (ni, nj, nk)
                haskey(g.blocks, nb) && return false
                fv = _bg_for_key(g, nb) - iso_f
                (abs(fv) <= tol_f || (fv < 0f0) != s0) && return false
            end
        end
    end
    true
end

@inline function _ray_block_exit_t(origin::Vec3, d_hat::Vec3, bmin::Vec3,
                                   blk_w::Float32, bi::Int, bj::Int, bk::Int)
    t_exit = Inf32
    if d_hat[1] > 1f-12
        tx = (bmin[1] + Float32(bi + 1) * blk_w - origin[1]) / d_hat[1]
        tx < t_exit && (t_exit = tx)
    elseif d_hat[1] < -1f-12
        tx = (bmin[1] + Float32(bi) * blk_w - origin[1]) / d_hat[1]
        tx < t_exit && (t_exit = tx)
    end
    if d_hat[2] > 1f-12
        ty = (bmin[2] + Float32(bj + 1) * blk_w - origin[2]) / d_hat[2]
        ty < t_exit && (t_exit = ty)
    elseif d_hat[2] < -1f-12
        ty = (bmin[2] + Float32(bj) * blk_w - origin[2]) / d_hat[2]
        ty < t_exit && (t_exit = ty)
    end
    if d_hat[3] > 1f-12
        tz = (bmin[3] + Float32(bk + 1) * blk_w - origin[3]) / d_hat[3]
        tz < t_exit && (t_exit = tz)
    elseif d_hat[3] < -1f-12
        tz = (bmin[3] + Float32(bk) * blk_w - origin[3]) / d_hat[3]
        tz < t_exit && (t_exit = tz)
    end
    t_exit
end

@inline _ray_sample(g::SparseGrid, origin::Vec3, d_hat::Vec3, t::Float32, iso_f::Float32) =
    sparse_sample(g, _clamp_to_grid(g, origin + t * d_hat)) - iso_f

function _raycast_bisect(g::SparseGrid, origin::Vec3, d_hat::Vec3, iso_f::Float32,
                         t_lo::Float32, f_lo::Float32, t_hi::Float32, f_hi::Float32,
                         tol_f::Float32)
    s_lo = f_lo < 0f0
    for _ in 1:24
        t_mid = 0.5f0 * (t_lo + t_hi)
        f_mid = _ray_sample(g, origin, d_hat, t_mid, iso_f)
        if abs(f_mid) <= tol_f || (t_hi - t_lo) <= tol_f
            return t_mid
        end
        if (f_mid < 0f0) == s_lo
            t_lo = t_mid
        else
            t_hi = t_mid
        end
    end
    0.5f0 * (t_lo + t_hi)
end

@inline function _raycast_hit(g::SparseGrid, origin::Vec3, d_hat::Vec3, t::Float32)
    pt = _clamp_to_grid(g, origin + t * d_hat)
    (hit = true, t = t, point = pt, normal = sparse_normal(g, pt))
end

"""
    sparse_raycast(g::SparseGrid, origin::Vec3, dir::Vec3;
                   iso=0f0, t_min=0f0, t_max=Inf32,
                   step=0.5f0 * voxel_size(g), tol=1f-4 * voxel_size(g))
        → (hit::Bool, t::Float32, point::Vec3, normal::Vec3)

Cast a ray `origin + t * normalize(dir)` (`t ∈ [t_min, t_max]` in mm) against
the `iso` isosurface of `g`.

Uses exact block-level skipping over uniform unallocated chunks (`bg_blocks`),
fixed sub-voxel marching (`step`, guaranteed to detect any crossing chord of
length `≥ step` even on non-Lipschitz or un-redistanced SDFs; a grazing ray
crossing a chord shorter than `step` can be missed — reduce `step` if needed)
inside active blocks, and bisection refinement to `tol`. Works from both
outside (`f > iso`) and inside (`f < iso`, e.g. wall-thickness or cavity queries).
"""
function sparse_raycast(g::SparseGrid, origin::Vec3, dir::Vec3;
                        iso::Real = 0f0,
                        t_min::Real = 0f0,
                        t_max::Real = Inf32,
                        step::Real = 0.5f0 * voxel_size(g),
                        tol::Real = 1f-4 * voxel_size(g))
    miss = (hit = false, t = Inf32, point = Vec3(0f0, 0f0, 0f0), normal = Vec3(0f0, 0f0, 0f0))

    dn = norm(dir)
    dn > 1f-12 || throw(ArgumentError("sparse_raycast: dir must be non-zero"))
    d_hat = dir / dn

    nx, ny, nz = g.dims
    (nx < 2 || ny < 2 || nz < 2) && return miss

    tmin = Float32(t_min)
    tmax = Float32(t_max)
    tmax < tmin && return miss

    dx = voxel_size(g)
    iso_f = Float32(iso)
    tol_f = max(Float32(tol), 1f-6 * dx)
    step_dt = max(Float32(step), 1f-4 * dx)

    bmin, bmax = _grid_bounds(g)
    ok, t_enter, t_exit = _ray_aabb(origin, d_hat, bmin, bmax, tmin, tmax)
    ok || return miss

    t_cur = t_enter
    f_cur = _ray_sample(g, origin, d_hat, t_cur, iso_f)
    if abs(f_cur) <= tol_f
        return _raycast_hit(g, origin, d_hat, t_cur)
    end
    # Ray entered the grid from outside directly into opposite-sign material on the boundary face
    if t_enter > tmin
        f_bg = g.bg_value - iso_f
        if abs(f_bg) > tol_f && ((f_bg < 0f0) != (f_cur < 0f0))
            return _raycast_hit(g, origin, d_hat, t_cur)
        end
    end

    s0 = f_cur < 0f0
    B = g.block_size
    blk_w = Float32(B) * dx
    nbx = cld(nx, B); nby = cld(ny, B); nbz = cld(nz, B)
    nudge = max(1f-4 * dx, 1f-6 * max(1f0, abs(t_exit)))

    while t_cur < t_exit
        t_start = t_cur
        t_probe = min(t_cur + nudge, t_exit)
        p_probe = _clamp_to_grid(g, origin + t_probe * d_hat)
        bi = clamp(floor(Int, (p_probe[1] - bmin[1]) / blk_w), 0, nbx - 1)
        bj = clamp(floor(Int, (p_probe[2] - bmin[2]) / blk_w), 0, nby - 1)
        bk = clamp(floor(Int, (p_probe[3] - bmin[3]) / blk_w), 0, nbz - 1)

        t_blk_exit = _ray_block_exit_t(origin, d_hat, bmin, blk_w, bi, bj, bk)
        t_seg_end = min(t_blk_exit, t_exit)
        if t_seg_end <= t_cur
            t_seg_end = min(t_cur + step_dt, t_exit)
        end

        if _ray_block_can_skip(g, bi, bj, bk, nbx, nby, nbz, iso_f, s0, tol_f)
            t_prev = t_cur
            f_prev = f_cur
            t_cur = t_seg_end
            f_cur = _ray_sample(g, origin, d_hat, t_cur, iso_f)
            if abs(f_cur) <= tol_f
                return _raycast_hit(g, origin, d_hat, t_cur)
            elseif (f_cur < 0f0) != s0
                t_lo = max(t_prev, t_cur - 2f0 * dx)
                f_lo = _ray_sample(g, origin, d_hat, t_lo, iso_f)
                if (f_lo < 0f0) != s0
                    t_lo = t_prev; f_lo = f_prev
                end
                t_hit = _raycast_bisect(g, origin, d_hat, iso_f, t_lo, f_lo, t_cur, f_cur, tol_f)
                return _raycast_hit(g, origin, d_hat, t_hit)
            end
        else
            while t_cur < t_seg_end
                t_next = min(t_cur + step_dt, t_seg_end)
                f_next = _ray_sample(g, origin, d_hat, t_next, iso_f)
                if abs(f_next) <= tol_f
                    return _raycast_hit(g, origin, d_hat, t_next)
                elseif (f_next < 0f0) != s0
                    t_hit = _raycast_bisect(g, origin, d_hat, iso_f, t_cur, f_cur, t_next, f_next, tol_f)
                    return _raycast_hit(g, origin, d_hat, t_hit)
                end
                t_cur = t_next
                f_cur = f_next
            end
        end

        if t_cur <= t_start
            t_cur = min(t_start + nudge, t_exit)
            f_cur = _ray_sample(g, origin, d_hat, t_cur, iso_f)
            if abs(f_cur) <= tol_f
                return _raycast_hit(g, origin, d_hat, t_cur)
            elseif (f_cur < 0f0) != s0
                t_hit = _raycast_bisect(g, origin, d_hat, iso_f, t_start, s0 ? -1f0 : 1f0, t_cur, f_cur, tol_f)
                return _raycast_hit(g, origin, d_hat, t_hit)
            end
        end
    end

    miss
end

# ── Closest Point on Surface for SparseGrid ──────────────────────────────────

@inline function _block_tile_d2(g::SparseGrid, key::NTuple{3,Int}, p::Vec3)
    B = g.block_size
    nx, ny, nz = g.dims
    bi, bj, bk = key
    i0 = bi * B + 1; i1 = min(i0 + B, nx)
    j0 = bj * B + 1; j1 = min(j0 + B, ny)
    k0 = bk * B + 1; k1 = min(k0 + B, nz)
    x_lo = g.xs[i0]; x_hi = g.xs[i1]
    y_lo = g.ys[j0]; y_hi = g.ys[j1]
    z_lo = g.zs[k0]; z_hi = g.zs[k1]
    dx_b = p[1] < x_lo ? (x_lo - p[1]) : (p[1] > x_hi ? (p[1] - x_hi) : 0f0)
    dy_b = p[2] < y_lo ? (y_lo - p[2]) : (p[2] > y_hi ? (p[2] - y_hi) : 0f0)
    dz_b = p[3] < z_lo ? (z_lo - p[3]) : (p[3] > z_hi ? (p[3] - z_hi) : 0f0)
    dx_b * dx_b + dy_b * dy_b + dz_b * dz_b
end

@inline function _insert_cp_seed!(seeds::Vector{Tuple{Float32,Vec3}},
                                  best_d2::Base.RefValue{Float32},
                                  q::Vec3, p::Vec3, dx::Float32)
    dq = q - p
    d2 = dot(dq, dq)
    if d2 < best_d2[]
        best_d2[] = d2
    end
    cutoff_d = sqrt(best_d2[]) + dx
    d2 > cutoff_d * cutoff_d && return

    sep2 = (1.5f0 * dx)^2
    @inbounds for idx in eachindex(seeds)
        sd2, sq = seeds[idx]
        diff = q - sq
        if dot(diff, diff) <= sep2
            if d2 < sd2
                seeds[idx] = (d2, q)
            end
            return
        end
    end
    if length(seeds) < 4
        push!(seeds, (d2, q))
    else
        worst_idx = 1
        worst_d2 = seeds[1][1]
        @inbounds for idx in 2:length(seeds)
            if seeds[idx][1] > worst_d2
                worst_d2 = seeds[idx][1]
                worst_idx = idx
            end
        end
        if d2 < worst_d2
            seeds[worst_idx] = (d2, q)
        end
    end
end

function _scan_block_crossings!(tile::Array{Float32,3}, g::SparseGrid,
                                key::NTuple{3,Int}, p::Vec3, iso_f::Float32,
                                dx::Float32,
                                seeds::Vector{Tuple{Float32,Vec3}},
                                best_d2::Base.RefValue{Float32})
    B = g.block_size
    nx, ny, nz = g.dims
    bi, bj, bk = key
    i0 = bi * B + 1; i1 = min(i0 + B, nx)
    j0 = bj * B + 1; j1 = min(j0 + B, ny)
    k0 = bk * B + 1; k1 = min(k0 + B, nz)
    ni = i1 - i0 + 1
    nj = j1 - j0 + 1
    nk = k1 - k0 + 1

    all_pos = true; all_neg = true
    @inbounds for kk in 1:nk, jj in 1:nj, ii in 1:ni
        v = g[i0 + ii - 1, j0 + jj - 1, k0 + kk - 1] - iso_f
        tile[ii, jj, kk] = v
        v > 0f0 || (all_pos = false)
        v < 0f0 || (all_neg = false)
    end
    (all_pos || all_neg) && return

    @inbounds for kk in 1:nk
        zk = g.zs[k0 + kk - 1]
        for jj in 1:nj
            yj = g.ys[j0 + jj - 1]
            for ii in 1:ni
                xi = g.xs[i0 + ii - 1]
                v0 = tile[ii, jj, kk]
                if v0 == 0f0
                    _insert_cp_seed!(seeds, best_d2, Vec3(xi, yj, zk), p, dx)
                    continue
                end
                s0 = v0 < 0f0
                if ii < ni
                    v1 = tile[ii + 1, jj, kk]
                    if v1 != 0f0 && (v1 < 0f0) != s0
                        t = abs(v0) / (abs(v0) + abs(v1))
                        _insert_cp_seed!(seeds, best_d2, Vec3(xi + t * dx, yj, zk), p, dx)
                    end
                end
                if jj < nj
                    v1 = tile[ii, jj + 1, kk]
                    if v1 != 0f0 && (v1 < 0f0) != s0
                        t = abs(v0) / (abs(v0) + abs(v1))
                        _insert_cp_seed!(seeds, best_d2, Vec3(xi, yj + t * dx, zk), p, dx)
                    end
                end
                if kk < nk
                    v1 = tile[ii, jj, kk + 1]
                    if v1 != 0f0 && (v1 < 0f0) != s0
                        t = abs(v0) / (abs(v0) + abs(v1))
                        _insert_cp_seed!(seeds, best_d2, Vec3(xi, yj, zk + t * dx), p, dx)
                    end
                end
            end
        end
    end
end

# Project point `q` onto the trilinear isosurface `sparse_sample(g, q) == iso_f`
# via damped Newton iterations using the exact trilinear gradient.
function _project_to_iso(g::SparseGrid, q::Vec3, iso_f::Float32,
                         dx::Float32, tol_f::Float32; n_steps::Int = 8)
    max_step = 0.5f0 * dx
    q_cur = _clamp_to_grid(g, q)
    for _ in 1:n_steps
        val, grad = _sparse_sample_and_grad(g, q_cur)
        f = val - iso_f
        abs(f) <= tol_f && return q_cur
        g2 = dot(grad, grad)
        g2 < 1f-12 && return q_cur
        step_v = -(f / g2) * grad
        sn = norm(step_v)
        if sn > max_step
            step_v = step_v * (max_step / sn)
        end
        q_cur = _clamp_to_grid(g, q_cur + step_v)
    end
    q_cur
end

function _refine_closest_point(g::SparseGrid, q0::Vec3, p::Vec3, iso_f::Float32,
                               dx::Float32, tol_f::Float32, max_iters::Int)
    iso_tol = max(10f0 * tol_f, 1f-3 * dx)
    q = _project_to_iso(g, q0, iso_f, dx, tol_f)
    if abs(sparse_sample(g, q) - iso_f) > iso_tol
        q = q0
    end
    d2 = dot(q - p, q - p)

    for _ in 1:max_iters
        _, grad = _sparse_sample_and_grad(g, q)
        gn = norm(grad)
        gn < 1f-10 && break
        n = grad / gn
        r = p - q
        r_t = r - dot(r, n) * n
        rt_n = norm(r_t)
        rt_n <= tol_f && break

        base_step = rt_n > 0.5f0 * dx ? r_t * (0.5f0 * dx / rt_n) : r_t
        improved = false
        α = 1f0
        for _ in 1:5
            q_try = _project_to_iso(g, q + α * base_step, iso_f, dx, tol_f)
            if abs(sparse_sample(g, q_try) - iso_f) <= iso_tol
                d2_try = dot(q_try - p, q_try - p)
                if d2_try < d2 - 1f-12
                    q = q_try
                    d2 = d2_try
                    improved = true
                    break
                end
            end
            α *= 0.5f0
        end
        improved || break
    end
    (q, d2)
end

"""
    sparse_closest_point(g::SparseGrid, p::Vec3;
                         iso=0f0, tol=1f-4 * voxel_size(g), max_iters=32)
        → (found::Bool, point::Vec3, distance::Float32, signed_distance::Float32, normal::Vec3)

Find the globally closest point on the `iso` isosurface of `g` to world point
`p` [mm], without assuming `|∇g| = 1` or relying on gradient descent from `p`.

Stage 1 performs branch-and-bound search over surface-bearing sparse blocks to
locate the closest edge-crossing seeds (immune to flat `bg_blocks`, queries
outside grid bounds, disconnected components, and un-redistanced booleans).
Stage 2 refines the best seeds onto the trilinear isosurface via monotonic
tangential projection with exact trilinear gradients.

Note: each call rebuilds the list of candidate surface blocks (a few ms per query
on very large grids with `~10⁴` active blocks such as the full aerospike).
"""
function sparse_closest_point(g::SparseGrid, p::Vec3;
                              iso::Real = 0f0,
                              tol::Real = 1f-4 * voxel_size(g),
                              max_iters::Int = 32)
    iso_f = Float32(iso)
    dx = voxel_size(g)
    tol_f = max(Float32(tol), 1f-6 * dx)
    f_p = sparse_sample(g, p) - iso_f
    not_found = (found = false, point = Vec3(0f0, 0f0, 0f0),
                 distance = Inf32, signed_distance = f_p,
                 normal = Vec3(0f0, 0f0, 0f0))

    nx, ny, nz = g.dims
    (nx < 2 || ny < 2 || nz < 2) && return not_found

    cand_blocks = _surface_candidate_blocks(g, iso_f)
    isempty(cand_blocks) && return not_found

    B = g.block_size
    tile = Array{Float32,3}(undef, B + 1, B + 1, B + 1)
    seeds = Tuple{Float32,Vec3}[]
    sizehint!(seeds, 4)
    best_d2 = Ref(Inf32)

    # Fast local probe: check the block containing `p` first to establish a tight
    # upper bound and avoid sorting far-away blocks on near-surface queries.
    nbx = cld(nx, B); nby = cld(ny, B); nbz = cld(nz, B)
    blk_w = Float32(B) * dx
    bi_p = clamp(floor(Int, (p[1] - g.xs[1]) / blk_w), 0, nbx - 1)
    bj_p = clamp(floor(Int, (p[2] - g.ys[1]) / blk_w), 0, nby - 1)
    bk_p = clamp(floor(Int, (p[3] - g.zs[1]) / blk_w), 0, nbz - 1)
    home_key = (bi_p, bj_p, bk_p)
    scanned_home = false
    if haskey(g.blocks, home_key)
        _scan_block_crossings!(tile, g, home_key, p, iso_f, dx, seeds, best_d2)
        scanned_home = true
    end

    # Collect remaining candidate blocks within the current branch-and-bound cutoff
    ranked = Tuple{Float32,NTuple{3,Int}}[]
    cutoff2 = isfinite(best_d2[]) ? (sqrt(best_d2[]) + dx)^2 : Inf32
    sizehint!(ranked, isfinite(cutoff2) ? 16 : length(cand_blocks))
    for key in cand_blocks
        (scanned_home && key == home_key) && continue
        d2_b = _block_tile_d2(g, key, p)
        d2_b <= cutoff2 && push!(ranked, (d2_b, key))
    end
    sort!(ranked; by = first)

    for (d2_b, key) in ranked
        if isfinite(best_d2[])
            c = sqrt(best_d2[]) + dx
            d2_b > c * c && break
        end
        _scan_block_crossings!(tile, g, key, p, iso_f, dx, seeds, best_d2)
    end

    isempty(seeds) && return not_found

    q_best = seeds[1][2]
    d2_best = Inf32
    for (_, q0) in seeds
        q_ref, d2_ref = _refine_closest_point(g, q0, p, iso_f, dx, tol_f, max_iters)
        if d2_ref < d2_best
            d2_best = d2_ref
            q_best = q_ref
        end
    end

    dist = sqrt(max(d2_best, 0f0))
    sdist = dist <= tol_f ? 0f0 : (f_p < 0f0 ? -dist : dist)
    nrm = sparse_normal(g, q_best)
    (found = true, point = q_best, distance = dist, signed_distance = sdist, normal = nrm)
end
