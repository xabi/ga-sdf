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
#    - Queries     : sparse_sample, sparse_normal, sparse_volume_mm3, sparse_bbox
#    - Maintenance : empty_like, copy, sparse_compact!, voxel_size

const SPARSE_BLOCK_SIZE = 16

"""
    SparseGrid(dims, xs, ys, zs; bg_value=1f0, block_size=16)

Block-sparse 3D scalar grid. Logical dimensions are `dims=(nx,ny,nz)`;
only chunks `block_size³` containing active narrow-band voxels are allocated.
Indexing is 1-based and dense-compatible: `g[i,j,k]` returns the block's
background value when unallocated; writes auto-allocate.
"""
mutable struct SparseGrid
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
voxel_size(g::SparseGrid) = length(g.xs) > 1 ? Float32(g.xs[2] - g.xs[1]) : 1f0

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

active_blocks(g::SparseGrid) = pairs(g.blocks)
n_active(g::SparseGrid) = length(g.blocks)

function occupancy(g::SparseGrid)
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

"""
    sparse_sample(g::SparseGrid, p::Vec3) → Float32

Trilinearly interpolate the SDF value of `g` at world position `p` [mm].
Returns `g.bg_value` outside grid bounds.
"""
function sparse_sample(g::SparseGrid, p::Vec3)
    nx, ny, nz = g.dims
    dx = voxel_size(g)
    fx = (p[1] - g.xs[1]) / dx + 1f0
    fy = (p[2] - g.ys[1]) / dx + 1f0
    fz = (p[3] - g.zs[1]) / dx + 1f0
    (fx < 1f0 || fx > nx || fy < 1f0 || fy > ny || fz < 1f0 || fz > nz) && return g.bg_value

    i0 = clamp(floor(Int, fx), 1, nx - 1); tx = fx - i0
    j0 = clamp(floor(Int, fy), 1, ny - 1); ty = fy - j0
    k0 = clamp(floor(Int, fz), 1, nz - 1); tz = fz - k0

    c000 = g[i0,   j0,   k0  ]; c100 = g[i0+1, j0,   k0  ]
    c010 = g[i0,   j0+1, k0  ]; c110 = g[i0+1, j0+1, k0  ]
    c001 = g[i0,   j0,   k0+1]; c101 = g[i0+1, j0,   k0+1]
    c011 = g[i0,   j0+1, k0+1]; c111 = g[i0+1, j0+1, k0+1]

    c00 = c000 * (1f0 - tx) + c100 * tx
    c10 = c010 * (1f0 - tx) + c110 * tx
    c01 = c001 * (1f0 - tx) + c101 * tx
    c11 = c011 * (1f0 - tx) + c111 * tx

    c0 = c00 * (1f0 - ty) + c10 * ty
    c1 = c01 * (1f0 - ty) + c11 * ty
    c0 * (1f0 - tz) + c1 * tz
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
function sparse_volume_mm3(g::SparseGrid)
    B = g.block_size
    nx, ny, nz = g.dims
    nbx = cld(nx, B); nby = cld(ny, B); nbz = cld(nz, B)
    dx = Float64(voxel_size(g))
    vox_vol = dx^3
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

    count_neg * vox_vol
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
