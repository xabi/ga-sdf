# ============================================================
#  paint_helix_walls_gpu.jl — KernelAbstractions port of
#  paint_helix_walls_sparse for CUDA / Metal / CPU testing.
# ============================================================
#
#  Strategy per channel:
#    1. CPU: enumerate (motor, block) work-items and pre-allocate
#       blocks in the channel's SparseGrid (Dict ops are not
#       GPU-friendly, so they happen single-threaded here).
#    2. Pack blocks/motors/work_items into contiguous Arrays.
#    3. Upload to backend.
#    4. Launch kernel: one thread per (work_item, voxel).
#       Each thread checks if its voxel is in the motor's window;
#       if yes, transforms to motor-local, evaluates profile_fn,
#       and writes min into the block via Atomix.@atomic.
#    5. Download blocks and write back into the SparseGrid.
#
#  Backends:
#    backend = CPU()              → serial KA reference (correctness)
#    backend = CUDABackend()      → NVIDIA GPU   (need `using CUDA`)
#    backend = MetalBackend()     → Apple GPU    (need `using Metal`)

using KernelAbstractions
using Atomix
const KA = KernelAbstractions

# ── Backend-portable array upload ─────────────────────────────────────────────

_upload(::KA.CPU, x::AbstractArray) = x
function _upload(backend::KA.Backend, x::AbstractArray)
    out = KA.allocate(backend, eltype(x), size(x))
    KA.copyto!(backend, out, x)
    out
end

# ── The kernel ────────────────────────────────────────────────────────────────
# ndrange = (B, B, B * n_work).  Each thread handles ONE voxel of ONE work_item.
#   local index   (li, lj, lk_combined) where lk_combined = (work-1)*B + lk
#
# Atomic min on Float32 is provided by Atomix on CUDA and Metal (via CAS where
# native atomic_min is unavailable). On CPU backend it's a simple read-modify-
# write — fine for correctness checks.

@kernel function _paint_helix_walls_kernel!(
        blocks,                     # (B, B, B, n_blocks)  ← writable, atomic
        @Const(motors),             # Vector{Motor}
        @Const(work_items),         # (2, n_work) — [motor_idx; block_idx]
        @Const(block_origins),      # (3, n_blocks) — [i0; j0; k0]  global voxel indices
        @Const(xs), @Const(ys), @Const(zs),
        profile_fn,
        r_bound::Float32,
        nx::Int32, ny::Int32, nz::Int32,
        B::Int32)

    li_, lj_, lk_combined = @index(Global, NTuple)
    @inbounds begin
        li = Int32(li_); lj = Int32(lj_); lkc = Int32(lk_combined)

        n_work = Int32(size(work_items, 2))
        work_idx = ((lkc - Int32(1)) ÷ B) + Int32(1)
        lk       = ((lkc - Int32(1)) % B) + Int32(1)

        if work_idx <= n_work && li <= B && lj <= B
            motor_idx = work_items[Int32(1), work_idx]
            block_idx = work_items[Int32(2), work_idx]

            i0 = block_origins[Int32(1), block_idx]
            j0 = block_origins[Int32(2), block_idx]
            k0 = block_origins[Int32(3), block_idx]

            gi = i0 + li - Int32(1)
            gj = j0 + lj - Int32(1)
            gk = k0 + lk - Int32(1)

            if gi >= Int32(1) && gj >= Int32(1) && gk >= Int32(1) &&
               gi <= nx && gj <= ny && gk <= nz
                M = motors[motor_idx]
                p = Vec3(xs[gi], ys[gj], zs[gk])
                origin = apply_motor(M, Vec3(0f0, 0f0, 0f0))

                if abs(p[1] - origin[1]) <= r_bound &&
                   abs(p[2] - origin[2]) <= r_bound &&
                   abs(p[3] - origin[3]) <= r_bound
                    lp  = motor_to_local(M, p)
                    val = profile_fn(lp[1], lp[2])
                    # CAS-based atomic min (Float32 atomic_min isn't a native op).
                    ref = Atomix.IndexableRef(blocks,
                        (Int64(li), Int64(lj), Int64(lk), Int64(block_idx)))
                    old = blocks[li, lj, lk, block_idx]
                    while val < old
                        result = Atomix.replace!(ref, old, val)
                        if result.success
                            break
                        end
                        old = result.old
                    end
                end
            end
        end
    end
end

# ── Host driver ───────────────────────────────────────────────────────────────

"""
    paint_helix_walls_sparse_gpu(xs, ys, zs, all_frames, profile_fn, r_bound;
                                  backend=KernelAbstractions.CPU())
        → Vector{SparseGrid}

Backend-portable port of `paint_helix_walls_sparse`. Returns one `SparseGrid`
per channel (bg_value=1f0), only blocks intersecting a wall fin are allocated.

`backend` accepts any `KernelAbstractions.Backend` — `CPU()` runs the kernel
serially (for correctness reference); `CUDABackend()` / `MetalBackend()`
require the respective package to be loaded.
"""
function paint_helix_walls_sparse_gpu(xs, ys, zs,
                                       all_frames::Vector{Vector{Motor}},
                                       profile_fn, r_bound::Float32;
                                       backend::KA.Backend = KA.CPU())
    nx = length(xs); ny = length(ys); nz = length(zs)
    n_channels = length(all_frames)
    B = SPARSE_BLOCK_SIZE
    grids = [SparseGrid((nx, ny, nz), xs, ys, zs; bg_value=1f0, block_size=B)
             for _ in 1:n_channels]

    xs_f = collect(Float32, xs)
    ys_f = collect(Float32, ys)
    zs_f = collect(Float32, zs)
    xs_d = _upload(backend, xs_f)
    ys_d = _upload(backend, ys_f)
    zs_d = _upload(backend, zs_f)

    for ch in 1:n_channels
        frames = all_frames[ch]
        isempty(frames) && continue
        wg = grids[ch]

        # ── 1. Enumerate work items + pre-allocate blocks (CPU, single-threaded)
        key_to_idx = Dict{NTuple{3,Int}, Int}()
        block_keys = NTuple{3,Int}[]
        work_pairs = Tuple{Int,Int}[]   # (motor_idx, block_idx)

        for (mi, M) in enumerate(frames)
            origin = apply_motor(M, Vec3(0f0, 0f0, 0f0))
            i0 = max(1, searchsortedfirst(xs, origin[1] - r_bound))
            i1 = min(nx, searchsortedlast(xs,  origin[1] + r_bound))
            j0 = max(1, searchsortedfirst(ys, origin[2] - r_bound))
            j1 = min(ny, searchsortedlast(ys,  origin[2] + r_bound))
            k0 = max(1, searchsortedfirst(zs, origin[3] - r_bound))
            k1 = min(nz, searchsortedlast(zs,  origin[3] + r_bound))
            (i0 > i1 || j0 > j1 || k0 > k1) && continue

            bi_lo = (i0 - 1) ÷ B; bi_hi = (i1 - 1) ÷ B
            bj_lo = (j0 - 1) ÷ B; bj_hi = (j1 - 1) ÷ B
            bk_lo = (k0 - 1) ÷ B; bk_hi = (k1 - 1) ÷ B

            for bk in bk_lo:bk_hi, bj in bj_lo:bj_hi, bi in bi_lo:bi_hi
                key = (bi, bj, bk)
                idx = get(key_to_idx, key, 0)
                if idx == 0
                    push!(block_keys, key)
                    idx = length(block_keys)
                    key_to_idx[key] = idx
                end
                push!(work_pairs, (mi, idx))
            end
        end

        n_blocks = length(block_keys)
        n_work   = length(work_pairs)
        (n_blocks == 0 || n_work == 0) && continue

        # ── 2. Pack flat arrays
        blocks_flat = fill(1f0, B, B, B, n_blocks)
        block_origins = Matrix{Int32}(undef, 3, n_blocks)
        for (idx, (bi, bj, bk)) in enumerate(block_keys)
            block_origins[1, idx] = Int32(bi * B + 1)
            block_origins[2, idx] = Int32(bj * B + 1)
            block_origins[3, idx] = Int32(bk * B + 1)
        end

        motors_arr = collect(frames)

        work_packed = Matrix{Int32}(undef, 2, n_work)
        for (wi, (mi, bidx)) in enumerate(work_pairs)
            work_packed[1, wi] = Int32(mi)
            work_packed[2, wi] = Int32(bidx)
        end

        # ── 3. Upload to backend
        blocks_d   = _upload(backend, blocks_flat)
        motors_d   = _upload(backend, motors_arr)
        work_d     = _upload(backend, work_packed)
        bk_orig_d  = _upload(backend, block_origins)

        # ── 4. Launch kernel — workgroup 8×8×4 = 256 threads (CUDA-safe).
        # ndrange = (B, B, B*n_work) — KA tiles workgroups to cover it.
        kernel = _paint_helix_walls_kernel!(backend, (8, 8, 4))
        kernel(blocks_d, motors_d, work_d, bk_orig_d,
               xs_d, ys_d, zs_d, profile_fn,
               r_bound, Int32(nx), Int32(ny), Int32(nz), Int32(B);
               ndrange = (B, B, B * n_work))
        KA.synchronize(backend)

        # ── 5. Download and write back to SparseGrid
        blocks_host = backend isa KA.CPU ? blocks_d : Array(blocks_d)
        for (idx, key) in enumerate(block_keys)
            blk = Array{Float32, 3}(undef, B, B, B)
            @inbounds for k in 1:B, j in 1:B, i in 1:B
                blk[i, j, k] = blocks_host[i, j, k, idx]
            end
            wg.blocks[key] = blk
        end
    end

    grids
end

# ============================================================
#  voxelize_sparse_gpu — KA port of _voxelize_cpu_sparse fine pass.
#  Coarse pass + block allocation stay on CPU (Dict ops, cheap).
#  Fine pass = one thread per voxel, no atomics, no race.
# ============================================================

@kernel function _voxelize_fine_kernel!(
        blocks,                     # (B, B, B, n_blocks) ← writable, no race
        @Const(block_origins),      # (3, n_blocks) — global voxel low corners [i0; j0; k0]
        @Const(coarse_act),         # (cnx, cny, cnz) UInt8 — 1 = active coarse cell
        @Const(xs), @Const(ys), @Const(zs),
        scene_fn,
        F::Int32, nx::Int32, ny::Int32, nz::Int32,
        cnx::Int32, cny::Int32, cnz::Int32, B::Int32)

    li_, lj_, lk_combined = @index(Global, NTuple)
    @inbounds begin
        li = Int32(li_); lj = Int32(lj_); lkc = Int32(lk_combined)
        n_blocks = Int32(size(blocks, 4))
        block_idx = ((lkc - Int32(1)) ÷ B) + Int32(1)
        lk        = ((lkc - Int32(1)) % B) + Int32(1)

        if block_idx <= n_blocks && li <= B && lj <= B
            i0 = block_origins[Int32(1), block_idx]
            j0 = block_origins[Int32(2), block_idx]
            k0 = block_origins[Int32(3), block_idx]

            gi = i0 + li - Int32(1)
            gj = j0 + lj - Int32(1)
            gk = k0 + lk - Int32(1)

            if gi <= nx && gj <= ny && gk <= nz
                ci = ((gi - Int32(1)) ÷ F) + Int32(1)
                cj = ((gj - Int32(1)) ÷ F) + Int32(1)
                ck = ((gk - Int32(1)) ÷ F) + Int32(1)
                if ci <= cnx && cj <= cny && ck <= cnz &&
                   coarse_act[ci, cj, ck] != UInt8(0)
                    p = Vec3(xs[gi], ys[gj], zs[gk])
                    blocks[li, lj, lk, block_idx] = scene_fn(p)
                end
            end
        end
    end
end

"""
    voxelize_sparse_gpu(scene_fn, bbox_min, bbox_max, resolution; backend=KA.CPU())
        → (SparseGrid, xs, ys, zs)

Same semantics as `voxelize(...; sparse=true)` but the per-voxel fine pass
runs on `backend` (CUDA / Metal / KA-CPU). Coarse pass + block allocation
stay on CPU.
"""
function voxelize_sparse_gpu(scene_fn, bbox_min::Vec3, bbox_max::Vec3,
                              resolution::Float32;
                              backend::KA.Backend = KA.CPU())
    xs = Float32.(range(bbox_min[1], bbox_max[1], step=resolution))
    ys = Float32.(range(bbox_min[2], bbox_max[2], step=resolution))
    zs = Float32.(range(bbox_min[3], bbox_max[3], step=resolution))
    nx, ny, nz = length(xs), length(ys), length(zs)
    println("Grid       : $nx × $ny × $nz = $(nx*ny*nz) voxels")
    println("Backend    : $(typeof(backend)) (fine pass)")

    F = 4
    band = Float32(F) * resolution * Float32(sqrt(3.0)) * 2f0
    cnx = cld(nx, F); cny = cld(ny, F); cnz = cld(nz, F)
    coarse_d   = Array{Float32}(undef, cnx, cny, cnz)
    coarse_act = zeros(UInt8, cnx, cny, cnz)

    # ── Coarse pass (CPU, threaded) ─────────────────────────────────────────
    Threads.@threads for ck in 1:cnz
        for cj in 1:cny, ci in 1:cnx
            i = (ci - 1) * F + 1
            j = (cj - 1) * F + 1
            k = (ck - 1) * F + 1
            d = scene_fn(Vec3(xs[i], ys[j], zs[k]))
            @inbounds coarse_d[ci, cj, ck] = d
            abs(d) <= band && (@inbounds coarse_act[ci, cj, ck] = UInt8(1))
        end
    end

    # ── Allocate sparse grid + identify active blocks (CPU, single thread) ──
    B  = SPARSE_BLOCK_SIZE
    g  = SparseGrid((nx, ny, nz), xs, ys, zs; bg_value=0f0, block_size=B)
    nbx = cld(nx, B); nby = cld(ny, B); nbz = cld(nz, B)
    cF  = B ÷ F
    block_keys = NTuple{3,Int}[]
    for bk in 0:nbz-1, bj in 0:nby-1, bi in 0:nbx-1
        ci0 = bi*cF + 1; ci1 = min(ci0 + cF - 1, cnx)
        cj0 = bj*cF + 1; cj1 = min(cj0 + cF - 1, cny)
        ck0 = bk*cF + 1; ck1 = min(ck0 + cF - 1, cnz)
        any_active = false
        @inbounds for ck in ck0:ck1, cj in cj0:cj1, ci in ci0:ci1
            coarse_act[ci, cj, ck] != UInt8(0) && (any_active = true; break)
        end
        if any_active
            blk = Array{Float32}(undef, B, B, B)
            @inbounds for lk in 1:B, lj in 1:B, li in 1:B
                ci = clamp((bi*B + li - 1) ÷ F + 1, 1, cnx)
                cj = clamp((bj*B + lj - 1) ÷ F + 1, 1, cny)
                ck = clamp((bk*B + lk - 1) ÷ F + 1, 1, cnz)
                blk[li, lj, lk] = coarse_d[ci, cj, ck]
            end
            g.blocks[(bi, bj, bk)] = blk
            push!(block_keys, (bi, bj, bk))
        else
            @inbounds g.bg_blocks[(bi, bj, bk)] = coarse_d[ci0, cj0, ck0]
        end
    end

    n_blocks = length(block_keys)
    n_total  = nbx * nby * nbz
    occ_pct  = round(100 * n_blocks / n_total, digits=1)
    println("Sparse blocks  : $n_blocks/$n_total ($occ_pct%)")

    if n_blocks == 0
        return g, xs, ys, zs
    end

    # ── Pack flat arrays for GPU fine pass ──────────────────────────────────
    blocks_flat   = Array{Float32, 4}(undef, B, B, B, n_blocks)
    block_origins = Matrix{Int32}(undef, 3, n_blocks)
    for (idx, key) in enumerate(block_keys)
        bi, bj, bk = key
        block_origins[1, idx] = Int32(bi * B + 1)
        block_origins[2, idx] = Int32(bj * B + 1)
        block_origins[3, idx] = Int32(bk * B + 1)
        @inbounds copyto!(view(blocks_flat, :, :, :, idx), g.blocks[key])
    end

    # ── Upload + launch ─────────────────────────────────────────────────────
    blocks_d     = _upload(backend, blocks_flat)
    origins_d    = _upload(backend, block_origins)
    coarse_act_d = _upload(backend, coarse_act)
    xs_d         = _upload(backend, xs)
    ys_d         = _upload(backend, ys)
    zs_d         = _upload(backend, zs)

    kernel = _voxelize_fine_kernel!(backend, (8, 8, 4))
    kernel(blocks_d, origins_d, coarse_act_d, xs_d, ys_d, zs_d, scene_fn,
           Int32(F), Int32(nx), Int32(ny), Int32(nz),
           Int32(cnx), Int32(cny), Int32(cnz), Int32(B);
           ndrange = (B, B, B * n_blocks))
    KA.synchronize(backend)

    # ── Download blocks back into SparseGrid ────────────────────────────────
    blocks_host = backend isa KA.CPU ? blocks_d : Array(blocks_d)
    for (idx, key) in enumerate(block_keys)
        @inbounds copyto!(g.blocks[key], view(blocks_host, :, :, :, idx))
    end
    g, xs, ys, zs
end

voxelize_sparse_gpu(scene_fn, bmin::Vec3, bmax::Vec3, res::Float64; kw...) =
    voxelize_sparse_gpu(scene_fn, bmin, bmax, Float32(res); kw...)
