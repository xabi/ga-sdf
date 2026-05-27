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
