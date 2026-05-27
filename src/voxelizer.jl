# ============================================================
#  voxelizer.jl — SDF grid evaluation (CPU + CUDA + Metal)
# ============================================================

using LinearAlgebra

# ─────────────────────────────────────────────────────────────
# KERNELS  (defined only when the corresponding backend is loaded)
# ─────────────────────────────────────────────────────────────
if HAS_CUDA
    @eval begin
        # ── Voxelization kernels ───────────────────────────────────────────────

        function narrowband_coarse_kernel_cuda!(grid, active, scene_fn,
                                                xs, ys, zs,
                                                nx::Int32, ny::Int32, nz::Int32,
                                                cnx::Int32, cny::Int32, cnz::Int32,
                                                F::Int32, band::Float32)
            idx = (blockIdx().x - 1i32) * blockDim().x + threadIdx().x
            idx > cnx * cny * cnz && return

            ci = ((idx - 1i32) % cnx) + 1i32
            cj = ((idx - 1i32) ÷ cnx % cny) + 1i32
            ck = ((idx - 1i32) ÷ (cnx * cny)) + 1i32

            ii0 = (ci - 1i32) * F + 1i32
            jj0 = (cj - 1i32) * F + 1i32
            kk0 = (ck - 1i32) * F + 1i32

            d = scene_fn(Vec3(xs[ii0], ys[jj0], zs[kk0]))

            ii1 = min(ii0 + F - 1i32, nx)
            jj1 = min(jj0 + F - 1i32, ny)
            kk1 = min(kk0 + F - 1i32, nz)

            if abs(d) <= band
                for kk in kk0:kk1, jj in jj0:jj1, ii in ii0:ii1
                    @inbounds active[ii, jj, kk] = 0x01
                end
            else
                for kk in kk0:kk1, jj in jj0:jj1, ii in ii0:ii1
                    @inbounds grid[ii, jj, kk] = d
                end
            end
            return
        end

        function narrowband_fine_kernel_cuda!(grid, active, scene_fn,
                                              xs, ys, zs,
                                              nx::Int32, ny::Int32, nz::Int32)
            idx = (blockIdx().x - 1i32) * blockDim().x + threadIdx().x
            idx > nx * ny * nz && return
            i = ((idx - 1i32) % nx) + 1i32
            j = ((idx - 1i32) ÷ nx % ny) + 1i32
            k = ((idx - 1i32) ÷ (nx * ny)) + 1i32
            @inbounds active[i, j, k] == 0x00 && return
            @inbounds grid[i, j, k] = scene_fn(Vec3(xs[i], ys[j], zs[k]))
            return
        end

        # ── carve_path! kernel ─────────────────────────────────────────────────
        # work[1,tid]=motor_idx  work[2,tid]=i  work[3,tid]=j  work[4,tid]=k
        function carve_path_kernel_cuda!(solid_grid, work, motors,
                                          xs, ys, zs, profile,
                                          nx::Int32, ny::Int32, nz::Int32,
                                          n_work::Int32)
            tid = (blockIdx().x - 1i32) * blockDim().x + threadIdx().x
            tid > n_work && return

            mi = @inbounds work[1, tid]
            ii = @inbounds work[2, tid]
            jj = @inbounds work[3, tid]
            kk = @inbounds work[4, tid]

            M   = @inbounds motors[mi]
            p_l = motor_to_local(M, Vec3(xs[ii], ys[jj], zs[kk]))
            val = profile(p_l[1], p_l[2])

            if val < 0f0
                CUDA.@atomic solid_grid[ii, jj, kk] = max(solid_grid[ii, jj, kk], -val)
            end
            return
        end

        # ── CPS kernels ────────────────────────────────────────────────────────
        # pts[1..3, pi] = (px, py, pz)
        # pts[4..5, pi] = (rx, ry)  right vector
        # pts[6,    pi] = is_vert   (1f0 = vertical segment, 0f0 = normal)
        # work[1..4, tid] = (pt_idx, ix, iy, iz)

        # Passe 1 : distance² minimale au chemin le plus proche
        function cps_dist2_kernel!(dist2, pts, work, xs, ys, zs, n_work::Int32)
            tid = (blockIdx().x - 1i32) * blockDim().x + threadIdx().x
            tid > n_work && return
            pi = @inbounds work[1, tid]
            ix = @inbounds work[2, tid]
            iy = @inbounds work[3, tid]
            iz = @inbounds work[4, tid]
            dx = xs[ix] - pts[1, pi]
            dy = ys[iy] - pts[2, pi]
            dz = zs[iz] - pts[3, pi]
            d2 = dx*dx + dy*dy + dz*dz
            CUDA.@atomic dist2[ix, iy, iz] = min(dist2[ix, iy, iz], d2)
            return
        end

        # Passe 2 : applique le profil au point le plus proche uniquement
        function cps_apply_kernel!(grid, dist2, pts, work, xs, ys, zs,
                                    profile, tol::Float32,
                                    fixed_up::Bool, is_carve::Bool, n_work::Int32)
            tid = (blockIdx().x - 1i32) * blockDim().x + threadIdx().x
            tid > n_work && return
            pi = @inbounds work[1, tid]
            ix = @inbounds work[2, tid]
            iy = @inbounds work[3, tid]
            iz = @inbounds work[4, tid]
            dx = xs[ix] - pts[1, pi]
            dy = ys[iy] - pts[2, pi]
            dz = zs[iz] - pts[3, pi]
            d2 = dx*dx + dy*dy + dz*dz
            d2 > @inbounds(dist2[ix, iy, iz]) + tol && return
            rx = @inbounds pts[4, pi]
            ry = @inbounds pts[5, pi]
            is_vert = @inbounds(pts[6, pi]) > 0.5f0
            u = dx*rx + dy*ry
            v = if !fixed_up
                dy
            elseif is_vert
                -dx*ry + dy*rx
            else
                dz
            end
            sv = profile(u, v)
            if is_carve
                CUDA.@atomic grid[ix, iy, iz] = max(grid[ix, iy, iz], -sv)
            else
                CUDA.@atomic grid[ix, iy, iz] = min(grid[ix, iy, iz],  sv)
            end
            return
        end
    end
end

if HAS_METAL
    @eval begin
        function narrowband_coarse_kernel_metal!(grid, active, scene_fn,
                                                 xs, ys, zs,
                                                 nx::Int32, ny::Int32, nz::Int32,
                                                 cnx::Int32, cny::Int32, cnz::Int32,
                                                 F::Int32, band::Float32)
            idx = Int32(thread_position_in_grid_1d()) + Int32(1)
            idx > cnx * cny * cnz && return

            ci = ((idx - Int32(1)) % cnx) + Int32(1)
            cj = ((idx - Int32(1)) ÷ cnx % cny) + Int32(1)
            ck = ((idx - Int32(1)) ÷ (cnx * cny)) + Int32(1)

            ii0 = (ci - Int32(1)) * F + Int32(1)
            jj0 = (cj - Int32(1)) * F + Int32(1)
            kk0 = (ck - Int32(1)) * F + Int32(1)

            d = scene_fn(Vec3(xs[ii0], ys[jj0], zs[kk0]))

            ii1 = min(ii0 + F - Int32(1), nx)
            jj1 = min(jj0 + F - Int32(1), ny)
            kk1 = min(kk0 + F - Int32(1), nz)

            if abs(d) <= band
                for kk in kk0:kk1, jj in jj0:jj1, ii in ii0:ii1
                    @inbounds active[ii, jj, kk] = UInt8(1)
                end
            else
                for kk in kk0:kk1, jj in jj0:jj1, ii in ii0:ii1
                    @inbounds grid[ii, jj, kk] = d
                end
            end
            return
        end

        function narrowband_fine_kernel_metal!(grid, active, scene_fn,
                                               xs, ys, zs,
                                               nx::Int32, ny::Int32, nz::Int32)
            idx = Int32(thread_position_in_grid_1d()) + Int32(1)
            idx > nx * ny * nz && return
            i = ((idx - Int32(1)) % nx) + Int32(1)
            j = ((idx - Int32(1)) ÷ nx % ny) + Int32(1)
            k = ((idx - Int32(1)) ÷ (nx * ny)) + Int32(1)
            @inbounds active[i, j, k] == UInt8(0) && return
            @inbounds grid[i, j, k] = scene_fn(Vec3(xs[i], ys[j], zs[k]))
            return
        end
    end
end

# ─────────────────────────────────────────────────────────────
# PUBLIC API
# ─────────────────────────────────────────────────────────────

"""
    voxelize(scene_fn, bbox_min, bbox_max, resolution; use_gpu=true, sparse=true)

Evaluates `scene_fn(p::Vec3)::Float32` on a regular 3D grid.
Returns `(grid, xs, ys, zs)` where `grid` is:
- `SparseGrid`       if `sparse=true`  (default — block-sparse, CPU, ~5-10× less memory)
- `Array{Float32,3}` if `sparse=false` (dense, GPU-compatible)

Backend priority when `sparse=false` : CUDA > Metal > CPU.
`use_gpu=false` forces CPU regardless of available hardware.
`sparse=true` always uses CPU sparse path (use_gpu is ignored).
Pass `sparse=false` when downstream code requires a dense `Array{Float32,3}`
(Laplace solvers, direct Meshing.jl calls, GPU pipelines).
"""
function voxelize(scene_fn, bbox_min::Vec3, bbox_max::Vec3, resolution::Float32;
                  use_gpu::Bool=true, sparse::Bool=true)
    xs = Float32.(range(bbox_min[1], bbox_max[1], step=resolution))
    ys = Float32.(range(bbox_min[2], bbox_max[2], step=resolution))
    zs = Float32.(range(bbox_min[3], bbox_max[3], step=resolution))
    nx, ny, nz = length(xs), length(ys), length(zs)
    println("Grid       : $(nx) × $(ny) × $(nz) = $(nx*ny*nz) voxels")

    if sparse
        println("Backend    : CPU sparse ($(Threads.nthreads()) threads)")
        return _voxelize_cpu_sparse(scene_fn, xs, ys, zs, nx, ny, nz)
    end

    # Auto-fallback: closures capturing Vector/non-isbits data can't run on GPU
    gpu_ok = use_gpu && isbitstype(typeof(scene_fn))

    if gpu_ok && GPU_BACKEND === :cuda
        println("Backend    : CUDA  ($(CUDA.name(CUDA.device())))")
        _voxelize_cuda(scene_fn, xs, ys, zs, nx, ny, nz)
    elseif gpu_ok && GPU_BACKEND === :metal
        println("Backend    : Metal ($(Metal.device().name))")
        _voxelize_metal(scene_fn, xs, ys, zs, nx, ny, nz)
    else
        if use_gpu && !gpu_ok
            println("Backend    : CPU   ($(Threads.nthreads()) threads, SDF closure not isbits)")
        elseif use_gpu && GPU_BACKEND === :cpu
            println("Backend    : CPU   (no GPU found, falling back)")
        else
            println("Backend    : CPU   ($(Threads.nthreads()) threads)")
        end
        _voxelize_cpu(scene_fn, xs, ys, zs, nx, ny, nz)
    end
end

voxelize(scene_fn, bmin::Vec3, bmax::Vec3, res::Float64; kw...) =
    voxelize(scene_fn, bmin, bmax, Float32(res); kw...)

"""
    offset(grid, δ)

Offset a voxel SDF field by `δ` mm.

- `δ > 0` : expands the shape  (positive dilation)
- `δ < 0` : shrinks the shape  (negative erosion)

Returns a new grid; the input is not modified.

    grid, xs, ys, zs = voxelize(scene_fn, ...)
    thick = offset(grid, -1.5f0)   # 1.5 mm inward shell
"""
offset(grid::Array{Float32,3}, δ::Float32) = grid .- δ
offset(grid::Array{Float32,3}, δ::Real)    = offset(grid, Float32(δ))

"""
    carve_sdf!(solid_grid, xs, ys, zs, sdf_fn, bbox_min, bbox_max)

Subtract an arbitrary SDF cavity from a voxel solid grid.
Equivalent to `solid = sdf_subtract(solid, cavity_sdf)` in voxel space:
  `grid[i,j,k] = max(grid[i,j,k], -sdf_fn(p))`

Only iterates over voxels within [bbox_min, bbox_max] for efficiency.
"""
function carve_sdf!(solid_grid::Array{Float32,3}, xs, ys, zs,
                    sdf_fn, bbox_min::Vec3, bbox_max::Vec3)
    nx, ny, nz = size(solid_grid)
    i0 = max(1, searchsortedfirst(xs, bbox_min[1]))
    i1 = min(nx, searchsortedlast(xs,  bbox_max[1]))
    j0 = max(1, searchsortedfirst(ys, bbox_min[2]))
    j1 = min(ny, searchsortedlast(ys,  bbox_max[2]))
    k0 = max(1, searchsortedfirst(zs, bbox_min[3]))
    k1 = min(nz, searchsortedlast(zs,  bbox_max[3]))
    Threads.@threads for k in k0:k1
        for j in j0:j1, i in i0:i1
            @inbounds sval = solid_grid[i, j, k]
            sval >= 0f0 && continue   # already void — cavity constrained to solid
            p   = Vec3(xs[i], ys[j], zs[k])
            val = Float32(sdf_fn(p))
            if val < 0f0
                @inbounds solid_grid[i, j, k] = max(sval, -val)
            end
        end
    end
end

"""
    paint_sdf!(grid, xs, ys, zs, sdf_fn, bbox_min, bbox_max)

Peint `sdf_fn` dans `grid` : pour chaque voxel dans la bbox où `sdf_fn(p) < 0`,
applique `min(grid, sdf_fn(p))` — rend le voxel solide (valeur négative).
Utilisé pour rendre les manifolds visibles dans le ch_grid canaux.
"""
function paint_sdf!(grid::Array{Float32,3}, xs, ys, zs,
                    sdf_fn, bbox_min::Vec3, bbox_max::Vec3)
    nx, ny, nz = size(grid)
    i0 = max(1, searchsortedfirst(xs, bbox_min[1]))
    i1 = min(nx, searchsortedlast(xs,  bbox_max[1]))
    j0 = max(1, searchsortedfirst(ys, bbox_min[2]))
    j1 = min(ny, searchsortedlast(ys,  bbox_max[2]))
    k0 = max(1, searchsortedfirst(zs, bbox_min[3]))
    k1 = min(nz, searchsortedlast(zs,  bbox_max[3]))
    Threads.@threads for k in k0:k1
        for j in j0:j1, i in i0:i1
            p   = Vec3(xs[i], ys[j], zs[k])
            val = Float32(sdf_fn(p))
            if val < 0f0
                @inbounds grid[i, j, k] = min(grid[i, j, k], val)
            end
        end
    end
end

# Sparse variants — iterate block-by-block intersecting the bbox.
# carve only touches existing blocks (no allocation), paint may allocate new blocks.

function carve_sdf!(grid::SparseGrid, xs, ys, zs,
                    sdf_fn, bbox_min::Vec3, bbox_max::Vec3)
    nx, ny, nz = grid.dims
    B = grid.block_size
    i0 = max(1, searchsortedfirst(xs, bbox_min[1]))
    i1 = min(nx, searchsortedlast(xs,  bbox_max[1]))
    j0 = max(1, searchsortedfirst(ys, bbox_min[2]))
    j1 = min(ny, searchsortedlast(ys,  bbox_max[2]))
    k0 = max(1, searchsortedfirst(zs, bbox_min[3]))
    k1 = min(nz, searchsortedlast(zs,  bbox_max[3]))
    (i0 > i1 || j0 > j1 || k0 > k1) && return

    bi_lo = (i0 - 1) ÷ B; bi_hi = (i1 - 1) ÷ B
    bj_lo = (j0 - 1) ÷ B; bj_hi = (j1 - 1) ÷ B
    bk_lo = (k0 - 1) ÷ B; bk_hi = (k1 - 1) ÷ B

    dx = length(xs) > 1 ? xs[2] - xs[1] : 1f0
    # 2× safety: matches voxelize narrow-band convention for non-Lipschitz SDFs.
    block_diag = Float32(B) * dx * Float32(sqrt(3.0)) * 2f0

    # Gather active block keys touched by the bbox (avoids per-thread Dict races).
    keys_list = NTuple{3,Int}[]
    for bk in bk_lo:bk_hi, bj in bj_lo:bj_hi, bi in bi_lo:bi_hi
        haskey(grid.blocks, (bi, bj, bk)) && push!(keys_list, (bi, bj, bk))
    end

    Threads.@threads for ki in eachindex(keys_list)
        key = keys_list[ki]
        bi, bj, bk = key
        blk = grid.blocks[key]
        b_i_lo = bi * B + 1; b_i_hi = min(b_i_lo + B - 1, nx)
        b_j_lo = bj * B + 1; b_j_hi = min(b_j_lo + B - 1, ny)
        b_k_lo = bk * B + 1; b_k_hi = min(b_k_lo + B - 1, nz)
        ii_lo = max(i0, b_i_lo); ii_hi = min(i1, b_i_hi)
        jj_lo = max(j0, b_j_lo); jj_hi = min(j1, b_j_hi)
        kk_lo = max(k0, b_k_lo); kk_hi = min(k1, b_k_hi)

        # Block center sentinel: if the SDF center is far from the surface
        # (further than block diagonal), no voxel in this block can be inside.
        c = Vec3(xs[(ii_lo + ii_hi) ÷ 2],
                 ys[(jj_lo + jj_hi) ÷ 2],
                 zs[(kk_lo + kk_hi) ÷ 2])
        center_d = Float32(sdf_fn(c))
        center_d > block_diag && continue

        @inbounds for k in kk_lo:kk_hi, j in jj_lo:jj_hi, i in ii_lo:ii_hi
            li = i - b_i_lo + 1
            lj = j - b_j_lo + 1
            lk = k - b_k_lo + 1
            sval = blk[li, lj, lk]
            sval >= 0f0 && continue
            p = Vec3(xs[i], ys[j], zs[k])
            val = Float32(sdf_fn(p))
            if val < 0f0
                blk[li, lj, lk] = max(sval, -val)
            end
        end
    end
end

function paint_sdf!(grid::SparseGrid, xs, ys, zs,
                    sdf_fn, bbox_min::Vec3, bbox_max::Vec3)
    nx, ny, nz = grid.dims
    B = grid.block_size
    i0 = max(1, searchsortedfirst(xs, bbox_min[1]))
    i1 = min(nx, searchsortedlast(xs,  bbox_max[1]))
    j0 = max(1, searchsortedfirst(ys, bbox_min[2]))
    j1 = min(ny, searchsortedlast(ys,  bbox_max[2]))
    k0 = max(1, searchsortedfirst(zs, bbox_min[3]))
    k1 = min(nz, searchsortedlast(zs,  bbox_max[3]))
    (i0 > i1 || j0 > j1 || k0 > k1) && return

    bi_lo = (i0 - 1) ÷ B; bi_hi = (i1 - 1) ÷ B
    bj_lo = (j0 - 1) ÷ B; bj_hi = (j1 - 1) ÷ B
    bk_lo = (k0 - 1) ÷ B; bk_hi = (k1 - 1) ÷ B

    dx = length(xs) > 1 ? xs[2] - xs[1] : 1f0
    # 2× safety: matches voxelize narrow-band convention for non-Lipschitz SDFs.
    block_diag = Float32(B) * dx * Float32(sqrt(3.0)) * 2f0

    # Step 1: filter candidate blocks. For each block in bbox, sample sdf at center.
    # If center is further than block_diag from the surface, no voxel can be inside.
    candidates = NTuple{3,Int}[]
    for bk in bk_lo:bk_hi, bj in bj_lo:bj_hi, bi in bi_lo:bi_hi
        b_i_lo = bi * B + 1; b_i_hi = min(b_i_lo + B - 1, nx)
        b_j_lo = bj * B + 1; b_j_hi = min(b_j_lo + B - 1, ny)
        b_k_lo = bk * B + 1; b_k_hi = min(b_k_lo + B - 1, nz)
        ii_lo = max(i0, b_i_lo); ii_hi = min(i1, b_i_hi)
        jj_lo = max(j0, b_j_lo); jj_hi = min(j1, b_j_hi)
        kk_lo = max(k0, b_k_lo); kk_hi = min(k1, b_k_hi)
        c = Vec3(xs[(ii_lo + ii_hi) ÷ 2],
                 ys[(jj_lo + jj_hi) ÷ 2],
                 zs[(kk_lo + kk_hi) ÷ 2])
        Float32(sdf_fn(c)) > block_diag && continue
        push!(candidates, (bi, bj, bk))
    end

    # Step 2: pre-allocate missing blocks single-threaded (Dict not thread-safe).
    for key in candidates
        if !haskey(grid.blocks, key)
            grid.blocks[key] = fill(grid.bg_value, B, B, B)
        end
    end

    # Step 3: parallel inner loops on per-block local arrays.
    Threads.@threads for ki in eachindex(candidates)
        key = candidates[ki]
        bi, bj, bk = key
        blk = grid.blocks[key]
        b_i_lo = bi * B + 1; b_i_hi = min(b_i_lo + B - 1, nx)
        b_j_lo = bj * B + 1; b_j_hi = min(b_j_lo + B - 1, ny)
        b_k_lo = bk * B + 1; b_k_hi = min(b_k_lo + B - 1, nz)
        ii_lo = max(i0, b_i_lo); ii_hi = min(i1, b_i_hi)
        jj_lo = max(j0, b_j_lo); jj_hi = min(j1, b_j_hi)
        kk_lo = max(k0, b_k_lo); kk_hi = min(k1, b_k_hi)
        @inbounds for k in kk_lo:kk_hi, j in jj_lo:jj_hi, i in ii_lo:ii_hi
            p = Vec3(xs[i], ys[j], zs[k])
            val = Float32(sdf_fn(p))
            if val < 0f0
                li = i - b_i_lo + 1
                lj = j - b_j_lo + 1
                lk = k - b_k_lo + 1
                cur = blk[li, lj, lk]
                if val < cur
                    blk[li, lj, lk] = val
                end
            end
        end
    end
end

"""
    carve_path!(grid, xs, ys, zs, paths, profile, r_bound; up, fixed_up, use_gpu)

Efficient path-first carving for **arbitrary cross-section profiles** (figure-8,
ellipse, rect, …).  Use this whenever the channel cross-section is not circular.
For circular channels, prefer `carve_channels!` which is simpler and equally fast.

Iterates over Frames (one Motor per path point) and only touches voxels within
`r_bound` of each frame centre.  O(n_frames × (r_bound/dx)³).

For each frame M:
  - transform voxel to local frame: p_l = motor_to_local(M, p)
  - carve if profile(p_l[1], p_l[2]) < 0

`profile` is any 2D SDF (x,y)->Float32 (e.g. `profile_figure8`, `profile_circle`).
`r_bound` must be an upper bound on the profile radius (used to size the AABB).

`use_gpu=true` (default) dispatches to CUDA when available.
Profile closures must capture only Float32/isbitstype values for GPU use.
"""
function carve_path!(solid_grid::Array{Float32,3}, xs, ys, zs,
                     paths::Vector{Vector{Vec3}}, profile, r_bound::Float32;
                     up::Vec3 = Vec3(0f0, 0f0, 1f0),
                     fixed_up::Bool = false,
                     use_gpu::Bool = true)
    if use_gpu && HAS_CUDA
        _carve_path_cuda!(solid_grid, xs, ys, zs, paths, profile, r_bound;
                          up=up, fixed_up=fixed_up)
        return
    end
    _carve_path_cpu!(solid_grid, xs, ys, zs, paths, profile, r_bound;
                     up=up, fixed_up=fixed_up)
end

function _carve_path_cpu!(solid_grid::Array{Float32,3}, xs, ys, zs,
                           paths::Vector{Vector{Vec3}}, profile, r_bound::Float32;
                           up::Vec3 = Vec3(0f0, 0f0, 1f0),
                           fixed_up::Bool = false)
    nx, ny, nz = size(solid_grid)
    dx = Float32(xs[2] - xs[1])
    dy = Float32(ys[2] - ys[1])
    dz = Float32(zs[2] - zs[1])
    pad_i = ceil(Int, r_bound / dx) + 1
    pad_j = ceil(Int, r_bound / dy) + 1
    pad_k = ceil(Int, r_bound / dz) + 1

    for path in paths
        length(path) < 2 && continue
        ms = pts_to_motors(path; up=up, fixed_up=fixed_up)
        for M in ms
            c = motor_origin(M)
            ci = clamp(round(Int, (c[1] - xs[1]) / dx) + 1, 1, nx)
            cj = clamp(round(Int, (c[2] - ys[1]) / dy) + 1, 1, ny)
            ck = clamp(round(Int, (c[3] - zs[1]) / dz) + 1, 1, nz)
            i0 = max(1, ci - pad_i);  i1 = min(nx, ci + pad_i)
            j0 = max(1, cj - pad_j);  j1 = min(ny, cj + pad_j)
            k0 = max(1, ck - pad_k);  k1 = min(nz, ck + pad_k)
            for kk in k0:k1, jj in j0:j1, ii in i0:i1
                @inbounds solid_grid[ii, jj, kk] >= 0f0 && continue
                p   = Vec3(xs[ii], ys[jj], zs[kk])
                p_l = motor_to_local(M, p)
                val = Float32(profile(p_l[1], p_l[2]))
                if val < 0f0
                    @inbounds solid_grid[ii, jj, kk] = max(solid_grid[ii, jj, kk], -val)
                end
            end
        end
    end
end

"""
    paint_path!(grid, xs, ys, zs, paths, profile, r_bound; fixed_up)

Frame-first SDF painting for **channel-only** grids.  Identical layout to
`carve_path!` but stores `min(grid, profile_val)` — so the channel interior
becomes negative and the exterior stays at its initial positive value.

Initialise `grid` to a large positive constant before calling, then run
marching cubes on the result to extract the channel surface.
O(n_frames × (r_bound/dx)³).
"""
function paint_path!(grid::Array{Float32,3}, xs, ys, zs,
                     paths::Vector{Vector{Vec3}}, profile, r_bound::Float32;
                     up::Vec3 = Vec3(0f0, 0f0, 1f0),
                     fixed_up::Bool = false)
    nx, ny, nz = size(grid)
    dx = Float32(xs[2] - xs[1])
    dy = Float32(ys[2] - ys[1])
    dz = Float32(zs[2] - zs[1])
    pad_i = ceil(Int, r_bound / dx) + 1
    pad_j = ceil(Int, r_bound / dy) + 1
    pad_k = ceil(Int, r_bound / dz) + 1

    for path in paths
        length(path) < 2 && continue
        ms = pts_to_motors(path; up=up, fixed_up=fixed_up)
        for M in ms
            c = motor_origin(M)
            ci = clamp(round(Int, (c[1] - xs[1]) / dx) + 1, 1, nx)
            cj = clamp(round(Int, (c[2] - ys[1]) / dy) + 1, 1, ny)
            ck = clamp(round(Int, (c[3] - zs[1]) / dz) + 1, 1, nz)
            i0 = max(1, ci - pad_i);  i1 = min(nx, ci + pad_i)
            j0 = max(1, cj - pad_j);  j1 = min(ny, cj + pad_j)
            k0 = max(1, ck - pad_k);  k1 = min(nz, ck + pad_k)
            for kk in k0:k1, jj in j0:j1, ii in i0:i1
                p   = Vec3(xs[ii], ys[jj], zs[kk])
                p_l = motor_to_local(M, p)
                val = Float32(profile(p_l[1], p_l[2]))
                @inbounds grid[ii, jj, kk] = min(grid[ii, jj, kk], val)
            end
        end
    end
end

# ─────────────────────────────────────────────────────────────
# CLOSEST-POINT SWEEP  (carve_path_cps! / paint_path_cps! / carve_channels_cps!)
# ─────────────────────────────────────────────────────────────
#
# Chaque voxel n'est évalué qu'au point du chemin le plus proche (Voronoi).
# → septum et parois toujours solides, canaux séparés même quand serrés.

function _cps_tangents(path::Vector{Vec3})
    n = length(path)
    tangs = Vector{Vec3}(undef, n)
    for i in 1:n
        v  = i < n ? path[i+1] - path[i] : path[n] - path[n-1]
        nv = sqrt(v[1]^2 + v[2]^2 + v[3]^2)
        tangs[i] = nv > 1f-10 ? v / nv : Vec3(0f0, 0f0, 1f0)
    end
    tangs
end

@inline function _cps_right(tang::Vec3)
    txy = sqrt(tang[1]^2 + tang[2]^2)
    txy > 1f-6 ? (-tang[2]/txy, tang[1]/txy) : (1f0, 0f0)
end

function _cps_build_dist2!(dist2, xs, ys, zs, paths, r_bound)
    nx, ny, nz = length(xs), length(ys), length(zs)
    dxg = xs[2]-xs[1]; dyg = ys[2]-ys[1]
    r2  = r_bound^2
    n_ix = ceil(Int, r_bound/dxg) + 1
    n_iy = ceil(Int, r_bound/dyg) + 1
    # Parallélise sur les tranches z — chaque thread écrit dans son propre iz
    Threads.@threads for iz in 1:nz
        z = zs[iz]
        for path in paths, p in path
            dz2 = (z - p[3])^2; dz2 > r2 && continue
            iy0 = clamp(searchsortedfirst(ys, p[2]), 1, ny)
            for iy in max(1,iy0-n_iy):min(ny,iy0+n_iy)
                dy2 = dz2+(ys[iy]-p[2])^2; dy2 > r2 && continue
                ix0 = clamp(searchsortedfirst(xs, p[1]), 1, nx)
                for ix in max(1,ix0-n_ix):min(nx,ix0+n_ix)
                    d2 = dy2+(xs[ix]-p[1])^2
                    d2 < dist2[ix,iy,iz] && (dist2[ix,iy,iz] = d2)
                end
            end
        end
    end
end

function _cps_apply!(grid, dist2, xs, ys, zs, paths, profile, r_bound;
                     fixed_up::Bool=true, mode::Symbol=:carve,
                     wall_t::Float32=0f0, r_inner::Float32=0f0,
                     clip_sdf=nothing, clip_margin::Float32=0f0)
    nx, ny, nz = length(xs), length(ys), length(zs)
    dxg = xs[2]-xs[1]; dyg = ys[2]-ys[1]; dzg = zs[2]-zs[1]
    r2  = r_bound^2
    tol = (max(dxg, dyg, dzg))^2
    n_ix = ceil(Int, r_bound/dxg) + 1
    n_iy = ceil(Int, r_bound/dyg) + 1
    r_outer2 = wall_t > 0f0 ? (r_inner + wall_t)^2 : 0f0

    # Précalcul des tangentes / rights / ups (hors de la boucle parallèle)
    path_data = map(paths) do path
        tangs   = _cps_tangents(path)
        rights  = [_cps_right(t) for t in tangs]
        is_vert = [sqrt(tangs[i][1]^2 + tangs[i][2]^2) <= 1f-6 for i in eachindex(tangs)]
        for i in lastindex(rights)-1:-1:firstindex(rights); is_vert[i] && (rights[i] = rights[i+1]); end
        for i in firstindex(rights)+1:lastindex(rights);    is_vert[i] && (rights[i] = rights[i-1]); end
        # up_local = right × tang  (section circulaire correcte pour tangentes non-verticales)
        ups = map(eachindex(tangs)) do i
            t = tangs[i]; rx, ry = rights[i]
            txy = sqrt(t[1]^2 + t[2]^2)
            txy > 1f-6 ? (t[1]*t[3]/txy, t[2]*t[3]/txy, -txy) : (-ry, rx, 0f0)
        end
        (path, rights, is_vert, ups)
    end

    # Parallélise sur les tranches z — chaque thread écrit dans son propre iz
    Threads.@threads for iz in 1:nz
        z = zs[iz]
        for (path, rights, is_vert, ups) in path_data
            for (pj, p) in enumerate(path)
                dz = z - p[3]; dz2 = dz*dz; dz2 > r2 && continue
                rx, ry = rights[pj]
                vert   = is_vert[pj]
                upx, upy, upz = ups[pj]
                iy0 = clamp(searchsortedfirst(ys, p[2]), 1, ny)
                for iy in max(1,iy0-n_iy):min(ny,iy0+n_iy)
                    dy = ys[iy]-p[2]; dy2 = dz2+dy*dy; dy2 > r2 && continue
                    ix0 = clamp(searchsortedfirst(xs, p[1]), 1, nx)
                    for ix in max(1,ix0-n_ix):min(nx,ix0+n_ix)
                        dx = xs[ix]-p[1]
                        d2 = dy2+dx*dx
                        d2 > dist2[ix,iy,iz] + tol && continue
                        u = dx*rx + dy*ry
                        v = if !fixed_up
                            dx*upx + dy*upy + dz*upz   # vraie direction up locale (right × tang)
                        elseif vert
                            -dx*ry + dy*rx
                        else
                            dz
                        end
                        sv = profile(u, v)
                        if clip_sdf !== nothing
                            sv = max(sv, clip_sdf(Vec3(xs[ix], ys[iy], zs[iz])) + clip_margin)
                        end
                        if mode === :carve
                            grid[ix,iy,iz] = max(grid[ix,iy,iz], -sv)
                            # Zone paroi : forcer solide entre r_inner et r_outer
                            if wall_t > 0f0 && d2 > r_inner^2 && d2 < r_outer2
                                d = sqrt(d2)
                                grid[ix,iy,iz] = min(grid[ix,iy,iz], d - (r_inner + wall_t))
                            end
                        elseif mode === :paint
                            grid[ix,iy,iz] = min(grid[ix,iy,iz], sv)
                        end
                    end
                end
            end
        end
    end
end

"""
    carve_path_cps!(grid, xs, ys, zs, paths, profile, r_bound; fixed_up=true)

Creuse le profil dans `grid` (solid SDF, négatif à l'intérieur) via partition de
Voronoi : chaque voxel n'est évalué qu'au point du chemin le plus proche.
→ septum et parois extérieures toujours solides, canaux séparés même quand serrés.
"""
function carve_path_cps!(grid, xs, ys, zs, paths, profile, r_bound;
                          fixed_up::Bool=true, use_gpu::Bool=true)
    if use_gpu && HAS_CUDA
        _cps_cuda!(grid, nothing, xs, ys, zs, paths, profile, Float32(r_bound);
                   fixed_up, mode_solid=:carve)
        return
    end
    dist2 = fill(Inf32, length(xs), length(ys), length(zs))
    _cps_build_dist2!(dist2, xs, ys, zs, paths, Float32(r_bound))
    _cps_apply!(grid, dist2, xs, ys, zs, paths, profile, Float32(r_bound);
                fixed_up, mode=:carve)
end

"""
    paint_path_cps!(grid, xs, ys, zs, paths, profile, r_bound; fixed_up=true)

Peint les canaux dans `grid` initialisé à grande valeur positive (grille canaux seuls).
Septum et parois restent positifs → invisibles à l'isosurface iso=0.
"""
function paint_path_cps!(grid, xs, ys, zs, paths, profile, r_bound;
                          fixed_up::Bool=true, use_gpu::Bool=true)
    if use_gpu && HAS_CUDA
        _cps_cuda!(grid, nothing, xs, ys, zs, paths, profile, Float32(r_bound);
                   fixed_up, mode_solid=:paint)
        return
    end
    dist2 = fill(Inf32, length(xs), length(ys), length(zs))
    _cps_build_dist2!(dist2, xs, ys, zs, paths, Float32(r_bound))
    _cps_apply!(grid, dist2, xs, ys, zs, paths, profile, Float32(r_bound);
                fixed_up, mode=:paint)
end

"""
    carve_channels_cps!(solid_grid, ch_grid, xs, ys, zs, paths, r_mm)

Version Voronoi de `carve_channels!` pour canaux circulaires.
Garantit la séparation entre canaux adjacents même quand leur espacement < 2r.
Met à jour les deux grilles :
- `solid_grid` : canaux creusés (SDF solid)
- `ch_grid`    : canaux peints (initialisé à grande valeur positive)
"""
function carve_channels_cps!(solid_grid, ch_grid, xs, ys, zs,
                              paths::Vector{Vector{Vec3}}, r_mm::Real;
                              wall_t::Real=0f0, use_gpu::Bool=true,
                              clip_sdf=nothing, clip_margin::Float32=0.3f0)
    r      = Float32(r_mm)
    wt     = Float32(wall_t)
    rb     = (r + wt) * 1.05f0
    prof   = profile_circle(r)
    if use_gpu && HAS_CUDA
        _cps_cuda!(solid_grid, ch_grid, xs, ys, zs, paths, prof, rb;
                   fixed_up=false, mode_solid=:carve)
        return
    end
    dist2 = fill(Inf32, length(xs), length(ys), length(zs))
    _cps_build_dist2!(dist2, xs, ys, zs, paths, rb)
    _cps_apply!(solid_grid, dist2, xs, ys, zs, paths, prof, rb;
                fixed_up=false, mode=:carve, wall_t=wt, r_inner=r,
                clip_sdf=clip_sdf, clip_margin=clip_margin)
    _cps_apply!(ch_grid,    dist2, xs, ys, zs, paths, prof, rb;
                fixed_up=false, mode=:paint,
                clip_sdf=clip_sdf, clip_margin=clip_margin)

    # Post-process: separation entre canaux adjacents
    # Pour chaque voxel, compter combien de canaux distincts sont à portée (< r + wall_t).
    # Si 2+, restaurer le solide → mur garanti entre canaux.
    if wt > 0f0
        nx, ny, nz = length(xs), length(ys), length(zs)
        r_sep  = r + wt
        r_sep2 = r_sep^2
        dxg = xs[2] - xs[1]; dyg = ys[2] - ys[1]
        n_ix = ceil(Int, r_sep / dxg) + 1
        n_iy = ceil(Int, r_sep / dyg) + 1
        # Compteur de canaux distincts proches par voxel
        count = zeros(UInt8, nx, ny, nz)
        tmp   = falses(nx, ny, nz)
        for path in paths
            fill!(tmp, false)
            for p in path
                iz0 = max(1,  searchsortedfirst(zs, p[3] - r_sep))
                iz1 = min(nz, searchsortedlast(zs,  p[3] + r_sep))
                for iz in iz0:iz1
                    dz2 = (zs[iz] - p[3])^2
                    iy0 = max(1,  clamp(searchsortedfirst(ys, p[2]) - n_iy, 1, ny))
                    iy1 = min(ny, clamp(searchsortedfirst(ys, p[2]) + n_iy, 1, ny))
                    for iy in iy0:iy1
                        dy2 = dz2 + (ys[iy] - p[2])^2; dy2 > r_sep2 && continue
                        ix0 = max(1,  clamp(searchsortedfirst(xs, p[1]) - n_ix, 1, nx))
                        ix1 = min(nx, clamp(searchsortedfirst(xs, p[1]) + n_ix, 1, nx))
                        for ix in ix0:ix1
                            d2 = dy2 + (xs[ix] - p[1])^2
                            d2 < r_sep2 && (tmp[ix, iy, iz] = true)
                        end
                    end
                end
            end
            for i in eachindex(count)
                tmp[i] && (count[i] += 0x01)
            end
        end
        # Restaurer le solide là où 2+ canaux sont proches
        n_restored = 0
        for i in eachindex(ch_grid)
            if ch_grid[i] < 0f0 && count[i] >= 0x02
                solid_grid[i] = min(solid_grid[i], -ch_grid[i])
                ch_grid[i] = 1f0
                n_restored += 1
            end
        end
        n_restored > 0 && println("CPS wall_t: $(n_restored) voxels restored to solid")
    end

    # clip_sdf is now applied inline in _cps_apply! (same as _carve_motor!)
end

"""
    carve_channels_cps!(solid_grid, ch_grid, xs, ys, zs, paths, half_width_mm, half_height_mm;
                        corner_r_mm=nothing, wall_t=0, use_gpu=true)

Version rectangulaire à coins arrondis de `carve_channels_cps!`.
- `half_width_mm`  : demi-largeur circonférentielle [mm]
- `half_height_mm` : demi-hauteur radiale [mm]
- `corner_r_mm`    : rayon de coin (défaut = min(hw, hh) / 4)
"""
function carve_channels_cps!(solid_grid, ch_grid, xs, ys, zs,
                              paths::Vector{Vector{Vec3}},
                              half_width_mm::Real, half_height_mm::Real;
                              corner_r_mm=nothing, wall_t::Real=0f0, use_gpu::Bool=true)
    hw  = Float32(half_width_mm)
    hh  = Float32(half_height_mm)
    rc  = corner_r_mm !== nothing ? Float32(corner_r_mm) : min(hw, hh) * 0.25f0
    wt  = Float32(wall_t)
    rb  = sqrt(hw^2 + hh^2) * 1.05f0   # bounding radius for Voronoi dist2
    prof = profile_rounded_rect(hw, hh, rc)
    if use_gpu && HAS_CUDA
        _cps_cuda!(solid_grid, ch_grid, xs, ys, zs, paths, prof, rb;
                   fixed_up=false, mode_solid=:carve)
        return
    end
    dist2 = fill(Inf32, length(xs), length(ys), length(zs))
    _cps_build_dist2!(dist2, xs, ys, zs, paths, rb)
    _cps_apply!(solid_grid, dist2, xs, ys, zs, paths, prof, rb;
                fixed_up=false, mode=:carve, wall_t=wt, r_inner=max(hw, hh))
    _cps_apply!(ch_grid,    dist2, xs, ys, zs, paths, prof, rb;
                fixed_up=false, mode=:paint)
end

"""
    port_connectors(ports, solid_sdf, r_mm; step=nothing, max_steps=60)

For each port (a point inside the solid), march along ∇solid_sdf until outside,
returning a Vector of 2-point paths [[port, surface_exit], ...].

These paths can be passed directly to `carve_channels!` to open through-holes
in the solid wall at each cooling channel entry/exit.
"""
function port_connectors(ports::Vector{Vec3}, solid_sdf,
                         r_mm::Float32;
                         step::Union{Float32,Nothing} = nothing,
                         max_steps::Int = 60)
    eps_fd = max(r_mm * 0.3f0, 0.1f0)   # finite-difference step for gradient
    ds     = something(step, r_mm * 0.5f0)

    connectors = Vector{Vec3}[]
    for p0 in ports
        solid_sdf(p0) >= 0f0 && continue   # already outside — no connector needed
        pos = p0
        path = [p0]
        for _ in 1:max_steps
            # Central-difference gradient of solid_sdf
            gx = solid_sdf(pos + Vec3(eps_fd, 0f0, 0f0)) - solid_sdf(pos - Vec3(eps_fd, 0f0, 0f0))
            gy = solid_sdf(pos + Vec3(0f0, eps_fd, 0f0)) - solid_sdf(pos - Vec3(0f0, eps_fd, 0f0))
            gz = solid_sdf(pos + Vec3(0f0, 0f0, eps_fd)) - solid_sdf(pos - Vec3(0f0, 0f0, eps_fd))
            gn = sqrt(gx*gx + gy*gy + gz*gz)
            gn < 1f-8 && break
            pos = pos + Vec3(gx, gy, gz) * (ds / gn)
            push!(path, pos)
            solid_sdf(pos) >= -r_mm * 0.5f0 && break   # close enough to surface
        end
        length(path) >= 2 && push!(connectors, path)
    end
    return connectors
end

"""
    carve_channels!(solid_grid, ch_grid, xs, ys, zs, paths, r_mm)

Efficient path-first carving for **circular channels**.  Use this for round tubes.
For non-circular profiles (figure-8, ellipse, …), use `carve_path!` instead.

For each path segment (capsule), iterates only over voxels in its local bounding box.
O(n_segments × (r_mm/dx)³).  Updates both grids in-place:
- `solid_grid[i,j,k] = max(val, r_mm - dist)` → carves the channel from the solid.
- `ch_grid[i,j,k]    = min(val, dist - r_mm)` → builds the channel tube (negative inside).

Initialize `ch_grid` to +1f0 before calling.
"""
function carve_channels!(solid_grid::Array{Float32,3},
                         ch_grid::Array{Float32,3},
                         xs, ys, zs,
                         paths::Vector{Vector{Vec3}},
                         r_mm::Float32)
    nx, ny, nz = size(solid_grid)
    for path in paths
        for seg in 1:(length(path) - 1)
            a   = path[seg]
            b   = path[seg + 1]
            ab  = b - a
            ab2 = dot(ab, ab)

            lo = Vec3(min(a[1], b[1]) - r_mm, min(a[2], b[2]) - r_mm, min(a[3], b[3]) - r_mm)
            hi = Vec3(max(a[1], b[1]) + r_mm, max(a[2], b[2]) + r_mm, max(a[3], b[3]) + r_mm)

            i0 = max(1, searchsortedfirst(xs, lo[1]))
            i1 = min(nx, searchsortedlast(xs, hi[1]))
            j0 = max(1, searchsortedfirst(ys, lo[2]))
            j1 = min(ny, searchsortedlast(ys, hi[2]))
            k0 = max(1, searchsortedfirst(zs, lo[3]))
            k1 = min(nz, searchsortedlast(zs, hi[3]))

            for k in k0:k1, j in j0:j1, i in i0:i1
                p    = Vec3(xs[i], ys[j], zs[k])
                t    = ab2 > 1f-12 ? clamp(dot(p - a, ab) / ab2, 0f0, 1f0) : 0f0
                dist = norm(p - a - t * ab)
                if dist < r_mm
                    sval = @inbounds solid_grid[i, j, k]
                    sval >= 0f0 && continue   # already void — don't carve outside solid
                    @inbounds solid_grid[i, j, k] = max(sval, r_mm - dist)
                    @inbounds ch_grid[i, j, k]    = min(ch_grid[i, j, k], dist - r_mm)
                end
            end
        end
    end
end

"""
    carve_channels!(solid_grid, ch_grid, xs, ys, zs, paths, hw, hh)

Rectangular cross-section variant: half-width `hw` (radial) and half-height `hh` (axial/Z).
Local frame: tangent along segment, "up" = Z-projected into cross-section plane,
"right" = cross(tangent, up).  Box test in (right, up) coordinates.
"""
function carve_channels!(solid_grid::Array{Float32,3},
                         ch_grid::Array{Float32,3},
                         xs, ys, zs,
                         paths::Vector{Vector{Vec3}},
                         hw::Float32, hh::Float32)
    nx, ny, nz = size(solid_grid)
    r_bound = sqrt(hw^2 + hh^2)  # bounding radius for AABB
    z_up = Vec3(0f0, 0f0, 1f0)
    for path in paths
        for seg in 1:(length(path) - 1)
            a   = path[seg]
            b   = path[seg + 1]
            ab  = b - a
            ab2 = dot(ab, ab)
            ab2 < 1f-12 && continue
            tang = ab / sqrt(ab2)

            # local frame: right (radial), up (axial)
            up_raw = z_up - dot(z_up, tang) * tang
            up_n   = norm(up_raw)
            up     = up_n > 1f-6 ? up_raw / up_n : Vec3(1f0, 0f0, 0f0)
            right  = Vec3(tang[2]*up[3] - tang[3]*up[2],
                          tang[3]*up[1] - tang[1]*up[3],
                          tang[1]*up[2] - tang[2]*up[1])

            lo = Vec3(min(a[1], b[1]) - r_bound, min(a[2], b[2]) - r_bound, min(a[3], b[3]) - r_bound)
            hi = Vec3(max(a[1], b[1]) + r_bound, max(a[2], b[2]) + r_bound, max(a[3], b[3]) + r_bound)

            i0 = max(1, searchsortedfirst(xs, lo[1]))
            i1 = min(nx, searchsortedlast(xs, hi[1]))
            j0 = max(1, searchsortedfirst(ys, lo[2]))
            j1 = min(ny, searchsortedlast(ys, hi[2]))
            k0 = max(1, searchsortedfirst(zs, lo[3]))
            k1 = min(nz, searchsortedlast(zs, hi[3]))

            for k in k0:k1, j in j0:j1, i in i0:i1
                p  = Vec3(xs[i], ys[j], zs[k])
                t  = clamp(dot(p - a, ab) / ab2, 0f0, 1f0)
                q  = p - a - t * ab          # vector from nearest point on segment
                qr = abs(dot(q, right))       # distance in "width" direction
                qu = abs(dot(q, up))          # distance in "height" direction
                if qr < hw && qu < hh
                    # signed distance to box boundary (negative inside)
                    d_box = max(qr - hw, qu - hh)
                    sval  = @inbounds solid_grid[i, j, k]
                    sval >= 0f0 && continue
                    @inbounds solid_grid[i, j, k] = max(sval, -d_box)
                    @inbounds ch_grid[i, j, k]    = min(ch_grid[i, j, k], d_box)
                end
            end
        end
    end
end

# ── Sparse variants ───────────────────────────────────────────────────────────
# Per-segment AABB → block-batched. carve only touches existing blocks; ch_grid
# auto-allocates blocks where channels appear.

function carve_channels!(solid_grid::SparseGrid, ch_grid::SparseGrid,
                         xs, ys, zs, paths::Vector{Vector{Vec3}}, r_mm::Float32)
    nx, ny, nz = solid_grid.dims
    B = solid_grid.block_size
    for path in paths
        for seg in 1:(length(path) - 1)
            a = path[seg]; b = path[seg + 1]
            ab = b - a; ab2 = dot(ab, ab)

            lo = Vec3(min(a[1], b[1]) - r_mm, min(a[2], b[2]) - r_mm, min(a[3], b[3]) - r_mm)
            hi = Vec3(max(a[1], b[1]) + r_mm, max(a[2], b[2]) + r_mm, max(a[3], b[3]) + r_mm)
            i0 = max(1, searchsortedfirst(xs, lo[1])); i1 = min(nx, searchsortedlast(xs, hi[1]))
            j0 = max(1, searchsortedfirst(ys, lo[2])); j1 = min(ny, searchsortedlast(ys, hi[2]))
            k0 = max(1, searchsortedfirst(zs, lo[3])); k1 = min(nz, searchsortedlast(zs, hi[3]))
            (i0 > i1 || j0 > j1 || k0 > k1) && continue

            for k in k0:k1, j in j0:j1, i in i0:i1
                p = Vec3(xs[i], ys[j], zs[k])
                t = ab2 > 1f-12 ? clamp(dot(p - a, ab) / ab2, 0f0, 1f0) : 0f0
                dist = norm(p - a - t * ab)
                if dist < r_mm
                    sval = solid_grid[i, j, k]
                    sval >= 0f0 && continue
                    solid_grid[i, j, k] = max(sval, r_mm - dist)
                    ch_grid[i, j, k]    = min(ch_grid[i, j, k], dist - r_mm)
                end
            end
        end
    end
end

function carve_channels!(solid_grid::SparseGrid, ch_grid::SparseGrid,
                         xs, ys, zs, paths::Vector{Vector{Vec3}},
                         hw::Float32, hh::Float32)
    nx, ny, nz = solid_grid.dims
    r_bound = sqrt(hw^2 + hh^2)
    z_up = Vec3(0f0, 0f0, 1f0)
    for path in paths
        for seg in 1:(length(path) - 1)
            a = path[seg]; b = path[seg + 1]
            ab = b - a; ab2 = dot(ab, ab)
            ab2 < 1f-12 && continue
            tang = ab / sqrt(ab2)
            up_raw = z_up - dot(z_up, tang) * tang
            up_n = norm(up_raw)
            up    = up_n > 1f-6 ? up_raw / up_n : Vec3(1f0, 0f0, 0f0)
            right = Vec3(tang[2]*up[3] - tang[3]*up[2],
                         tang[3]*up[1] - tang[1]*up[3],
                         tang[1]*up[2] - tang[2]*up[1])

            lo = Vec3(min(a[1], b[1]) - r_bound, min(a[2], b[2]) - r_bound, min(a[3], b[3]) - r_bound)
            hi = Vec3(max(a[1], b[1]) + r_bound, max(a[2], b[2]) + r_bound, max(a[3], b[3]) + r_bound)
            i0 = max(1, searchsortedfirst(xs, lo[1])); i1 = min(nx, searchsortedlast(xs, hi[1]))
            j0 = max(1, searchsortedfirst(ys, lo[2])); j1 = min(ny, searchsortedlast(ys, hi[2]))
            k0 = max(1, searchsortedfirst(zs, lo[3])); k1 = min(nz, searchsortedlast(zs, hi[3]))
            (i0 > i1 || j0 > j1 || k0 > k1) && continue

            for k in k0:k1, j in j0:j1, i in i0:i1
                p  = Vec3(xs[i], ys[j], zs[k])
                t  = clamp(dot(p - a, ab) / ab2, 0f0, 1f0)
                q  = p - a - t * ab
                qr = abs(dot(q, right))
                qu = abs(dot(q, up))
                if qr < hw && qu < hh
                    d_box = max(qr - hw, qu - hh)
                    sval  = solid_grid[i, j, k]
                    sval >= 0f0 && continue
                    solid_grid[i, j, k] = max(sval, -d_box)
                    ch_grid[i, j, k]    = min(ch_grid[i, j, k], d_box)
                end
            end
        end
    end
end

"""
    carve_sdf_local!(solid_grid, ch_grid, xs, ys, zs, paths, profile_fn, r_bound; up, fixed_up, tapered)

Per-motor local-bbox carving with arbitrary cross-section profile.
O(n_motors × (r_bound/dx)³) — efficient for sparse paths in large grids.

- `profile_fn(x, y) -> Float32`           if `tapered=false` (default)
- `profile_fn(z::Float64) -> (x,y)->Float32` if `tapered=true`
- `r_bound` : bounding radius of profile (use sqrt(a²+b²) for rounded rect with half-extents a,b).
"""
function carve_sdf_local!(solid_grid::Array{Float32,3}, ch_grid::Array{Float32,3},
                           xs, ys, zs,
                           paths::Vector{Vector{Vec3}},
                           profile_fn,
                           r_bound::Float32;
                           up::Vec3=Vec3(0f0,0f0,1f0),
                           fixed_up::Bool=true,
                           tapered::Bool=false,
                           clip_sdf=nothing,
                           clip_margin::Float32=0.3f0)
    valid = filter(path -> length(path) >= 2, paths)
    frames = [pts_to_motors(p; up=up, fixed_up=fixed_up) for p in valid]
    carve_sdf_local!(solid_grid, ch_grid, xs, ys, zs, frames, profile_fn, r_bound; tapered, clip_sdf, clip_margin)
end

# Vector{Vector{Motor}} — single implementation, all orientation pre-built.
function carve_sdf_local!(solid_grid::Array{Float32,3}, ch_grid::Array{Float32,3},
                           xs, ys, zs,
                           frames::Vector{Vector{Motor}},
                           profile_fn,
                           r_bound::Float32;
                           tapered::Bool=false,
                           clip_sdf=nothing,
                           clip_margin::Float32=0.3f0)
    nx, ny, nz = size(solid_grid)
    for fr in frames
        for M in fr
            prof = tapered ? profile_fn(Float64(motor_origin(M)[3])) : profile_fn
            _carve_motor!(solid_grid, ch_grid, xs, ys, zs, M, prof, r_bound, nx, ny, nz, clip_sdf, clip_margin)
        end
    end
end

@inline function _carve_motor!(solid_grid, ch_grid, xs, ys, zs,
                                M::Motor, profile_fn, r_bound::Float32,
                                nx::Int, ny::Int, nz::Int, clip_sdf, clip_margin::Float32)
    origin = motor_origin(M)
    i0 = max(1, searchsortedfirst(xs, origin[1] - r_bound))
    i1 = min(nx, searchsortedlast(xs,  origin[1] + r_bound))
    j0 = max(1, searchsortedfirst(ys, origin[2] - r_bound))
    j1 = min(ny, searchsortedlast(ys,  origin[2] + r_bound))
    k0 = max(1, searchsortedfirst(zs, origin[3] - r_bound))
    k1 = min(nz, searchsortedlast(zs,  origin[3] + r_bound))
    for k in k0:k1, j in j0:j1, i in i0:i1
        p   = Vec3(xs[i], ys[j], zs[k])
        lp  = motor_to_local(M, p)
        val = profile_fn(lp[1], lp[2])
        if clip_sdf !== nothing
            val = max(val, clip_sdf(p) + clip_margin)
        end
        if val < 0f0
            sval = @inbounds solid_grid[i, j, k]
            sval >= 0f0 && continue
            @inbounds solid_grid[i, j, k] = max(sval, -val)
            @inbounds ch_grid[i, j, k]    = min(ch_grid[i, j, k], val)
        end
    end
end

"""
    recompute_sdf!(grid, res)

Recompute a proper signed distance field from the binary solid/void state of
`grid` after carvings, using multi-source BFS from all surface voxels.

After `carve_channels!` / `carve_sdf!`, voxels outside carved regions don't
reflect proximity to new cavity surfaces.  This restores a consistent SDF so
downstream steps (infill eligibility, manifold bisection) work correctly.
"""
function recompute_sdf!(grid::Array{Float32,3}, res::Float32)
    nx, ny, nz = size(grid)

    dist  = fill(-1f0, nx, ny, nz)
    queue = Tuple{Int,Int,Int}[]

    # Seed: voxels adjacent to a solid/void sign change
    for k in 1:nz, j in 1:ny, i in 1:nx
        solid = @inbounds grid[i,j,k] < 0f0
        for (di,dj,dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
            ii, jj, kk = i+di, j+dj, k+dk
            (ii<1||ii>nx||jj<1||jj>ny||kk<1||kk>nz) && continue
            if (@inbounds grid[ii,jj,kk] < 0f0) != solid
                @inbounds dist[i,j,k] = 0f0
                push!(queue, (i, j, k))
                break
            end
        end
    end

    # BFS propagation
    idx = 1
    while idx <= length(queue)
        i, j, k = queue[idx]; idx += 1
        d = @inbounds dist[i,j,k]
        for (di,dj,dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
            ii, jj, kk = i+di, j+dj, k+dk
            (ii<1||ii>nx||jj<1||jj>ny||kk<1||kk>nz) && continue
            @inbounds dist[ii,jj,kk] >= 0f0 && continue
            @inbounds dist[ii,jj,kk] = d + res
            push!(queue, (ii, jj, kk))
        end
    end

    # Write back signed distances
    for k in 1:nz, j in 1:ny, i in 1:nx
        d = max(@inbounds(dist[i,j,k]), 0f0)
        @inbounds grid[i,j,k] = @inbounds(grid[i,j,k]) < 0f0 ? -d : d
    end
    println("recompute_sdf! done")
end

# ─────────────────────────────────────────────────────────────
# BACKENDS
# ─────────────────────────────────────────────────────────────

function _voxelize_cpu(scene_fn, xs, ys, zs, nx, ny, nz)
    resolution = length(xs) > 1 ? xs[2] - xs[1] : 1f0

    # ── Narrow-band double-pass ────────────────────────────────────────────────
    # Pass 1 : coarse grid (stride F) → mark F³ blocks near the surface.
    # Pass 2 : fine evaluation only for marked voxels.
    # Sentinel for inactive voxels = coarse SDF value (correct sign, large |d|;
    # Marching Cubes ignores same-sign blocks far from zero).
    #
    # Safety band = 2 × block diagonal to handle non-Lipschitz-1 SDFs
    # (sdf_smooth_union, sdf_pipe).  Reduce F to 2 for very thin features.
    F    = 4
    band = Float32(F) * resolution * Float32(sqrt(3.0)) * 2f0

    grid   = Array{Float32}(undef, nx, ny, nz)
    active = falses(nx, ny, nz)

    # ── Pass 1: coarse ─────────────────────────────────────────────────────────
    Threads.@threads for k in 1:F:nz
        for j in 1:F:ny, i in 1:F:nx
            d  = scene_fn(Vec3(xs[i], ys[j], zs[k]))
            i1 = min(i + F - 1, nx)
            j1 = min(j + F - 1, ny)
            k1 = min(k + F - 1, nz)
            if abs(d) <= band
                for kk in k:k1, jj in j:j1, ii in i:i1
                    @inbounds active[ii, jj, kk] = true
                end
            else
                for kk in k:k1, jj in j:j1, ii in i:i1
                    @inbounds grid[ii, jj, kk] = d   # sentinel
                end
            end
        end
    end

    # ── Pass 2: fine (active voxels only) ─────────────────────────────────────
    Threads.@threads for k in 1:nz
        for j in 1:ny, i in 1:nx
            @inbounds active[i, j, k] || continue
            @inbounds grid[i, j, k] = scene_fn(Vec3(xs[i], ys[j], zs[k]))
        end
    end

    pct = round(100.0 * count(active) / (nx * ny * nz), digits=1)
    println("Narrow-band    : $(pct)% of voxels evaluated (coarse ×$(F))")
    return grid, xs, ys, zs
end

# ─────────────────────────────────────────────────────────────
# Sparse CPU voxelization (block-allocated, VDB-style)
# ─────────────────────────────────────────────────────────────
function _voxelize_cpu_sparse(scene_fn, xs, ys, zs, nx, ny, nz)
    resolution = length(xs) > 1 ? xs[2] - xs[1] : 1f0
    F    = 4
    band = Float32(F) * resolution * Float32(sqrt(3.0)) * 2f0

    # ── Pass 1 (coarse): sample at stride F, mark "active" blocks ────────────
    # Background value per coarse block (used when no fine pass needed).
    # We compact this into the SparseGrid's bg_value via the sign convention:
    # the SDF far from the surface has |d| > band; we just need ONE sentinel
    # for "outside surface" and one for "inside" — Marching Cubes only cares
    # about same-sign-or-not for far-from-surface cells. Use the per-block
    # sample value directly by allocating a "bg map" coarse grid.
    cnx = cld(nx, F); cny = cld(ny, F); cnz = cld(nz, F)
    coarse_d   = Array{Float32}(undef, cnx, cny, cnz)   # per-block coarse SDF
    coarse_act = falses(cnx, cny, cnz)                  # active flag

    Threads.@threads for ck in 1:cnz
        for cj in 1:cny, ci in 1:cnx
            i = (ci - 1) * F + 1
            j = (cj - 1) * F + 1
            k = (ck - 1) * F + 1
            d = scene_fn(Vec3(xs[i], ys[j], zs[k]))
            @inbounds coarse_d[ci, cj, ck] = d
            if abs(d) <= band
                @inbounds coarse_act[ci, cj, ck] = true
            end
        end
    end

    # ── Build sparse grid: allocate chunks B³ where any coarse cell is active.
    # We use block_size B = SPARSE_BLOCK_SIZE (16). Each B-block covers ⌈B/F⌉²
    # coarse cells.  Initialize each newly allocated block from coarse_d so
    # marching cubes sees consistent values at chunk boundaries.
    B   = SPARSE_BLOCK_SIZE
    g   = SparseGrid((nx, ny, nz), xs, ys, zs; bg_value=0f0, block_size=B)
    nbx = cld(nx, B); nby = cld(ny, B); nbz = cld(nz, B)

    # A B-block is active if it covers at least one active coarse cell.
    # B-block (bi,bj,bk) covers fine voxels i∈[bi*B+1, (bi+1)*B], i.e.
    # coarse cells ⌈(bi*B+1)/F⌉ .. ⌈((bi+1)*B)/F⌉ — but since B is multiple
    # of F (16 / 4 = 4), it's exactly 4 coarse cells per B-side.
    cF = B ÷ F   # coarse cells per B side (= 4 with B=16, F=4)

    for bk in 0:nbz-1, bj in 0:nby-1, bi in 0:nbx-1
        # Check if any coarse cell within this B-block is active
        ci0 = bi * cF + 1; ci1 = min(ci0 + cF - 1, cnx)
        cj0 = bj * cF + 1; cj1 = min(cj0 + cF - 1, cny)
        ck0 = bk * cF + 1; ck1 = min(ck0 + cF - 1, cnz)

        any_active = false
        @inbounds for ck in ck0:ck1, cj in cj0:cj1, ci in ci0:ci1
            if coarse_act[ci, cj, ck]
                any_active = true; break
            end
        end

        if any_active
            # Allocate block, will be filled during fine pass below
            g.blocks[(bi, bj, bk)] = Array{Float32}(undef, B, B, B)
            # Initialize with coarse SDF values (one per cF×cF×cF sub-region)
            blk = g.blocks[(bi, bj, bk)]
            @inbounds for lk in 1:B, lj in 1:B, li in 1:B
                # Map local index to coarse cell index
                ci = clamp((bi * B + li - 1) ÷ F + 1, 1, cnx)
                cj = clamp((bj * B + lj - 1) ÷ F + 1, 1, cny)
                ck = clamp((bk * B + lk - 1) ÷ F + 1, 1, cnz)
                blk[li, lj, lk] = coarse_d[ci, cj, ck]
            end
        else
            # Non-allocated block — record sign-correct bg so neighbour MC
            # reads return a value consistent with the coarse SDF (far from
            # surface, all voxels in the block share one sign).
            @inbounds g.bg_blocks[(bi, bj, bk)] = coarse_d[ci0, cj0, ck0]
        end
    end

    # ── Pass 2 (fine): evaluate scene_fn at every voxel in active blocks ─────
    block_keys = collect(keys(g.blocks))
    Threads.@threads for kk in eachindex(block_keys)
        key = block_keys[kk]
        bi, bj, bk = key
        blk = g.blocks[key]
        i_lo = bi * B + 1; i_hi = min(i_lo + B - 1, nx)
        j_lo = bj * B + 1; j_hi = min(j_lo + B - 1, ny)
        k_lo = bk * B + 1; k_hi = min(k_lo + B - 1, nz)
        # Only refine cells flagged as active in the coarse pass.
        for k in k_lo:k_hi, j in j_lo:j_hi, i in i_lo:i_hi
            ci = (i - 1) ÷ F + 1
            cj = (j - 1) ÷ F + 1
            ck_ = (k - 1) ÷ F + 1
            @inbounds if coarse_act[ci, cj, ck_]
                d = scene_fn(Vec3(xs[i], ys[j], zs[k]))
                li = i - i_lo + 1
                lj = j - j_lo + 1
                lk = k - k_lo + 1
                @inbounds blk[li, lj, lk] = d
            end
        end
    end

    n_total = nbx * nby * nbz
    occ_pct = round(100 * n_active(g) / n_total, digits=1)
    mb = memory_bytes(g) / 1024^2
    dense_mb = (nx * ny * nz * sizeof(Float32)) / 1024^2
    println("Sparse blocks  : $(n_active(g))/$(n_total) ($(occ_pct)%)  $(round(mb, digits=1)) MB (dense=$(round(dense_mb, digits=1)) MB)")
    return g, xs, ys, zs
end

if HAS_CUDA
    @eval begin
        function _voxelize_cuda(scene_fn, xs, ys, zs, nx, ny, nz)
            F    = Int32(4)
            resolution = length(xs) > 1 ? xs[2] - xs[1] : 1f0
            band = Float32(F) * resolution * sqrt(3f0) * 2f0

            cnx = Int32(cld(nx, F))
            cny = Int32(cld(ny, F))
            cnz = Int32(cld(nz, F))
            n_coarse = cnx * cny * cnz
            n_fine   = Int32(nx * ny * nz)

            xs_d = CUDA.CuArray(xs)
            ys_d = CUDA.CuArray(ys)
            zs_d = CUDA.CuArray(zs)
            grid_d   = CUDA.CuArray{Float32}(undef, nx, ny, nz)
            active_d = CUDA.zeros(UInt8, nx, ny, nz)

            @cuda threads=256 blocks=cld(n_coarse, 256) narrowband_coarse_kernel_cuda!(
                grid_d, active_d, scene_fn,
                xs_d, ys_d, zs_d,
                Int32(nx), Int32(ny), Int32(nz),
                cnx, cny, cnz, F, band)
            CUDA.synchronize()

            @cuda threads=256 blocks=cld(n_fine, 256) narrowband_fine_kernel_cuda!(
                grid_d, active_d, scene_fn,
                xs_d, ys_d, zs_d,
                Int32(nx), Int32(ny), Int32(nz))
            CUDA.synchronize()

            pct = round(100f0 * Float32(CUDA.sum(active_d)) / Float32(n_fine), digits=1)
            println("Narrow-band GPU: $(pct)% active (coarse ×$(F))")
            return Array(grid_d), xs, ys, zs
        end

        function _carve_path_cuda!(solid_grid::Array{Float32,3}, xs, ys, zs,
                                    paths::Vector{Vector{Vec3}}, profile, r_bound::Float32;
                                    up::Vec3 = Vec3(0f0, 0f0, 1f0),
                                    fixed_up::Bool = false)
            nx, ny, nz = size(solid_grid)
            dx = Float32(xs[2] - xs[1])
            dy = Float32(ys[2] - ys[1])
            dz = Float32(zs[2] - zs[1])
            pad_i = Int32(ceil(Int, r_bound / dx) + 1)
            pad_j = Int32(ceil(Int, r_bound / dy) + 1)
            pad_k = Int32(ceil(Int, r_bound / dz) + 1)

            # ── Build flat work list on CPU ────────────────────────────────────
            all_motors = Motor[]
            work_items = NTuple{4, Int32}[]

            for path in paths
                length(path) < 2 && continue
                path_motors = pts_to_motors(path; up=up, fixed_up=fixed_up)
                for M in path_motors
                    push!(all_motors, M)
                    mi = Int32(length(all_motors))
                    c  = M.t
                    ci = clamp(Int32(round(Int, (c[1] - xs[1]) / dx)) + Int32(1), Int32(1), Int32(nx))
                    cj = clamp(Int32(round(Int, (c[2] - ys[1]) / dy)) + Int32(1), Int32(1), Int32(ny))
                    ck = clamp(Int32(round(Int, (c[3] - zs[1]) / dz)) + Int32(1), Int32(1), Int32(nz))
                    i0 = max(Int32(1), ci - pad_i);  i1 = min(Int32(nx), ci + pad_i)
                    j0 = max(Int32(1), cj - pad_j);  j1 = min(Int32(ny), cj + pad_j)
                    k0 = max(Int32(1), ck - pad_k);  k1 = min(Int32(nz), ck + pad_k)
                    for kk in k0:k1, jj in j0:j1, ii in i0:i1
                        push!(work_items, (mi, ii, jj, kk))
                    end
                end
            end

            isempty(work_items) && return

            N = length(work_items)
            work_mat = Matrix{Int32}(undef, 4, N)
            for (n, (mi, ii, jj, kk)) in enumerate(work_items)
                work_mat[1, n] = mi
                work_mat[2, n] = ii
                work_mat[3, n] = jj
                work_mat[4, n] = kk
            end

            motors_d = CUDA.CuArray(all_motors)
            work_d   = CUDA.CuArray(work_mat)
            grid_d   = CUDA.CuArray(solid_grid)
            xs_d = CUDA.CuArray(xs); ys_d = CUDA.CuArray(ys); zs_d = CUDA.CuArray(zs)

            n_work = Int32(N)
            @cuda threads=256 blocks=cld(n_work, 256) carve_path_kernel_cuda!(
                grid_d, work_d, motors_d,
                xs_d, ys_d, zs_d, profile,
                Int32(nx), Int32(ny), Int32(nz), n_work)
            CUDA.synchronize()
            copyto!(solid_grid, grid_d)
        end

        # ── CPS CUDA dispatch ──────────────────────────────────────────────────
        # Construit la work list sur CPU puis lance les deux kernels GPU.
        # grids      : solid_grid obligatoire, ch_grid optionnel (pour carve_channels_cps!)
        # mode_solid : :carve ou :paint pour solid_grid
        # mode_ch    : :paint si ch_grid fourni, ignoré sinon
        function _cps_cuda!(solid_grid::Array{Float32,3}, ch_grid,
                             xs, ys, zs, paths, profile, r_bound::Float32;
                             fixed_up::Bool = true,
                             mode_solid::Symbol = :carve)
            nx, ny, nz = size(solid_grid)
            dxg = Float32(xs[2]-xs[1]); dyg = Float32(ys[2]-ys[1]); dzg = Float32(zs[2]-zs[1])
            tol  = (max(dxg, dyg, dzg))^2
            r2   = r_bound^2
            n_ix = Int32(ceil(Int, r_bound/dxg) + 1)
            n_iy = Int32(ceil(Int, r_bound/dyg) + 1)
            n_iz = Int32(ceil(Int, r_bound/dzg) + 1)

            # ── Build pts + work list on CPU ───────────────────────────────────
            pts_list   = NTuple{6, Float32}[]
            work_items = NTuple{4, Int32}[]

            for path in paths
                tangs   = _cps_tangents(path)
                rights  = [_cps_right(t) for t in tangs]
                is_vert = [sqrt(tangs[i][1]^2 + tangs[i][2]^2) <= 1f-6
                            for i in eachindex(tangs)]
                for i in lastindex(rights)-1:-1:firstindex(rights); is_vert[i] && (rights[i] = rights[i+1]); end
                for i in firstindex(rights)+1:lastindex(rights);    is_vert[i] && (rights[i] = rights[i-1]); end

                for (pj, p) in enumerate(path)
                    rx, ry = rights[pj]
                    iv = is_vert[pj] ? 1f0 : 0f0
                    push!(pts_list, (p[1], p[2], p[3], rx, ry, iv))
                    pi  = Int32(length(pts_list))
                    ix0 = clamp(searchsortedfirst(xs, p[1]), 1, nx)
                    iy0 = clamp(searchsortedfirst(ys, p[2]), 1, ny)
                    iz0 = clamp(searchsortedfirst(zs, p[3]), 1, nz)
                    for iz in max(1,iz0-n_iz):min(nz,iz0+n_iz)
                        dz2 = (zs[iz]-p[3])^2; dz2 > r2 && continue
                        for iy in max(1,iy0-n_iy):min(ny,iy0+n_iy)
                            dy2 = dz2+(ys[iy]-p[2])^2; dy2 > r2 && continue
                            for ix in max(1,ix0-n_ix):min(nx,ix0+n_ix)
                                push!(work_items, (pi, Int32(ix), Int32(iy), Int32(iz)))
                            end
                        end
                    end
                end
            end

            isempty(work_items) && return

            Np = length(pts_list); N = length(work_items)
            pts_mat  = Matrix{Float32}(undef, 6, Np)
            for (n, pt) in enumerate(pts_list)
                pts_mat[1,n]=pt[1]; pts_mat[2,n]=pt[2]; pts_mat[3,n]=pt[3]
                pts_mat[4,n]=pt[4]; pts_mat[5,n]=pt[5]; pts_mat[6,n]=pt[6]
            end
            work_mat = Matrix{Int32}(undef, 4, N)
            for (n, (pi,ii,jj,kk)) in enumerate(work_items)
                work_mat[1,n]=pi; work_mat[2,n]=ii; work_mat[3,n]=jj; work_mat[4,n]=kk
            end

            pts_d   = CUDA.CuArray(pts_mat)
            work_d  = CUDA.CuArray(work_mat)
            dist2_d = CUDA.fill(Inf32, nx, ny, nz)
            xs_d = CUDA.CuArray(xs); ys_d = CUDA.CuArray(ys); zs_d = CUDA.CuArray(zs)
            n_work = Int32(N)

            # Pass 1 : dist2
            @cuda threads=256 blocks=cld(n_work, 256) cps_dist2_kernel!(
                dist2_d, pts_d, work_d, xs_d, ys_d, zs_d, n_work)
            CUDA.synchronize()

            # Pass 2 : apply sur solid_grid
            grid_d = CUDA.CuArray(solid_grid)
            is_carve = (mode_solid === :carve)
            @cuda threads=256 blocks=cld(n_work, 256) cps_apply_kernel!(
                grid_d, dist2_d, pts_d, work_d, xs_d, ys_d, zs_d,
                profile, Float32(tol), fixed_up, is_carve, n_work)
            CUDA.synchronize()
            copyto!(solid_grid, grid_d)

            # Pass 3 (optionnel) : paint sur ch_grid
            if ch_grid !== nothing
                ch_d = CUDA.CuArray(ch_grid)
                @cuda threads=256 blocks=cld(n_work, 256) cps_apply_kernel!(
                    ch_d, dist2_d, pts_d, work_d, xs_d, ys_d, zs_d,
                    profile, Float32(tol), fixed_up, false, n_work)
                CUDA.synchronize()
                copyto!(ch_grid, ch_d)
            end
        end
    end
end

if HAS_METAL
    @eval begin
        function _voxelize_metal(scene_fn, xs, ys, zs, nx, ny, nz)
            F    = Int32(4)
            resolution = length(xs) > 1 ? xs[2] - xs[1] : 1f0
            band = Float32(F) * resolution * sqrt(3f0) * 2f0

            cnx = Int32(cld(nx, F))
            cny = Int32(cld(ny, F))
            cnz = Int32(cld(nz, F))
            n_coarse = cnx * cny * cnz
            n_fine   = Int32(nx * ny * nz)

            xs_d = MtlArray(xs); ys_d = MtlArray(ys); zs_d = MtlArray(zs)
            grid_d   = MtlArray{Float32}(undef, nx, ny, nz)
            active_d = fill!(MtlArray{UInt8}(undef, nx, ny, nz), 0x00)

            @metal threads=256 groups=cld(n_coarse, 256) narrowband_coarse_kernel_metal!(
                grid_d, active_d, scene_fn,
                xs_d, ys_d, zs_d,
                Int32(nx), Int32(ny), Int32(nz),
                cnx, cny, cnz, F, band)
            Metal.synchronize()

            @metal threads=256 groups=cld(n_fine, 256) narrowband_fine_kernel_metal!(
                grid_d, active_d, scene_fn,
                xs_d, ys_d, zs_d,
                Int32(nx), Int32(ny), Int32(nz))
            Metal.synchronize()

            return Array(grid_d), xs, ys, zs
        end
    end
end
