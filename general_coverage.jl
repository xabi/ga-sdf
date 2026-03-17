# ============================================================
#  general_coverage.jl — General 3-D cooling channel coverage
#
#  Works for any volume described by three SDFs:
#    sdf_volume  — material to drill through   (negative = inside)
#    sdf_entry   — entry region (coolant in)   (negative = entry)
#    sdf_exit    — exit region  (coolant out)  (negative = exit)
#
#  Algorithm
#  ---------
#  1. Solve ∇²φ = 0 with φ=0 at entry, φ=1 at exit
#     → smooth progress field that follows the geometry
#  2. Poisson-disk sample the entry face with spacing d
#     → N seed positions, one per channel
#  3. Integrate ∇φ from every seed simultaneously, one voxel step at a time
#     → channels advance toward exit
#     → when two channels come within distance d: the one with less
#        progress is merged into the other (its polyline ends there)
#  4. Return all polylines (including terminated ones)
#
#  Usage
#  -----
#    include("general_coverage.jl")
#    chs = general_channels(sdf_vol, sdf_entry, sdf_exit, d,
#                            Vec3(-60,-60,0), Vec3(60,60,150), 1.5f0)
#    # subtract from spike SDF:
#    cooled(p) = sdf_subtract(sdf_vol(p), channels_to_sdf(p, chs, d))
# ============================================================

include("voxelizer.jl")
using Random

const _N6 = ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))

# ─────────────────────────────────────────────────────────────
# 1. LAPLACE SOLVER  (Jacobi, parallel, swap-buffer)
# ─────────────────────────────────────────────────────────────

"""
    laplace_solve(mask, entry_mask, exit_mask; tol, max_iter) → Array{Float32,3}

Solve ∇²φ = 0 inside `mask`.
  φ = 0 on entry_mask,  φ = 1 on exit_mask.
Walls (mask boundary) are Neumann automatically: outside neighbours are
simply not counted in the average.
"""
function laplace_solve(mask::BitArray{3},
                       entry_mask::BitArray{3},
                       exit_mask::BitArray{3};
                       tol::Float32  = 1f-4,
                       max_iter::Int = 5_000)
    nx, ny, nz = size(mask)
    φ     = zeros(Float32, nx, ny, nz)
    φ_new = zeros(Float32, nx, ny, nz)
    φ[exit_mask]     .= 1f0
    φ_new[exit_mask] .= 1f0

    for iter in 1:max_iter
        # ── Jacobi sweep (parallel over z-slices) ───────────────────────────
        Threads.@threads for k in 1:nz
            for j in 1:ny, i in 1:nx
                @inbounds mask[i,j,k]       || continue
                @inbounds entry_mask[i,j,k] && continue
                @inbounds exit_mask[i,j,k]  && continue
                s, n = 0f0, 0
                for (di,dj,dk) in _N6
                    ii,jj,kk = i+di, j+dj, k+dk
                    (1≤ii≤nx && 1≤jj≤ny && 1≤kk≤nz) || continue
                    @inbounds mask[ii,jj,kk] || continue
                    @inbounds s += φ[ii,jj,kk]; n += 1
                end
                @inbounds φ_new[i,j,k] = n > 0 ? s/n : φ[i,j,k]
            end
        end

        # ── Convergence check every 50 iterations ───────────────────────────
        if iter % 50 == 0 || iter == max_iter
            max_Δ = 0f0
            for k in 1:nz, j in 1:ny, i in 1:nx
                @inbounds (mask[i,j,k] && !entry_mask[i,j,k] && !exit_mask[i,j,k]) || continue
                @inbounds max_Δ = max(max_Δ, abs(φ_new[i,j,k] - φ[i,j,k]))
            end
            if max_Δ < tol
                φ, φ_new = φ_new, φ
                println("  Laplace converged: iter=$iter  Δ=$(round(max_Δ,sigdigits=3))")
                break
            end
            iter == max_iter &&
                @warn "Laplace: max_iter=$max_iter reached (Δ=$max_Δ). Try increasing max_iter or tol."
        end
        φ, φ_new = φ_new, φ
    end
    return φ
end

# ─────────────────────────────────────────────────────────────
# 2. POISSON-DISK SAMPLING  (3-D point cloud, greedy + hash grid)
# ─────────────────────────────────────────────────────────────

"""
    poisson_disk_3d(points, d; seed) → Vector{Vec3}

Return a maximal subset of `points` such that all pairwise 3-D distances ≥ d.
Uses a voxel hash grid for near-linear expected time.
"""
function poisson_disk_3d(points::Vector{Vec3}, d::Float32; seed::Int=42)
    isempty(points) && return Vec3[]
    rng  = Random.MersenneTwister(seed)
    invd = 1f0 / d
    grid = Dict{Tuple{Int32,Int32,Int32}, Vector{Vec3}}()
    result = Vec3[]
    for p in Random.shuffle(rng, points)
        ci = Int32(floor(p[1]*invd))
        cj = Int32(floor(p[2]*invd))
        ck = Int32(floor(p[3]*invd))
        ok = true
        for di in Int32(-1):Int32(1), dj in Int32(-1):Int32(1), dk in Int32(-1):Int32(1)
            key = (ci+di, cj+dj, ck+dk)
            haskey(grid, key) || continue
            for q in grid[key]
                if norm(p - q) < d; ok = false; break; end
            end
            ok || break
        end
        ok || continue
        push!(get!(grid, (ci,cj,ck), Vec3[]), p)
        push!(result, p)
    end
    return result
end

# ─────────────────────────────────────────────────────────────
# 3. VOXEL INDEX HELPERS
# ─────────────────────────────────────────────────────────────

@inline function world_to_idx(p::Vec3, xs, ys, zs)
    i = clamp(round(Int, 1 + (p[1]-xs[1])/(xs[2]-xs[1])), 1, length(xs))
    j = clamp(round(Int, 1 + (p[2]-ys[1])/(ys[2]-ys[1])), 1, length(ys))
    k = clamp(round(Int, 1 + (p[3]-zs[1])/(zs[2]-zs[1])), 1, length(zs))
    return i, j, k
end

@inline idx_to_world(i, j, k, xs, ys, zs) = Vec3(xs[i], ys[j], zs[k])

# ─────────────────────────────────────────────────────────────
# 4. GRADIENT INTEGRATION WITH COLLISION-BASED MERGING
# ─────────────────────────────────────────────────────────────

"""
    integrate_channels(seeds, φ, mask, exit_mask, xs, ys, zs, d) → Vector{Vector{Vec3}}

Integrate ∇φ simultaneously from all `seeds`.
At each step every active channel moves to the neighbour voxel with the
highest φ value.  Channels that come within distance d are merged: the one
with lower φ at its tip is terminated (its polyline is saved as-is).

Returns all polylines (both terminated and those that reached the exit).
"""
function integrate_channels(seeds::Vector{Vec3},
                              φ::Array{Float32,3},
                              mask::BitArray{3},
                              exit_mask::BitArray{3},
                              xs, ys, zs,
                              d::Float32)
    nx, ny, nz = size(φ)
    res        = xs[2] - xs[1]   # voxel size
    max_steps  = 3 * max(nx, ny, nz)

    # Each channel: (current_voxel_index, polyline)
    active = Tuple{NTuple{3,Int}, Vector{Vec3}}[]
    for s in seeds
        idx = world_to_idx(s, xs, ys, zs)
        mask[idx...] || continue
        push!(active, (idx, [idx_to_world(idx..., xs, ys, zs)]))
    end

    completed = Vector{Vec3}[]

    for step in 1:max_steps
        isempty(active) && break

        # ── Advance each channel one step ───────────────────────────────────
        still_active = Tuple{NTuple{3,Int}, Vector{Vec3}}[]
        for (idx, pts) in active
            i, j, k = idx

            # Find neighbour with strictly higher φ (steepest ascent)
            best_φ  = @inbounds φ[i,j,k]
            best_nb = (0,0,0)
            for (di,dj,dk) in _N6
                ii,jj,kk = i+di, j+dj, k+dk
                (1≤ii≤nx && 1≤jj≤ny && 1≤kk≤nz) || continue
                @inbounds mask[ii,jj,kk]       || continue
                @inbounds φ[ii,jj,kk] > best_φ || continue
                @inbounds best_φ = φ[ii,jj,kk]
                best_nb = (ii,jj,kk)
            end

            if best_nb == (0,0,0)
                # No uphill neighbour: channel is stuck or at exit
                length(pts) >= 2 && push!(completed, pts)
                continue
            end

            new_idx = best_nb
            push!(pts, idx_to_world(new_idx..., xs, ys, zs))

            if @inbounds exit_mask[new_idx...]
                length(pts) >= 2 && push!(completed, pts)
            else
                push!(still_active, (new_idx, pts))
            end
        end
        active = still_active

        # ── Collision detection: merge channels closer than d ────────────────
        # Check all pairs; terminate the one with lower φ at its tip.
        n = length(active)
        n < 2 && continue

        alive = trues(n)
        for a in 1:n
            alive[a] || continue
            for b in (a+1):n
                alive[b] || continue
                pa = active[a][2][end]
                pb = active[b][2][end]
                norm(pa - pb) < d || continue
                # Merge: terminate the one with lower φ at tip
                φ_a = φ[world_to_idx(pa, xs, ys, zs)...]
                φ_b = φ[world_to_idx(pb, xs, ys, zs)...]
                drop = φ_a < φ_b ? a : b
                alive[drop] = false
                pts = active[drop][2]
                length(pts) >= 2 && push!(completed, pts)
            end
        end
        active = active[alive]
    end

    # Flush any channels still active at max_steps
    for (_, pts) in active
        length(pts) >= 2 && push!(completed, pts)
    end

    return completed
end

# ─────────────────────────────────────────────────────────────
# 5. MAIN FUNCTION
# ─────────────────────────────────────────────────────────────

"""
    general_channels(sdf_volume, sdf_entry, sdf_exit, d,
                     bbox_min, bbox_max, resolution;
                     laplace_tol, laplace_max_iter, seed)
    → Vector{Vector{Vec3}}

General cooling channel path planning for any 3-D volume.

Arguments
- `sdf_volume`  : SDF of the material to cool (negative = inside)
- `sdf_entry`   : SDF of the entry face (negative = entry voxels, φ=0)
- `sdf_exit`    : SDF of the exit face  (negative = exit voxels,  φ=1)
- `d`           : channel diameter [mm] — also the minimum centre-to-centre spacing
- `bbox_min/max`: bounding box for voxelisation
- `resolution`  : voxel size [mm] — recommended ≤ d/2 for good coverage
- `laplace_tol` : convergence tolerance (default 1e-4)
- `laplace_max_iter` : max Jacobi iterations (default 5000)
- `seed`        : RNG seed for Poisson-disk reproducibility (default 42)

Returns `Vector{Vector{Vec3}}` — one polyline per channel centerline.

To build the cooled part:
    chs   = general_channels(...)
    cooled_sdf(p) = sdf_subtract(sdf_volume(p), channels_to_sdf(p, chs, d))
"""
function general_channels(sdf_volume, sdf_entry, sdf_exit, d::Real,
                            bbox_min::Vec3, bbox_max::Vec3, resolution::Real;
                            laplace_tol::Float32  = 1f-4,
                            laplace_max_iter::Int = 5_000,
                            seed::Int             = 42)
    d   = Float32(d)
    res = Float32(resolution)
    d > 2res || @warn "resolution=$res is coarser than d/2=$(d/2). Increase resolution for better coverage."

    # ── Step 1 : voxelise ────────────────────────────────────────────────────
    println("Step 1/3  Voxelising…")
    grid_vol,   xs, ys, zs = voxelize(sdf_volume, bbox_min, bbox_max, res; use_gpu=false)
    grid_entry, _,  _,  _  = voxelize(sdf_entry,  bbox_min, bbox_max, res; use_gpu=false)
    grid_exit,  _,  _,  _  = voxelize(sdf_exit,   bbox_min, bbox_max, res; use_gpu=false)

    mask       = BitArray(grid_vol   .< 0f0)
    entry_mask = BitArray(grid_entry .< 0f0) .& mask
    exit_mask  = BitArray(grid_exit  .< 0f0) .& mask

    n_entry = count(entry_mask)
    n_exit  = count(exit_mask)
    println("  Volume: $(count(mask)) vox   Entry: $n_entry vox   Exit: $n_exit vox")
    n_entry == 0 && error("No entry voxels — check sdf_entry and bbox")
    n_exit  == 0 && error("No exit voxels  — check sdf_exit and bbox")

    # ── Step 2 : harmonic progress field ─────────────────────────────────────
    println("Step 2/3  Solving Laplace…")
    φ = laplace_solve(mask, entry_mask, exit_mask;
                      tol=laplace_tol, max_iter=laplace_max_iter)

    # ── Step 3 : seed entry face + integrate ─────────────────────────────────
    println("Step 3/3  Seeding and integrating…")
    entry_pts = Vec3[Vec3(xs[i], ys[j], zs[k])
                     for k in 1:size(mask,3), j in 1:size(mask,2), i in 1:size(mask,1)
                     if entry_mask[i,j,k]]
    seeds = poisson_disk_3d(entry_pts, d; seed=seed)
    println("  Seeds: $(length(seeds))")

    chs = integrate_channels(seeds, φ, mask, exit_mask, xs, ys, zs, d)
    println("  Channels: $(length(chs))")
    return chs
end

# ─────────────────────────────────────────────────────────────
# 6. SDF ASSEMBLY
# ─────────────────────────────────────────────────────────────

"""
    channels_to_sdf(p, channels, d) → Float32

Union SDF of all channel tubes (radius = d/2).
Use with sdf_subtract to drill channels into the part.
"""
function channels_to_sdf(p::Vec3, channels::Vector{Vector{Vec3}}, d::Float32)
    r    = d / 2f0
    best = Inf32
    for ch in channels, i in 1:(length(ch)-1)
        @inbounds best = min(best, sdf_capsule(p, ch[i], ch[i+1], r))
    end
    return best
end
