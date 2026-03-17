# ============================================================
#  harmonic_paths.jl — Coverage path planning via harmonic maps
#
#  Algorithm:
#    1. Voxelize volume, entry and exit SDFs → binary masks
#    2. Solve ∇²φ = 0 with φ=0 on entry, φ=1 on exit,
#       ∂φ/∂n = 0 on volume boundary  (Neumann — no flux through walls)
#    3. Sample n_channels start points on entry zone
#    4. Integrate ∇φ with RK4 from each start → polyligne 3D
#
#  Dependencies:
#    pkg> add SparseArrays LinearAlgebra
# ============================================================

include(joinpath(@__DIR__, "voxelizer.jl"))
using SparseArrays
using LinearAlgebra
using Random

# ─────────────────────────────────────────────────────────────
# LAPLACE SOLVER
# ─────────────────────────────────────────────────────────────

"""
    harmonic_map(mask, entry_mask, exit_mask) -> φ::Array{Float64,3}

Solves the discrete Laplace equation on the voxel graph defined by `mask`:
  - φ = 0 on entry_mask ∩ mask
  - φ = 1 on exit_mask  ∩ mask
  - ∂φ/∂n = 0 on the boundary of mask  (Neumann — no flux through walls)

Returns φ on the full grid; NaN outside mask.
"""
function harmonic_map(mask::BitArray{3}, entry_mask::BitArray{3}, exit_mask::BitArray{3})
    nx, ny, nz = size(mask)

    # ── Assign a linear index to every voxel inside mask ──────────────────────
    idx = zeros(Int, nx, ny, nz)
    n = 0
    for k in 1:nz, j in 1:ny, i in 1:nx
        mask[i, j, k] || continue
        n += 1
        idx[i, j, k] = n
    end

    # ── Build sparse system A·φ = b ───────────────────────────────────────────
    rows = Int[]
    cols = Int[]
    vals = Float64[]
    b    = zeros(Float64, n)

    neighbors6 = ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))

    for k in 1:nz, j in 1:ny, i in 1:nx
        mask[i, j, k] || continue
        row = idx[i, j, k]

        if entry_mask[i, j, k]
            # Dirichlet φ = 0
            push!(rows, row); push!(cols, row); push!(vals, 1.0)
            # b[row] already 0

        elseif exit_mask[i, j, k]
            # Dirichlet φ = 1
            push!(rows, row); push!(cols, row); push!(vals, 1.0)
            b[row] = 1.0

        else
            # Laplace stencil — Neumann BC: skip neighbors outside mask
            # (ghost cell = same value → term cancels from diagonal)
            n_valid = 0
            for (di, dj, dk) in neighbors6
                ii, jj, kk = i + di, j + dj, k + dk
                1 <= ii <= nx && 1 <= jj <= ny && 1 <= kk <= nz || continue
                mask[ii, jj, kk] || continue
                push!(rows, row); push!(cols, idx[ii,jj,kk]); push!(vals, 1.0)
                n_valid += 1
            end
            if n_valid == 0
                # Isolated voxel — set to 0 (degenerate, shouldn't happen)
                push!(rows, row); push!(cols, row); push!(vals, 1.0)
            else
                push!(rows, row); push!(cols, row); push!(vals, -Float64(n_valid))
            end
        end
    end

    A = sparse(rows, cols, vals, n, n)
    φ_flat = A \ b

    # ── Rebuild 3D field ──────────────────────────────────────────────────────
    φ = fill(NaN, nx, ny, nz)
    for k in 1:nz, j in 1:ny, i in 1:nx
        mask[i, j, k] || continue
        φ[i, j, k] = φ_flat[idx[i, j, k]]
    end
    return φ
end

function _dilate_mask(mask::BitArray{3}, inside::BitArray{3}, niter::Int)
    neighbors6 = ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
    out = copy(mask)
    tmp = similar(mask)
    for _ in 1:niter
        tmp .= out
        for k in 1:size(mask,3), j in 1:size(mask,2), i in 1:size(mask,1)
            (tmp[i,j,k] && inside[i,j,k]) || continue
            for (di, dj, dk) in neighbors6
                ii, jj, kk = i+di, j+dj, k+dk
                1 <= ii <= size(mask,1) && 1 <= jj <= size(mask,2) && 1 <= kk <= size(mask,3) || continue
                inside[ii,jj,kk] || continue
                out[ii,jj,kk] = true
            end
        end
    end
    out
end

# ─────────────────────────────────────────────────────────────
# GRADIENT (trilinear sampling + central differences)
# ─────────────────────────────────────────────────────────────

function _φ_trilinear(φ, xs, ys, zs, p::Vec3)
    nx, ny, nz = size(φ)
    dx = xs[2] - xs[1]; dy = ys[2] - ys[1]; dz = zs[2] - zs[1]

    tx = (p[1] - xs[1]) / dx
    ty = (p[2] - ys[1]) / dy
    tz = (p[3] - zs[1]) / dz
    i0 = floor(Int, tx) + 1
    j0 = floor(Int, ty) + 1
    k0 = floor(Int, tz) + 1
    i0 < 1 || j0 < 1 || k0 < 1 || i0 >= nx || j0 >= ny || k0 >= nz || return NaN

    fx = tx - (i0 - 1)
    fy = ty - (j0 - 1)
    fz = tz - (k0 - 1)

    acc = 0.0
    wsum = 0.0
    for dk in 0:1, dj in 0:1, di in 0:1
        v = φ[i0 + di, j0 + dj, k0 + dk]
        isnan(v) && continue
        wx = di == 0 ? (1 - fx) : fx
        wy = dj == 0 ? (1 - fy) : fy
        wz = dk == 0 ? (1 - fz) : fz
        w = wx * wy * wz
        acc += w * v
        wsum += w
    end
    wsum > 0 ? acc / wsum : NaN
end

function _φ_nearest(φ, xs, ys, zs, p::Vec3)
    nx, ny, nz = size(φ)
    dx = xs[2] - xs[1]; dy = ys[2] - ys[1]; dz = zs[2] - zs[1]
    i = clamp(round(Int, (p[1] - xs[1]) / dx) + 1, 1, nx)
    j = clamp(round(Int, (p[2] - ys[1]) / dy) + 1, 1, ny)
    k = clamp(round(Int, (p[3] - zs[1]) / dz) + 1, 1, nz)
    φ[i, j, k]
end

function _grad_at(φ, xs, ys, zs, p::Vec3)
    dx = xs[2] - xs[1]; dy = ys[2] - ys[1]; dz = zs[2] - zs[1]

    φc = _φ_at(φ, xs, ys, zs, p)
    isnan(φc) && return Vec3(0f0, 0f0, 0f0)

    # Use one-sided differences when a neighbor is NaN (wall boundary)
    function d1(pa, pc, pb, h)
        !isnan(pa) && !isnan(pb) && return (pb - pa) / (2h)   # central
        !isnan(pb)               && return (pb - pc) / h      # forward
        !isnan(pa)               && return (pc - pa) / h      # backward
        return 0.0
    end

    φx1 = _φ_at(φ, xs, ys, zs, p - Vec3(dx, 0f0, 0f0))
    φx2 = _φ_at(φ, xs, ys, zs, p + Vec3(dx, 0f0, 0f0))
    φy1 = _φ_at(φ, xs, ys, zs, p - Vec3(0f0, dy, 0f0))
    φy2 = _φ_at(φ, xs, ys, zs, p + Vec3(0f0, dy, 0f0))
    φz1 = _φ_at(φ, xs, ys, zs, p - Vec3(0f0, 0f0, dz))
    φz2 = _φ_at(φ, xs, ys, zs, p + Vec3(0f0, 0f0, dz))

    gx = d1(φx1, φc, φx2, dx)
    gy = d1(φy1, φc, φy2, dy)
    gz = d1(φz1, φc, φz2, dz)

    Vec3(gx, gy, gz)
end

function _φ_at(φ, xs, ys, zs, p::Vec3)
    v = _φ_trilinear(φ, xs, ys, zs, p)
    isnan(v) ? _φ_nearest(φ, xs, ys, zs, p) : v
end

function _grad_at_voxel(φ, xs, ys, zs, p::Vec3)
    nx, ny, nz = size(φ)
    dx = xs[2] - xs[1]; dy = ys[2] - ys[1]; dz = zs[2] - zs[1]

    i = clamp(round(Int, (p[1] - xs[1]) / dx) + 1, 2, nx - 1)
    j = clamp(round(Int, (p[2] - ys[1]) / dy) + 1, 2, ny - 1)
    k = clamp(round(Int, (p[3] - zs[1]) / dz) + 1, 2, nz - 1)

    φc = φ[i, j, k]
    isnan(φc) && return Vec3(0f0, 0f0, 0f0)

    function d1(a, c, b, h)
        !isnan(a) && !isnan(b) && return (b - a) / (2h)
        !isnan(b)               && return (b - c) / h
        !isnan(a)               && return (c - a) / h
        return 0.0
    end

    gx = d1(φ[i-1,j,k], φc, φ[i+1,j,k], dx)
    gy = d1(φ[i,j-1,k], φc, φ[i,j+1,k], dy)
    gz = d1(φ[i,j,k-1], φc, φ[i,j,k+1], dz)

    Vec3(gx, gy, gz)
end

function _sdf_grad(sdf, p::Vec3, eps::Float32)
    ex = Vec3(eps, 0f0, 0f0)
    ey = Vec3(0f0, eps, 0f0)
    ez = Vec3(0f0, 0f0, eps)
    gx = (sdf(p + ex) - sdf(p - ex)) / (2f0 * eps)
    gy = (sdf(p + ey) - sdf(p - ey)) / (2f0 * eps)
    gz = (sdf(p + ez) - sdf(p - ez)) / (2f0 * eps)
    Vec3(Float32(gx), Float32(gy), Float32(gz))
end

function _project_to_level!(sdf, p::Vec3, level::Float32, eps::Float32; iters::Int=2)
    q = p
    for _ in 1:iters
        d = Float32(sdf(q)) - level
        g = _sdf_grad(sdf, q, eps)
        n2 = dot(g, g)
        n2 < 1f-10 && break
        q = q - (d / n2) * g
    end
    q
end

# ─────────────────────────────────────────────────────────────
# RK4 PATH INTEGRATION
# ─────────────────────────────────────────────────────────────

function _integrate_path(φ, xs, ys, zs, start::Vec3; max_steps=10_000,
                         project_sdf=nothing, project_level::Float32=0f0,
                         project_eps::Float32=1f0,
                         spiral_strength::Float32=0f0,
                         spiral_dir::Float32=1f0)
    h = Float32(xs[2] - xs[1]) * 0.5f0   # step = half a voxel

    path = Vec3[start]
    p    = start

    for _ in 1:max_steps
        φp = _φ_at(φ, xs, ys, zs, p)
        # Termination: reached exit zone or left the volume
        isnan(φp)    && break
        φp >= 0.999  && break

        # RK4 along ∇φ (normalised so step size is constant)
        function dir(q)
            g = _grad_at(φ, xs, ys, zs, q)
            n = norm(g)
            if n < 1f-10
                g = _grad_at_voxel(φ, xs, ys, zs, q)
                n = norm(g)
            end
            if n < 1f-10
                nx, ny, nz = size(φ)
                dx = xs[2] - xs[1]; dy = ys[2] - ys[1]; dz = zs[2] - zs[1]
                i = clamp(round(Int, (q[1] - xs[1]) / dx) + 1, 2, nx - 1)
                j = clamp(round(Int, (q[2] - ys[1]) / dy) + 1, 2, ny - 1)
                k = clamp(round(Int, (q[3] - zs[1]) / dz) + 1, 2, nz - 1)
                φc = φ[i, j, k]
                if !isnan(φc)
                    best = φc
                    best_dir = Vec3(0f0, 0f0, 0f0)
                    for (di, dj, dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
                        v = φ[i+di, j+dj, k+dk]
                        if !isnan(v) && v > best
                            best = v
                            best_dir = Vec3(Float32(di), Float32(dj), Float32(dk))
                        end
                    end
                    if best_dir != Vec3(0f0, 0f0, 0f0)
                        return best_dir
                    end
                end
                return zero(Vec3)
            end
            g = g / n

            if project_sdf !== nothing && spiral_strength > 0f0
                ng = _sdf_grad(project_sdf, q, project_eps)
                nn = norm(ng)
                if nn > 1f-8
                    nrm = ng / nn
                    t = cross(nrm, g)
                    tn = norm(t)
                    if tn > 1f-8
                        t = t / tn
                        g = g + (spiral_dir * spiral_strength) * t
                        gn = norm(g)
                        gn > 1f-8 && (g = g / gn)
                    end
                end
            end

            g
        end

        k1 = dir(p)
        k1 == Vec3(0,0,0) && break  # stuck at critical point
        k2 = dir(p + 0.5f0 * h * k1)
        k3 = dir(p + 0.5f0 * h * k2)
        k4 = dir(p + h * k3)

        p_new = p + (h / 6f0) * (k1 + 2f0*k2 + 2f0*k3 + k4)

        if project_sdf !== nothing
            p_new = _project_to_level!(project_sdf, p_new, project_level, project_eps)
        end

        # If the step exits the volume, try smaller sub-steps along k1 only
        if isnan(_φ_at(φ, xs, ys, zs, p_new))
            p_new = p + h * k1
            isnan(_φ_at(φ, xs, ys, zs, p_new)) && break
        end

        push!(path, p_new)
        p = p_new
    end

    return path
end

# ─────────────────────────────────────────────────────────────
# ENTRY POINT SAMPLING
# ─────────────────────────────────────────────────────────────

"""
Sample `n` evenly-spaced points from the *frontier* of the entry zone:
voxels in entry_mask that have at least one volume-interior neighbor
outside the entry zone (i.e., where ∇φ > 0 just ahead).

Points are sorted by azimuthal angle around the centroid of the frontier,
so the `n` samples are distributed uniformly around the entry perimeter.
"""
function _entry_frontier_points(entry_mask, mask, xs, ys, zs)
    nx, ny, nz = size(entry_mask)
    neighbors6 = ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))

    # Start from the FIRST FREE voxels (mask=true, NOT entry) adjacent to entry.
    # At these points φ > 0 and ∇φ is well-defined, unlike entry-zone voxels
    # where φ=0 on all sides and the gradient may be zero or ill-conditioned.
    pts = Vec3[]
    for k in 1:nz, j in 1:ny, i in 1:nx
        (mask[i, j, k] && !entry_mask[i, j, k]) || continue
        for (di, dj, dk) in neighbors6
            ii, jj, kk = i+di, j+dj, k+dk
            1 <= ii <= nx && 1 <= jj <= ny && 1 <= kk <= nz || continue
            if entry_mask[ii, jj, kk]
                push!(pts, Vec3(xs[i], ys[j], zs[k]))
                break
            end
        end
    end
    return pts
end

function _sample_entry_points(entry_mask, mask, xs, ys, zs, n::Int)
    pts = _entry_frontier_points(entry_mask, mask, xs, ys, zs)
    isempty(pts) && error("Entry frontier is empty — entry zone may cover the whole volume")
    n > length(pts) && @warn "Requested $n channels but only $(length(pts)) frontier voxels; clamping"
    n = min(n, length(pts))

    # Sort by azimuthal angle in the best-fit plane (PCA) for 3D fairness
    c = Vec3(sum(p[1] for p in pts) / length(pts),
             sum(p[2] for p in pts) / length(pts),
             sum(p[3] for p in pts) / length(pts))

    C = zeros(Float64, 3, 3)
    for p in pts
        d = Float64.(p - c)
        C .+= d * d'
    end
    C ./= length(pts)
    eig = eigen(Symmetric(C))
    order = sortperm(eig.values, rev=true)
    u = Vec3(eig.vectors[:, order[1]]...)
    v = Vec3(eig.vectors[:, order[2]]...)

    sort!(pts, by = p -> begin
        d = p - c
        atan(dot(d, v), dot(d, u))
    end)

    idx = round.(Int, range(1, length(pts), length=n))
    idx = unique(clamp.(idx, 1, length(pts)))

    if length(idx) < n
        used = falses(length(pts))
        for i in idx
            used[i] = true
        end
        for i in 1:length(pts)
            used[i] && continue
            push!(idx, i)
            length(idx) >= n && break
        end
    end

    return pts[idx]
end

# ─────────────────────────────────────────────────────────────
# PUBLIC API
# ─────────────────────────────────────────────────────────────

"""
    coverage_paths(volume_sdf, entry_sdf, exit_sdf, n_channels;
                   bbox_min, bbox_max, resolution=1f0)
    -> Vector{Vector{Vec3}}

Computes `n_channels` coverage paths through `volume_sdf` flowing from
the `entry_sdf` zone (φ=0) to the `exit_sdf` zone (φ=1).

Each path is a polyligne Vec3[] that can be fed to `sdf_sweep`.

## Example
```julia
include("src/harmonic_paths.jl")  # from project root

# Hollow cylinder layer: outer radius 20, inner 15, height 5
vol   = p -> max(sdf_cylinder(p, 20f0, 5f0), -sdf_cylinder(p, 15f0, 5f0))
entry = p -> sdf_cylinder(p, 20f0, 1f0)   # top ring
exit  = p -> sdf_cylinder(p, 15f0, 1f0)   # inner ring

paths = coverage_paths(vol, entry, exit, 8;
    bbox_min=Vec3(-22,-22,-3), bbox_max=Vec3(22,22,3), resolution=0.5f0)
```
"""
function coverage_paths(
    volume_sdf, entry_sdf, exit_sdf,
    n_channels::Int;
    bbox_min::Vec3,
    bbox_max::Vec3,
    resolution::Float32 = 1.0f0,
    entry_dilate::Int = 1,
    exit_dilate::Int = 1,
    project_sdf = nothing,
    project_level::Float32 = 0f0,
    project_eps::Float32 = resolution,
    spiral_strength::Float32 = 0f0,
    spiral_dir::Float32 = 1f0
)
    println("=== Harmonic coverage paths ===")

    # 1. Voxelize
    println("Voxelizing...")
    gv, xs, ys, zs = voxelize(volume_sdf, bbox_min, bbox_max, resolution, use_gpu=false)
    ge, _,  _,  _  = voxelize(entry_sdf,  bbox_min, bbox_max, resolution, use_gpu=false)
    gx, _,  _,  _  = voxelize(exit_sdf,   bbox_min, bbox_max, resolution, use_gpu=false)

    mask       = BitArray(gv .< 0)
    entry_mask = BitArray((ge .< 0) .& mask)
    exit_mask  = BitArray((gx .< 0) .& mask)

    entry_dilate > 0 && (entry_mask = _dilate_mask(entry_mask, mask, entry_dilate))
    exit_dilate  > 0 && (exit_mask  = _dilate_mask(exit_mask,  mask, exit_dilate))

    println("Volume voxels : $(count(mask))")
    println("Entry voxels  : $(count(entry_mask))")
    println("Exit voxels   : $(count(exit_mask))")

    count(entry_mask) == 0 && error("Entry zone is empty inside volume")
    count(exit_mask)  == 0 && error("Exit  zone is empty inside volume")

    # 2. Solve Laplace
    println("Solving Laplace ∇²φ = 0...")
    φ = harmonic_map(mask, entry_mask, exit_mask)
    println("φ range: $(round(minimum(filter(!isnan, φ)), digits=3)) … $(round(maximum(filter(!isnan, φ)), digits=3))")

    # 3. Sample entry points (frontier of entry zone)
    starts = _sample_entry_points(entry_mask, mask, xs, ys, zs, n_channels)

    # 4. Integrate ∇φ with retry if all paths are degenerate
    frontier = _entry_frontier_points(entry_mask, mask, xs, ys, zs)
    attempts = 5
    for attempt in 1:attempts
        println("Integrating $(length(starts)) paths... (attempt $attempt/$attempts)")
        paths = [_integrate_path(φ, xs, ys, zs, p;
                                 project_sdf=project_sdf,
                                 project_level=project_level,
                                 project_eps=project_eps,
                                 spiral_strength=spiral_strength,
                                 spiral_dir=spiral_dir) for p in starts]
        valid = filter(path -> length(path) >= 2, paths)
        if !isempty(valid)
            dropped = length(paths) - length(valid)
            dropped > 0 && @warn "coverage_paths: $dropped path(s) with < 2 points dropped"
            for (i, path) in enumerate(valid)
                println("  Path $i : $(length(path)) points")
            end
            return valid
        end

        if attempt < attempts
            n = min(n_channels, length(frontier))
            starts = frontier[randperm(length(frontier))[1:n]]
        end
    end

    error("coverage_paths: no valid paths (all < 2 points) — check entry/exit zones or resolution")
end

# ─────────────────────────────────────────────────────────────
# SURFACE COVERAGE PATHS  (geodesic, not volumetric)
# ─────────────────────────────────────────────────────────────

"""
    surface_coverage_paths(hot_surface_sdf, entry_sdf, exit_sdf, n_channels;
                           channel_depth, channel_d, bbox_min, bbox_max, resolution,
                           solid_sdf, entry_dilate, exit_dilate)
    -> Vector{Vector{Vec3}}

Coverage paths that run ALONG a surface rather than through a volume.

The harmonic map is solved on a **thin shell** at constant `channel_depth` from
the hot surface, so the gradient flow is geodesic (surface-following), not radial.
This gives uniform thermal coverage with no wall-to-wall traversal.

## Convention for `hot_surface_sdf`

    hot_surface_sdf(p) = 0     on the hot surface to cool
    hot_surface_sdf(p) > 0     in the wall material (where channels sit)
    hot_surface_sdf(p) < 0     in the hot zone (gas, fluid, …)

For a combustion chamber (hot inside a sphere of radius R):
    `hot_surface_sdf = p -> sdf_sphere(p, R)`

For a solid body with hot gas outside (e.g. spike, cone):
    `hot_surface_sdf = p -> -geometry_sdf(p)`

## Parameters
- `channel_depth` : depth of channel CL below hot surface (same units as SDF)
- `channel_d`     : channel diameter (same units); determines shell thickness
- `solid_sdf`     : if provided, clip the shell to inside the solid body
                    (solid_sdf < 0 = material).  Prevents spurious shell
                    voxels outside the solid (e.g. below the base of a cone)
                    without requiring the caller to manually clip hot_surface_sdf.
"""
function surface_coverage_paths(
    hot_surface_sdf,
    entry_sdf,
    exit_sdf,
    n_channels::Int;
    channel_depth  :: Float32,
    channel_d      :: Float32,
    bbox_min       :: Vec3,
    bbox_max       :: Vec3,
    resolution     :: Float32 = 1.0f0,
    solid_sdf             = nothing,
    entry_dilate   :: Int = 1,
    exit_dilate    :: Int = 1,
    spiral_strength:: Float32 = 0f0,
    spiral_dir     :: Float32 = 1f0
)
    shell_half = max(channel_d * 0.6f0, resolution * 1.1f0)

    # When solid_sdf is provided: restrict the shell to inside the solid body.
    # Points where solid_sdf ≥ 0 (outside the solid) return a large positive
    # value — they are never included in the shell (shell_sdf < 0).
    # This handles any SDFs whose hot_surface_sdf iso-surface extends outside
    # the solid (e.g. -sdf_cone_iq wraps around the base cap at z=0).
    shell_sdf = if solid_sdf !== nothing
        let d = channel_depth, r = shell_half, sol = solid_sdf
            p -> Float32(sol(p)) >= 0f0 ? 1f0 :
                 abs(Float32(hot_surface_sdf(p)) - d) - r
        end
    else
        let d = channel_depth, r = shell_half
            p -> abs(Float32(hot_surface_sdf(p)) - d) - r
        end
    end

    coverage_paths(shell_sdf, entry_sdf, exit_sdf, n_channels;
                   bbox_min = bbox_min, bbox_max = bbox_max, resolution = resolution,
                   entry_dilate = entry_dilate, exit_dilate = exit_dilate,
                   project_sdf = hot_surface_sdf,
                   project_level = channel_depth,
                   project_eps = max(resolution * 0.75f0, 0.2f0),
                   spiral_strength = spiral_strength,
                   spiral_dir = spiral_dir)
end

# ─────────────────────────────────────────────────────────────
# FIELD COVERAGE — continuous multi-field integration
# ─────────────────────────────────────────────────────────────

"""
    field_coverage_paths(hot_surface_sdf, entry_sdf, exit_sdf, n_channels;
                         channel_depth, channel_d, bbox_min, bbox_max,
                         resolution, solid_sdf,
                         progress_weight, n_steps)
    -> Vector{Vector{Vec3}}

Surface coverage via simultaneous integration of three vector fields:

  1. **∇(hot_surface_sdf)** — surface normal.  Used to project the velocity
     onto the tangent plane (constrains every channel to its iso-depth shell)
     and to re-project onto the iso-surface after each step.

  2. **∇φ** (harmonic map, entry→exit) — progress toward the exit.
     Weighted by `progress_weight` (small) so channels advance as little as
     possible, spreading laterally first.

  3. **Repulsion** from other channels — exponential falloff with radius
     `channel_d`.  Keeps channels separated and drives lateral coverage.
     Repulsion is disabled for a channel once it reaches the exit zone
     (φ ≥ exit_threshold), so converging channels near the tip don't
     push each other away.

At each RK4 sub-step the combined velocity is projected onto the tangent
plane of the SDF iso-surface, then the point is snapped back to the
`channel_depth` iso-surface.
"""
function field_coverage_paths(
    hot_surface_sdf,
    entry_sdf,
    exit_sdf,
    n_channels  :: Int;
    channel_depth   :: Float32,
    channel_d       :: Float32,
    bbox_min        :: Vec3,
    bbox_max        :: Vec3,
    resolution      :: Float32 = 1.0f0,
    solid_sdf              = nothing,
    progress_weight    :: Float32 = 0.15f0,
    repulsion_strength :: Float32 = 1.0f0,
    n_steps            :: Int     = 8_000,
)
    println("=== Field coverage paths ===")

    # ── 1. Shell mask + harmonic map ─────────────────────────────────────────
    shell_half = max(channel_d * 0.6f0, resolution * 1.1f0)
    shell_sdf  = if solid_sdf !== nothing
        let d = channel_depth, r = shell_half, sol = solid_sdf
            p -> Float32(sol(p)) >= 0f0 ? 1f0 :
                 abs(Float32(hot_surface_sdf(p)) - d) - r
        end
    else
        let d = channel_depth, r = shell_half
            p -> abs(Float32(hot_surface_sdf(p)) - d) - r
        end
    end

    println("Voxelizing shell...")
    gv, xs, ys, zs = voxelize(shell_sdf, bbox_min, bbox_max, resolution, use_gpu=false)
    ge, _,  _,  _  = voxelize(entry_sdf, bbox_min, bbox_max, resolution, use_gpu=false)
    gx, _,  _,  _  = voxelize(exit_sdf,  bbox_min, bbox_max, resolution, use_gpu=false)

    mask       = BitArray(gv .< 0)
    entry_mask = BitArray((ge .< 0) .& mask)
    exit_mask  = BitArray((gx .< 0) .& mask)

    count(mask)       == 0 && error("Shell is empty")
    count(entry_mask) == 0 && error("Entry zone is empty inside shell")
    count(exit_mask)  == 0 && error("Exit zone is empty inside shell")
    println("Shell: $(count(mask)) vox   Entry: $(count(entry_mask))   Exit: $(count(exit_mask))")

    println("Solving Laplace ∇²φ = 0...")
    φ = harmonic_map(mask, entry_mask, exit_mask)

    # ── 2. Seed entry frontier, project onto iso-surface ─────────────────────
    starts   = _sample_entry_points(entry_mask, mask, xs, ys, zs, n_channels)
    sdf_eps  = max(resolution * 0.5f0, 0.2f0)
    starts   = [_project_to_level!(hot_surface_sdf, p, channel_depth, sdf_eps; iters=4)
                for p in starts]
    n_ch     = length(starts)

    # ── 3. Helper: project v onto tangent plane of hot_surface_sdf at p ──────
    function project_tangent(p::Vec3, v::Vec3)
        n  = _sdf_grad(hot_surface_sdf, p, sdf_eps)
        n2 = dot(n, n)
        n2 < 1f-12 && return v
        v - (dot(v, n) / n2) * n
    end

    # Repulsion from a set of positions — exponential falloff, cutoff at 3·d
    function repulsion(p::Vec3, others)
        f = Vec3(0f0, 0f0, 0f0)
        for q in others
            dv   = p - q
            dist = norm(dv)
            dist < 1f-6 || dist > 3f0 * channel_d && continue
            f   += (dv / dist) * repulsion_strength * exp(-dist / channel_d)
        end
        f
    end

    # ── 4. Simultaneous RK4 integration ──────────────────────────────────────
    dt        = resolution * 0.4f0
    pos       = copy(starts)
    paths     = [[p] for p in starts]
    done      = falses(n_ch)
    exit_thr  = 0.92f0

    # Max sensible path length: 4× the bbox diagonal / dt
    max_pts = round(Int, 4f0 * norm(bbox_max - bbox_min) / dt)

    for step in 1:n_steps
        all(done) && break

        φ_cur = [_φ_at(φ, xs, ys, zs, pos[i]) for i in 1:n_ch]

        for i in 1:n_ch
            done[i] && continue
            φi = Float32(isnan(φ_cur[i]) ? 0.0 : φ_cur[i])
            (φi >= exit_thr || length(paths[i]) >= max_pts) && (done[i] = true; continue)

            # Repulsion fades as the channel approaches the exit:
            # full at φ=0, zero at φ=exit_thr.  Channels near the apex
            # can converge freely without blocking each other.
            rep_scale = repulsion_strength * max(0f0, 1f0 - φi / exit_thr)

            active_pos = [pos[j] for j in 1:n_ch if j != i && φ_cur[j] < exit_thr]

            function velocity(p::Vec3)
                rep  = repulsion(p, active_pos) * rep_scale
                prog = let g = _grad_at(φ, xs, ys, zs, p)
                           Vec3(Float32(g[1]), Float32(g[2]), Float32(g[3]))
                       end
                # Project both onto surface tangent plane
                rep_t  = project_tangent(p, rep)
                prog_t = project_tangent(p, prog)
                # Remove any anti-progress component from repulsion:
                # repulsion can only be lateral, never opposing ∇φ.
                prog_n = norm(prog_t)
                if prog_n > 1f-10
                    pd = prog_t / prog_n
                    rep_t = rep_t - min(0f0, dot(rep_t, pd)) * pd
                end
                v = rep_t + progress_weight * prog_t
                n = norm(v)
                n < 1f-10 ? Vec3(0f0,0f0,0f0) : v / n
            end

            k1 = velocity(pos[i])
            k2 = velocity(pos[i] + 0.5f0*dt*k1)
            k3 = velocity(pos[i] + 0.5f0*dt*k2)
            k4 = velocity(pos[i] +       dt*k3)
            p_new = pos[i] + (dt/6f0)*(k1 + 2f0*k2 + 2f0*k3 + k4)

            # Project onto iso-surface, staying slightly inside the shell.
            target_depth = channel_depth + shell_half * 0.3f0
            p_new = _project_to_level!(hot_surface_sdf, p_new, target_depth, sdf_eps)
            φ_new = _φ_at(φ, xs, ys, zs, p_new)

            # If projection leaves the shell, back off with smaller sub-steps
            if isnan(φ_new)
                for scale in (0.5f0, 0.25f0, 0.1f0)
                    p_try = pos[i] + scale * (p_new - pos[i])
                    p_try = _project_to_level!(hot_surface_sdf, p_try, target_depth, sdf_eps)
                    φ_try = _φ_at(φ, xs, ys, zs, p_try)
                    if !isnan(φ_try)
                        p_new = p_try; φ_new = φ_try; break
                    end
                end
                isnan(φ_new) && continue
            end

            pos[i] = p_new
            push!(paths[i], p_new)
        end
    end

    valid = filter(p -> length(p) >= 2, paths)
    φ_final = [round(_φ_at(φ, xs, ys, zs, p[end]), digits=3) for p in valid]
    println("Paths: $(length(valid))  steps: $(join(length.(valid), ", "))")
    println("φ final: $(join(φ_final, ", "))")
    return valid
end

# ─────────────────────────────────────────────────────────────
# VORONOI SURFACE COVERAGE
# ─────────────────────────────────────────────────────────────

"""
    voronoi_coverage_paths(hot_surface_sdf, entry_sdf, exit_sdf, n_channels;
                           channel_depth, channel_d, bbox_min, bbox_max,
                           resolution, solid_sdf) -> Vector{Vector{Vec3}}

Surface coverage via Voronoi growth on the channel shell.

Each channel claims voxels on the shell one at a time, growing simultaneously.
At each step a channel prefers voxels at the same φ level (lateral movement,
maximising surface coverage) before climbing toward the exit.  When a channel
is blocked by another channel's territory it backtracks along its own cells
to find the frontier cell with a free neighbour closest to the exit.

Advantages over harmonic gradient integration:
- Every shell voxel belongs to exactly one channel → total surface coverage
- Channels are disjoint by construction, no overlapping tubes
- No path smoothing or projection needed

Algorithm:
  1. Build shell mask (as in surface_coverage_paths)
  2. BFS from exit_mask backward → integer distance field dist[]
     (channels prefer low-Δdist moves = lateral; forced uphill = toward exit)
  3. Poisson-disk sample entry_mask with spacing channel_d → seeds
  4. Simultaneous greedy growth:
     claimed[i,j,k] = channel_id (0 = free)
     each channel keeps a sorted frontier (by dist, ascending = prefer near-entry)
     pick free neighbour with smallest dist increase (Δdist ≤ 0 first, then min > 0)
  5. When frontier is fully blocked: scan own cells for the one with a free
     neighbour of maximum dist (closest to exit) → resume from there
"""
function voronoi_coverage_paths(
    hot_surface_sdf,
    entry_sdf,
    exit_sdf,
    n_channels :: Int;
    channel_depth  :: Float32,
    channel_d      :: Float32,
    bbox_min       :: Vec3,
    bbox_max       :: Vec3,
    resolution     :: Float32 = 1.0f0,
    solid_sdf             = nothing,
)
    println("=== Voronoi surface coverage ===")

    # ── 1. Build shell mask ───────────────────────────────────────────────────
    shell_half = max(channel_d * 0.6f0, resolution * 1.1f0)
    shell_sdf  = if solid_sdf !== nothing
        let d = channel_depth, r = shell_half, sol = solid_sdf
            p -> Float32(sol(p)) >= 0f0 ? 1f0 :
                 abs(Float32(hot_surface_sdf(p)) - d) - r
        end
    else
        let d = channel_depth, r = shell_half
            p -> abs(Float32(hot_surface_sdf(p)) - d) - r
        end
    end

    println("Voxelizing shell...")
    gv, xs, ys, zs = voxelize(shell_sdf, bbox_min, bbox_max, resolution, use_gpu=false)
    ge, _,  _,  _  = voxelize(entry_sdf, bbox_min, bbox_max, resolution, use_gpu=false)
    gx, _,  _,  _  = voxelize(exit_sdf,  bbox_min, bbox_max, resolution, use_gpu=false)

    nx, ny, nz = size(gv)
    mask       = BitArray(gv .< 0)
    entry_mask = BitArray((ge .< 0) .& mask)
    exit_mask  = BitArray((gx .< 0) .& mask)

    count(mask)       == 0 && error("Shell is empty — check hot_surface_sdf / channel_depth")
    count(entry_mask) == 0 && error("Entry zone is empty inside shell")
    count(exit_mask)  == 0 && error("Exit  zone is empty inside shell")
    println("Shell voxels : $(count(mask))   Entry : $(count(entry_mask))   Exit : $(count(exit_mask))")

    N6 = ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))

    # ── 2. BFS distance from exit (backward) ─────────────────────────────────
    # dist[i,j,k] = BFS hops from exit_mask.  Measures "closeness to goal."
    # We prefer moves that keep dist low (lateral) before dist increases (uphill).
    dist = fill(typemax(Int32), nx, ny, nz)
    queue = Tuple{Int,Int,Int}[]
    for k in 1:nz, j in 1:ny, i in 1:nx
        exit_mask[i,j,k] || continue
        dist[i,j,k] = 0
        push!(queue, (i,j,k))
    end
    head = 1
    while head <= length(queue)
        i, j, k = queue[head]; head += 1
        d_next = dist[i,j,k] + Int32(1)
        for (di,dj,dk) in N6
            ii,jj,kk = i+di, j+dj, k+dk
            1<=ii<=nx && 1<=jj<=ny && 1<=kk<=nz || continue
            mask[ii,jj,kk]           || continue
            dist[ii,jj,kk] <= d_next  && continue
            dist[ii,jj,kk] = d_next
            push!(queue, (ii,jj,kk))
        end
    end

    # ── 3. Seed entry zone with Poisson-disk spacing = channel_d ─────────────
    entry_pts = Vec3[Vec3(xs[i], ys[j], zs[k])
                     for k in 1:nz, j in 1:ny, i in 1:nx
                     if entry_mask[i,j,k]]
    seeds = _poisson_disk_3d(entry_pts, channel_d; n_max=n_channels)
    isempty(seeds) && error("No seeds — entry zone may be too small for channel_d=$channel_d mm")
    n_ch = length(seeds)
    println("Seeds: $n_ch  (requested $n_channels)")

    # ── 4. Simultaneous Voronoi growth ───────────────────────────────────────
    # claimed[i,j,k] = channel id (0 = free, ≥1 = owned)
    claimed = zeros(Int16, nx, ny, nz)
    # path_voxels[id] = list of claimed voxels (in claim order)
    path_voxels = [Tuple{Int,Int,Int}[] for _ in 1:n_ch]

    # Claim seed voxels
    for (id, p) in enumerate(seeds)
        i = clamp(round(Int, 1 + (p[1]-xs[1])/(xs[2]-xs[1])), 1, nx)
        j = clamp(round(Int, 1 + (p[2]-ys[1])/(ys[2]-ys[1])), 1, ny)
        k = clamp(round(Int, 1 + (p[3]-zs[1])/(zs[2]-zs[1])), 1, nz)
        mask[i,j,k] || continue
        claimed[i,j,k] = id
        push!(path_voxels[id], (i,j,k))
    end

    # frontier[id] = current tip voxel index
    tips = [isempty(path_voxels[id]) ? nothing : path_voxels[id][end]
            for id in 1:n_ch]
    done = falses(n_ch)

    max_iter = 3 * count(mask)
    for _ in 1:max_iter
        all(done) && break

        for id in 1:n_ch
            done[id] && continue
            tip = tips[id]
            tip === nothing && (done[id] = true; continue)

            i, j, k = tip

            # Exit reached?
            if exit_mask[i,j,k]
                done[id] = true; continue
            end

            # Prefer the free neighbour with MAXIMUM dist (lateral / same altitude first).
            # This spreads each channel sideways before ascending toward the exit,
            # producing serpentine coverage rather than direct meridional paths.
            # The channel is only forced toward the exit when all lateral cells are claimed.
            best_nb   = nothing
            best_dist = Int32(-1)
            for (di,dj,dk) in N6
                ii,jj,kk = i+di, j+dj, k+dk
                1<=ii<=nx && 1<=jj<=ny && 1<=kk<=nz || continue
                mask[ii,jj,kk]    || continue
                claimed[ii,jj,kk] == 0 || continue
                d = dist[ii,jj,kk]
                d > best_dist && (best_dist = d; best_nb = (ii,jj,kk))
            end

            if best_nb !== nothing
                # Normal step: claim the best free neighbour
                claimed[best_nb...] = id
                push!(path_voxels[id], best_nb)
                tips[id] = best_nb
            else
                # Blocked: scan ALL own cells to find the free neighbour closest to
                # the exit (minimum dist).  This resumes growth from the most
                # advanced frontier that still has unclaimed space next to it.
                rescue_nb   = nothing
                rescue_dist = typemax(Int32)
                for own in path_voxels[id]
                    oi, oj, ok = own
                    for (di,dj,dk) in N6
                        ii,jj,kk = oi+di, oj+dj, ok+dk
                        1<=ii<=nx && 1<=jj<=ny && 1<=kk<=nz || continue
                        mask[ii,jj,kk]    || continue
                        claimed[ii,jj,kk] == 0 || continue
                        d = dist[ii,jj,kk]
                        if d < rescue_dist
                            rescue_dist = d
                            rescue_nb   = (ii,jj,kk)
                        end
                    end
                end

                if rescue_nb !== nothing
                    claimed[rescue_nb...] = id
                    push!(path_voxels[id], rescue_nb)
                    tips[id] = rescue_nb
                else
                    done[id] = true   # truly stuck (rare)
                end
            end
        end
    end

    # ── 5. Convert voxel sequences to Vec3 polylines ─────────────────────────
    paths = Vector{Vec3}[]
    for id in 1:n_ch
        isempty(path_voxels[id]) && continue
        pts = [Vec3(xs[i], ys[j], zs[k]) for (i,j,k) in path_voxels[id]]
        length(pts) >= 2 && push!(paths, pts)
    end
    println("Paths: $(length(paths))  ($(sum(length(p) for p in paths)) total voxels)")
    return paths
end

# ── Poisson disk helper (local, 3D) ──────────────────────────────────────────
function _poisson_disk_3d(points::Vector{Vec3}, d::Float32; n_max::Int=typemax(Int))
    isempty(points) && return Vec3[]
    invd   = 1f0 / d
    grid   = Dict{NTuple{3,Int32}, Vector{Vec3}}()
    result = Vec3[]
    for p in Random.shuffle(points)
        n_max > 0 && length(result) >= n_max && break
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
    result
end

# ─────────────────────────────────────────────────────────────
# SDF GENERATION FROM PATHS
# ─────────────────────────────────────────────────────────────

"""
    channels_sdf(paths, radius) -> Function (p::Vec3 -> Float32)

Build a SDF for all channels: union of sdf_sweep along each polyligne.
`radius` is the channel cross-section radius (from the CEM).
"""
function channels_sdf(paths::Vector{Vector{Vec3}}, radius::Real)
    r     = Float32(radius)
    valid = filter(path -> length(path) >= 2, paths)
    if length(valid) < length(paths)
        @warn "channels_sdf: $(length(paths) - length(valid)) path(s) with < 2 points dropped"
    end
    isempty(valid) && error("channels_sdf: no valid paths (all have < 2 points)")
    fns = [(p -> sdf_sweep(p, Frames(path), profile_circle(r))) for path in valid]
    return p -> mapreduce(f -> f(p), sdf_union, fns)
end

"""
    apply_channels(volume_sdf, paths, radius) -> Function (p::Vec3 -> Float32)

Subtract cooling channels from `volume_sdf`.
Returns a new SDF function ready to voxelize/export.

## Example
```julia
vol_with_channels = apply_channels(vol, paths, 1.5)
grid, xs, ys, zs  = voxelize(vol_with_channels, bbox_min, bbox_max, 0.3f0)
```
"""
function apply_channels(volume_sdf, paths::Vector{Vector{Vec3}}, radius::Real)
    ch = channels_sdf(paths, radius)
    return p -> sdf_subtract(volume_sdf(p), ch(p))
end
