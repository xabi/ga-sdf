# ============================================================
#  harmonic_paths.jl — Coverage path planning via harmonic maps
# ============================================================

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

    A      = sparse(rows, cols, vals, n, n)
    φ_flat = _harmonic_solve(A, b, n)

    # ── Rebuild 3D field ──────────────────────────────────────────────────────
    φ = fill(NaN, nx, ny, nz)
    for k in 1:nz, j in 1:ny, i in 1:nx
        mask[i, j, k] || continue
        φ[i, j, k] = φ_flat[idx[i, j, k]]
    end
    return φ
end

# ── Harmonic solve dispatch ────────────────────────────────────────────────────

# CPU : LU pour petits systèmes, GMRES (Krylov.jl) pour grands
function _harmonic_solve(A::SparseMatrixCSC, b::Vector{Float64}, n::Int)
    if HAS_CUDA && n >= 20_000
        return _harmonic_solve_cuda(A, b, n)
    end
    alg = n < 20_000 ? LUFactorization() : KrylovJL_GMRES()
    @printf("Harmonic solve : %s  (n=%d)\n",
            n < 20_000 ? "LU CPU" : "GMRES CPU", n)
    LinearSolve.solve(LinearProblem(A, b), alg).u
end

# GPU : transfert A→CuSparseMatrixCSR, b→CuArray, GMRES via Krylov.jl CUDA
if HAS_CUDA
    @eval begin
        function _harmonic_solve_cuda(A, b, n)
            @printf("Harmonic solve : GMRES GPU/CUSPARSE  (n=%d)\n", n)
            A_d = CUDA.CUSPARSE.CuSparseMatrixCSR(A)
            b_d = CUDA.CuArray(b)
            sol = LinearSolve.solve(LinearProblem(A_d, b_d), KrylovJL_GMRES())
            Array(sol.u)
        end
    end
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
    (i0 < 1 || j0 < 1 || k0 < 1 || i0 >= nx || j0 >= ny || k0 >= nz) && return NaN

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
                         spiral_sdf=nothing,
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

            _spiral_src = spiral_sdf !== nothing ? spiral_sdf : project_sdf
            if _spiral_src !== nothing && spiral_strength > 0f0
                ng = _sdf_grad(_spiral_src, q, project_eps)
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

    idx = n == 1 ? [length(pts) ÷ 2 + 1] :
              round.(Int, range(1, length(pts), length=n))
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
# COVERAGE HELPERS
# ─────────────────────────────────────────────────────────────

"""
    _hermite_pts(A, tA, B, tB, n) -> Vector{Vec3}

Cubic Hermite spline from A (tangent tA) to B (tangent tB), sampled at n points.
Tangents are scaled by the chord length so the curve respects the chord-to-arc
ratio typical of tube bends.
"""
function _hermite_pts(A::Vec3, tA::Vec3, B::Vec3, tB::Vec3, n::Int)
    d   = norm(B - A)          # chord length — scales tangent influence
    pts = Vector{Vec3}(undef, n)
    for i in 1:n
        s   = Float32(i - 1) / Float32(n - 1)
        h00 =  2f0*s^3 - 3f0*s^2 + 1f0
        h10 =      s^3 - 2f0*s^2 + s
        h01 = -2f0*s^3 + 3f0*s^2
        h11 =      s^3 -     s^2
        pts[i] = h00 * A + (h10 * d) * tA + h01 * B + (h11 * d) * tB
    end
    pts
end

"""
    _relax_connector!(pts, solid_sdf, obstacle_paths, r; clearance, max_iter, step)

Elastic-band relaxation on connector control points:
- Laplacian smoothing pulls each point towards its two neighbours
- Capsule-repulsion pushes each point away from obstacle channel centrelines
  until centreline-to-centreline distance ≥ `clearance`
- Solid projection clamps each point back inside `solid_sdf < -r`

Endpoints `pts[1]` and `pts[end]` are always fixed.
"""
function _relax_connector!(pts::Vector{Vec3}, solid_sdf,
                            obstacle_paths::Vector{Vector{Vec3}},
                            r::Float32;
                            clearance::Float32  = 2.2f0 * r,
                            max_iter::Int       = 80,
                            step::Float32       = 0.35f0)
    n = length(pts)
    n <= 2 && return

    for _ in 1:max_iter
        for i in 2:(n - 1)
            p = pts[i]

            # 1. Laplacian pull
            smooth = (pts[i - 1] + pts[i + 1]) / 2f0

            # 2. Repulsion: find nearest obstacle capsule point
            dmin   = Inf32
            ndir   = Vec3(0f0, 1f0, 0f0)   # fallback push direction
            for path in obstacle_paths
                for seg in 1:(length(path) - 1)
                    a = path[seg]; b = path[seg + 1]
                    ab  = b - a
                    ab2 = dot(ab, ab)
                    t   = ab2 > 1f-12 ? clamp(dot(p - a, ab) / ab2, 0f0, 1f0) : 0f0
                    c   = a + t * ab
                    d   = norm(p - c)
                    if d < dmin
                        dmin  = d
                        ndir  = d > 1f-6 ? (p - c) / d : Vec3(0f0, 1f0, 0f0)
                    end
                end
            end
            rep = dmin < clearance ? (clearance - dmin) * ndir : Vec3(0f0, 0f0, 0f0)

            # 3. Update
            pts[i] = p + step * (smooth - p) + rep

            # 4. Project back inside solid (keep at least r from surface)
            sval = solid_sdf(pts[i])
            if sval > -r
                # finite-difference gradient of solid SDF → inward direction
                ε  = r * 0.1f0
                gx = solid_sdf(pts[i] + Vec3(ε, 0f0, 0f0)) -
                     solid_sdf(pts[i] - Vec3(ε, 0f0, 0f0))
                gy = solid_sdf(pts[i] + Vec3(0f0, ε, 0f0)) -
                     solid_sdf(pts[i] - Vec3(0f0, ε, 0f0))
                gz = solid_sdf(pts[i] + Vec3(0f0, 0f0, ε)) -
                     solid_sdf(pts[i] - Vec3(0f0, 0f0, ε))
                g  = Vec3(gx, gy, gz)
                gn = norm(g)
                gn > 1f-6 && (pts[i] -= (sval + r) * g / gn)
            end
        end
    end
end

"""
    _match_endpoints(paths_a, paths_b) -> Vector{Tuple{Int,Int}}

Greedy nearest-neighbour matching: each endpoint of `paths_a[i]` is matched
to the nearest unmatched startpoint of `paths_b[j]`.
"""
function _match_endpoints(paths_a::Vector{Vector{Vec3}},
                           paths_b::Vector{Vector{Vec3}})
    used_b = falses(length(paths_b))
    pairs  = Tuple{Int, Int}[]
    for i in 1:length(paths_a)
        A_end  = paths_a[i][end]
        best_j = 0
        best_d = Inf32
        for j in 1:length(paths_b)
            used_b[j] && continue
            d = norm(A_end - paths_b[j][1])
            if d < best_d
                best_d = d; best_j = j
            end
        end
        if best_j > 0
            push!(pairs, (i, best_j))
            used_b[best_j] = true
        end
    end
    pairs
end



"""
Mark every voxel in `mask` that lies within `radius` of any segment in `paths`.
Uses the same per-segment bounding-box iteration as `carve_channels!`.
"""
function _covered_mask(paths::Vector{Vector{Vec3}}, mask::BitArray{3},
                       xs, ys, zs, radius::Float32)
    nx, ny, nz = size(mask)
    cov = falses(nx, ny, nz)
    r   = radius
    for path in paths
        for seg in 1:(length(path) - 1)
            a = path[seg]; b = path[seg + 1]
            ab = b - a; ab2 = dot(ab, ab)
            lo = Vec3(min(a[1],b[1])-r, min(a[2],b[2])-r, min(a[3],b[3])-r)
            hi = Vec3(max(a[1],b[1])+r, max(a[2],b[2])+r, max(a[3],b[3])+r)
            i0 = max(1, searchsortedfirst(xs, lo[1])); i1 = min(nx, searchsortedlast(xs, hi[1]))
            j0 = max(1, searchsortedfirst(ys, lo[2])); j1 = min(ny, searchsortedlast(ys, hi[2]))
            k0 = max(1, searchsortedfirst(zs, lo[3])); k1 = min(nz, searchsortedlast(zs, hi[3]))
            for k in k0:k1, j in j0:j1, i in i0:i1
                mask[i,j,k] || continue
                p = Vec3(xs[i], ys[j], zs[k])
                t = ab2 > 1f-12 ? clamp(dot(p - a, ab) / ab2, 0f0, 1f0) : 0f0
                norm(p - a - t * ab) < r && (cov[i,j,k] = true)
            end
        end
    end
    cov
end

# ─────────────────────────────────────────────────────────────
# PUBLIC API
# ─────────────────────────────────────────────────────────────

"""
    _solve_harmonic_field(volume_sdf, entry_sdf, exit_sdf;
                          bbox_min, bbox_max, resolution,
                          entry_dilate=1, exit_dilate=1)
    -> (φ, xs, ys, zs, mask, entry_mask, exit_mask)

Voxelizes the volume, builds masks, and solves ∇²φ=0.
Reusable when you want to integrate multiple paths from the same field.
"""
function _solve_harmonic_field(volume_sdf, entry_sdf, exit_sdf;
        bbox_min::Vec3, bbox_max::Vec3, resolution::Float32,
        entry_dilate::Int=1, exit_dilate::Int=1)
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

    println("Solving Laplace ∇²φ = 0...")
    φ = harmonic_map(mask, entry_mask, exit_mask)
    println("φ range: $(round(minimum(filter(!isnan, φ)), digits=3)) … $(round(maximum(filter(!isnan, φ)), digits=3))")
    return φ, xs, ys, zs, mask, entry_mask, exit_mask
end

"""
    _integrate_paths_from_seeds(φ, xs, ys, zs, seeds; spiral_sdf, spiral_strength, spiral_dir)
    -> Vector{Vector{Vec3}}

Integrates one RK4 path per seed along ∇φ with optional tangential twist.
`spiral_sdf` is used only for the twist direction — no surface projection is applied.
"""
function _integrate_paths_from_seeds(φ, xs, ys, zs, seeds::Vector{Vec3};
        resolution::Float32 = Float32(xs[2]-xs[1]),
        spiral_sdf = nothing,
        spiral_strength::Float32 = 0f0,
        spiral_dir::Float32 = 1f0,
        max_steps::Int = 10_000)
    paths = [_integrate_path(φ, xs, ys, zs, p;
                             project_sdf    = nothing,
                             spiral_sdf     = spiral_sdf,
                             project_eps    = resolution,
                             spiral_strength = spiral_strength,
                             spiral_dir      = spiral_dir,
                             max_steps       = max_steps) for p in seeds]
    filter(path -> length(path) >= 2, paths)
end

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
    spiral_sdf = nothing,
    spiral_strength::Float32 = 0f0,
    spiral_dir::Float32 = 1f0
)
    println("=== Harmonic coverage paths ===")

    φ, xs, ys, zs, mask, entry_mask, exit_mask = _solve_harmonic_field(
        volume_sdf, entry_sdf, exit_sdf;
        bbox_min=bbox_min, bbox_max=bbox_max, resolution=resolution,
        entry_dilate=entry_dilate, exit_dilate=exit_dilate)

    starts   = _sample_entry_points(entry_mask, mask, xs, ys, zs, n_channels)
    frontier = _entry_frontier_points(entry_mask, mask, xs, ys, zs)

    attempts = 5
    for attempt in 1:attempts
        println("Integrating $(length(starts)) paths... (attempt $attempt/$attempts)")
        paths = [_integrate_path(φ, xs, ys, zs, p;
                                 project_sdf    = project_sdf,
                                 project_level  = project_level,
                                 project_eps    = project_eps,
                                 spiral_sdf     = spiral_sdf,
                                 spiral_strength = spiral_strength,
                                 spiral_dir      = spiral_dir) for p in starts]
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

"""
    recursive_coverage_paths(volume_sdf, entry_sdf, exit_sdf, n_channels, channel_radius;
                              bbox_min, bbox_max, resolution,
                              coverage_threshold, max_depth, ...)
                              -> Vector{Vector{Vec3}}

Boustrophedon recursive coverage: after each harmonic pass the uncovered residual
is identified via capsule-distance voxel marking, and a new Laplace solve routes
additional paths through the remaining material.

Entry/exit directions alternate each depth (boustrophedon zigzag):
- depth 0, 2, 4 … : entry_sdf → exit_sdf
- depth 1, 3, 5 … : exit_sdf  → entry_sdf

Each solve is restricted to `mask & !covered`, so paths naturally fill the gaps
left by previous passes. If the original entry/exit zones no longer intersect the
residual, the boundary of already-covered voxels is used as the new entry.

Stops when `coverage_threshold` fraction of solid voxels is covered or `max_depth`
depths have been completed. Returns all paths from all depths as a flat list.

## Parameters
- `channel_radius`       : channel radius used for coverage accounting (Float32)
- `coverage_threshold`   : stop when this fraction [0,1] of voxels is covered (default 0.9)
- `max_depth`            : maximum recursion depth (default 3, so 4 passes total)
- All other kwargs are forwarded to `_integrate_path` (project_sdf, spiral_strength, …)

## Example
    paths = recursive_coverage_paths(vol, entry, exit, 8, 1.5;
                bbox_min = Vec3(-10,-10,-10), bbox_max = Vec3(10,10,10),
                resolution = 0.5f0, coverage_threshold = 0.92f0, max_depth = 4)
    ch_sdf = channels_sdf(paths, 1.5)
"""
function recursive_coverage_paths(
    volume_sdf, entry_sdf, exit_sdf,
    n_channels::Int,
    channel_radius::Real;
    bbox_min::Vec3,
    bbox_max::Vec3,
    resolution::Float32         = 1.0f0,
    coverage_threshold::Float32 = 0.9f0,
    max_depth::Int              = 3,
    connect_depths::Bool        = true,
    connector_samples::Int      = 24,
    connector_iter::Int         = 80,
    connector_relax::Float32    = 0.35f0,
    connector_clearance::Float32 = 1.1f0,
    entry_dilate::Int           = 1,
    exit_dilate::Int            = 1,
    project_sdf                 = nothing,
    project_level::Float32      = 0f0,
    project_eps::Float32        = resolution,
    spiral_strength::Float32    = 0f0,
    spiral_dir::Float32         = 1f0
)
    r = Float32(channel_radius)

    # ── Voxelise once ────────────────────────────────────────────────────────
    println("=== Recursive coverage paths — voxelising ===")
    gv, xs, ys, zs = voxelize(volume_sdf, bbox_min, bbox_max, resolution, use_gpu=false)
    ge, _,  _,  _  = voxelize(entry_sdf,  bbox_min, bbox_max, resolution, use_gpu=false)
    gx, _,  _,  _  = voxelize(exit_sdf,   bbox_min, bbox_max, resolution, use_gpu=false)

    mask        = BitArray(gv .< 0)
    entry_mask0 = BitArray((ge .< 0) .& mask)
    exit_mask0  = BitArray((gx .< 0) .& mask)

    entry_dilate > 0 && (entry_mask0 = _dilate_mask(entry_mask0, mask, entry_dilate))
    exit_dilate  > 0 && (exit_mask0  = _dilate_mask(exit_mask0,  mask, exit_dilate))

    println("Volume voxels : $(count(mask))")
    count(entry_mask0) == 0 && error("Entry zone is empty inside volume")
    count(exit_mask0)  == 0 && error("Exit  zone is empty inside volume")

    all_paths  = Vector{Vec3}[]
    covered    = falses(size(mask)...)
    prev_valid = Vector{Vec3}[]   # paths from previous depth (for connectors)

    for depth in 0:max_depth
        residual = mask .& .!covered
        n_res    = count(residual)
        ratio    = 1.0f0 - Float32(n_res) / Float32(count(mask))
        println("Depth $depth: covered $(round(100 * ratio, digits=1))%  ($n_res residual voxels)")

        ratio >= coverage_threshold && (println("  Coverage threshold reached."); break)
        n_res == 0                  && (println("  Residual is empty.");          break)

        # ── Entry / exit for this depth (boustrophedon alternation) ──────────
        if iseven(depth)
            ent = BitArray(entry_mask0 .& residual)
            ext = BitArray(exit_mask0  .& residual)
        else
            ent = BitArray(exit_mask0  .& residual)
            ext = BitArray(entry_mask0 .& residual)
        end

        # Fallback: if original zones don't reach the residual,
        # grow the covered-boundary into the residual as entry.
        if count(ent) == 0 || count(ext) == 0
            println("  Entry/exit don't reach residual — using covered boundary as entry")
            boundary = _dilate_mask(BitArray(covered .& mask), mask, 1) .& residual
            if count(boundary) > 0
                ent = boundary
                ext = iseven(depth) ? BitArray(exit_mask0  .& residual) :
                                      BitArray(entry_mask0 .& residual)
            end
            if count(ent) == 0 || count(ext) == 0
                @warn "Depth $depth: cannot route through residual — stopping early"
                break
            end
        end

        # ── Harmonic solve restricted to residual ────────────────────────────
        println("  Solving Laplace on residual ($(count(residual)) voxels)...")
        φ = harmonic_map(BitArray(residual), ent, ext)

        # ── Integrate paths ──────────────────────────────────────────────────
        starts = _sample_entry_points(ent, BitArray(residual), xs, ys, zs, n_channels)
        paths  = [_integrate_path(φ, xs, ys, zs, p;
                                  project_sdf     = project_sdf,
                                  project_level   = project_level,
                                  project_eps     = project_eps,
                                  spiral_strength = spiral_strength,
                                  spiral_dir      = spiral_dir) for p in starts]
        valid  = filter(path -> length(path) >= 2, paths)

        if isempty(valid)
            @warn "Depth $depth: no valid paths integrated — stopping early"
            break
        end

        println("  +$(length(valid)) path(s) at depth $depth  ($(length(all_paths) + length(valid)) total)")

        # ── Connectors from previous depth to this one ───────────────────────
        if connect_depths && depth > 0 && !isempty(prev_valid)
            println("  Building connectors depth $(depth-1) → $depth...")
            conns = build_connectors(prev_valid, valid, volume_sdf, all_paths,
                                     channel_radius;
                                     n_samples        = connector_samples,
                                     max_iter         = connector_iter,
                                     relax_step       = connector_relax,
                                     clearance_factor = connector_clearance)
            println("    $(length(conns)) connector(s) built")
            append!(all_paths, conns)
            covered .|= _covered_mask(conns, mask, xs, ys, zs, r)
        end

        append!(all_paths, valid)
        covered .|= _covered_mask(valid, mask, xs, ys, zs, r)
        prev_valid = valid
    end

    isempty(all_paths) && error("recursive_coverage_paths: no valid paths produced")
    return all_paths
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
# FIELD COVERAGE — iso-contour following with exit drift
# ─────────────────────────────────────────────────────────────

"""
    field_coverage_paths(hot_surface_sdf, entry_sdf, exit_sdf, n_channels;
                         channel_depth, channel_d, bbox_min, bbox_max,
                         resolution, solid_sdf,
                         progress_weight, spiral_dir, n_steps)
    -> Vector{Vector{Vec3}}

Vector-field surface coverage using iso-contour following with exit drift.

At each point:
  n  = ∇SDF / |∇SDF|                 (surface normal)
  d  = project(∇φ, tangent plane)     (toward exit, on surface)
  l  = spiral_dir * cross(n, d)       (along φ iso-contour, on surface)
  v  = normalize(l + progress_weight * d)

`l` keeps each path along an iso-contour of φ (neither climbing nor
descending), giving maximum lateral coverage before advancing.
`progress_weight * d` is the small drift that eventually carries each
path to the exit.  `spiral_dir` = ±1 flips the rotation direction.

Seeds are placed evenly (by azimuthal angle) along the entry frontier.
Channels are integrated independently — no inter-channel coupling.
"""
function field_coverage_paths(
    hot_surface_sdf,
    entry_sdf,
    exit_sdf,
    n_channels  :: Int;
    channel_depth    :: Float32,
    channel_d        :: Float32,
    bbox_min         :: Vec3,
    bbox_max         :: Vec3,
    resolution       :: Float32 = 1.0f0,
    solid_sdf               = nothing,
    progress_weight          = 0.15f0,   # Float32 or (p::Vec3) -> Float32
    spiral_dir               = 1.0f0,   # Float32 or (p::Vec3) -> Float32
    n_steps          :: Int     = 8_000,
    entry_dilate     :: Int     = 0,
    exit_dilate      :: Int     = 0,
    shell_sdf_override       = nothing,  # bypass internal shell construction
    project_fn               = nothing,  # custom projection fn(p::Vec3) -> Vec3; overrides _project_to_level!
    project_fn_builder       = nothing,  # (φ, xs, ys, zs) -> (p::Vec3 -> Vec3); built after harmonic solve
)
    println("=== Field coverage paths ===")

    # ── 1. Shell mask + harmonic map ─────────────────────────────────────────
    shell_half = max(channel_d * 0.6f0, resolution * 1.1f0)
    shell_sdf  = if shell_sdf_override !== nothing
        shell_sdf_override
    elseif solid_sdf !== nothing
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

    entry_dilate > 0 && (entry_mask = _dilate_mask(entry_mask, mask, entry_dilate))
    exit_dilate  > 0 && (exit_mask  = _dilate_mask(exit_mask,  mask, exit_dilate))

    count(mask)       == 0 && error("Shell is empty")
    count(entry_mask) == 0 && error("Entry zone is empty inside shell")
    count(exit_mask)  == 0 && error("Exit zone is empty inside shell")
    println("Shell: $(count(mask)) vox   Entry: $(count(entry_mask))   Exit: $(count(exit_mask))")

    println("Solving Laplace ∇²φ = 0...")
    φ = harmonic_map(mask, entry_mask, exit_mask)

    # project_fn_builder: build φ-aware projection now that the field is available
    if project_fn_builder !== nothing && project_fn === nothing
        project_fn = project_fn_builder(φ, xs, ys, zs)
    end

    # ── 2. Seed entry frontier, project onto iso-surface ─────────────────────
    starts  = _sample_entry_points(entry_mask, mask, xs, ys, zs, n_channels)
    sdf_eps = max(resolution * 0.5f0, 0.2f0)
    starts  = [_project_to_level!(hot_surface_sdf, p, channel_depth, sdf_eps; iters=4)
               for p in starts]
    n_ch = length(starts)

    # ── 3. Velocity: iso-contour following + exit drift (pw = per-path adaptive)
    # spiral_dir may be a scalar Float32 or a function p::Vec3 -> Float32
    _sd_fn = spiral_dir isa Function ? spiral_dir : (p -> Float32(spiral_dir))

    function velocity(p::Vec3, pw_local::Float32)
        # Surface normal
        sn  = _sdf_grad(hot_surface_sdf, p, sdf_eps)
        sn2 = dot(sn, sn)
        sn2 < 1f-12 && return Vec3(0f0, 0f0, 0f0)
        n = sn / sqrt(sn2)

        # ∇φ projected onto tangent plane
        g  = _grad_at(φ, xs, ys, zs, p)
        gv = Vec3(Float32(g[1]), Float32(g[2]), Float32(g[3]))
        d  = gv - dot(gv, n) * n
        dn = norm(d)
        dn < 1f-10 && return Vec3(0f0, 0f0, 0f0)
        d = d / dn

        # Lateral: cross(n, d) → follows iso-contour of φ on the surface
        sd = _sd_fn(p)
        l = sd * Vec3(n[2]*d[3] - n[3]*d[2],
                      n[3]*d[1] - n[1]*d[3],
                      n[1]*d[2] - n[2]*d[1])

        v  = l + pw_local * d
        vn = norm(v)
        vn < 1f-10 ? Vec3(0f0, 0f0, 0f0) : v / vn
    end

    # ── 4. Independent RK4 integration with adaptive progress weight ──────────
    dt           = resolution * 0.4f0
    pos          = copy(starts)
    paths        = [[p] for p in starts]
    done         = falses(n_ch)
    exit_thr     = 0.95f0
    max_pts      = n_steps   # outer loop is the sole length limit
    target_depth = channel_depth + shell_half * 0.3f0
    _do_project  = project_fn !== nothing ? project_fn :
                   (p -> _project_to_level!(hot_surface_sdf, p, target_depth, sdf_eps))

    # Adaptive pw: boost x1.5 when stagnating, recover toward base when progressing.
    # Cap at 0.5 to avoid RK4 steps overshooting outside the shell.
    _pw_fn       = progress_weight isa Function ? progress_weight : (p -> Float32(progress_weight))
    pw_eff       = [_pw_fn(starts[i]) for i in 1:n_ch]
    φ_check      = fill(0f0, n_ch)   # φ snapshot at last stall check
    stall_every  = max(50, n_steps ÷ 100)   # check interval (steps)
    pw_max       = 0.5f0

    for step in 1:n_steps
        all(done) && break

        # Stall check: every stall_every steps, compare φ progress
        if step % stall_every == 0
            for i in 1:n_ch
                done[i] && continue
                φi = _φ_at(φ, xs, ys, zs, pos[i])
                φi = isnan(φi) ? 0f0 : Float32(φi)
                if φi - φ_check[i] < 0.01f0          # less than 1% progress → stalling
                    pw_eff[i] = min(pw_max, pw_eff[i] * 1.5f0)
                else                                   # good progress → relax toward base
                    pw_eff[i] = max(_pw_fn(pos[i]), pw_eff[i] * 0.8f0)
                end
                φ_check[i] = φi
            end
        end

        for i in 1:n_ch
            done[i] && continue
            φi = _φ_at(φ, xs, ys, zs, pos[i])
            φi = isnan(φi) ? 0f0 : Float32(φi)
            (φi >= exit_thr || length(paths[i]) >= max_pts) && (done[i] = true; continue)

            k1 = velocity(pos[i], pw_eff[i])
            k2 = velocity(pos[i] + 0.5f0*dt*k1, pw_eff[i])
            k3 = velocity(pos[i] + 0.5f0*dt*k2, pw_eff[i])
            k4 = velocity(pos[i] +       dt*k3,  pw_eff[i])
            p_new = pos[i] + (dt/6f0)*(k1 + 2f0*k2 + 2f0*k3 + k4)

            p_new = _do_project(p_new)
            φ_new = _φ_at(φ, xs, ys, zs, p_new)

            if isnan(φ_new)
                for scale in (0.5f0, 0.25f0, 0.1f0)
                    p_try = pos[i] + scale * (p_new - pos[i])
                    p_try = _do_project(p_try)
                    φ_try = _φ_at(φ, xs, ys, zs, p_try)
                    if !isnan(φ_try); p_new = p_try; φ_new = φ_try; break; end
                end
                isnan(φ_new) && continue
            end

            pos[i] = p_new
            push!(paths[i], p_new)
        end
    end

    valid   = filter(p -> length(p) >= 2, paths)
    φ_final = [round(Float64(_φ_at(φ, xs, ys, zs, p[end])), digits=3) for p in valid]
    println("Paths: $(length(valid))  φ_final: $(join(φ_final, ", "))")
    return valid
end

# ─────────────────────────────────────────────────────────────
# VORONOI SURFACE COVERAGE
# ─────────────────────────────────────────────────────────────

# Note: voronoi_coverage_paths was removed — BFS Voronoi growth on thin shell,
# disjoint territory per channel.  Produced too few paths on non-convex geometries
# (e.g. bicone tips) because Poisson-disk seeding was limited by the narrow entry zone.

# The remaining active path methods are :field (harmonic iso-contour) and
# :surface_revolution (parametric helix).

#=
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
    # One-voxel-thick iso-surface: reduces the 3D volume to a 2D surface,
    # which makes the BFS geodesic and much faster.
    shell_half = resolution * 0.55f0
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

    count(mask) == 0 && error("Shell is empty — check hot_surface_sdf / channel_depth")

    # Dilate entry/exit masks so the thin iso-surface always has some overlap
    # (the one-voxel shell may not intersect the entry/exit SDF boundary exactly)
    entry_mask = _dilate_mask(entry_mask, mask, 3)
    exit_mask  = _dilate_mask(exit_mask,  mask, 3)

    count(entry_mask) == 0 && error("Entry zone is empty inside shell (after dilation)")
    count(exit_mask)  == 0 && error("Exit  zone is empty inside shell (after dilation)")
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
=#

# ─────────────────────────────────────────────────────────────
# INTER-DEPTH CONNECTORS
# ─────────────────────────────────────────────────────────────

"""
    build_connectors(paths_a, paths_b, solid_sdf, obstacle_paths, channel_radius;
                     n_samples, max_iter, relax_step, clearance_factor)
    -> Vector{Vector{Vec3}}

Build smooth connector paths from the **endpoints** of `paths_a` to the
**startpoints** of `paths_b`, suitable for linking successive depth-passes of
`recursive_coverage_paths`.

Each connector satisfies three constraints:
1. **Tangent-aligned** at both ends (C¹): leaves `paths_a[i]` along its
   last tangent, arrives at `paths_b[j]` aligned with its first tangent.
2. **No intersection** with `obstacle_paths`: centreline-to-centreline
   clearance ≥ `clearance_factor × 2r` enforced by elastic-band repulsion.
3. **Inside the solid**: every connector point is projected back inside
   `solid_sdf` if the relaxation pushes it outside.

Endpoint matching is greedy nearest-neighbour (endpoint of paths_a[i] →
startpoint of nearest unmatched paths_b[j]).

## Parameters
- `n_samples`        : number of points along each Hermite spline (default 24)
- `max_iter`         : elastic-band iterations (default 80)
- `relax_step`       : Laplacian pull weight per iteration (default 0.35)
- `clearance_factor` : centreline clearance as multiple of 2r (default 1.1)

## Example
    all_paths  = recursive_coverage_paths(vol, entry, exit, 8, 1.5; ...)
    # or build depth passes manually and connect them:
    pass0 = coverage_paths(vol, entry, exit, 8; ...)
    pass1 = coverage_paths(residual_vol, exit, entry, 8; ...)
    conns = build_connectors(pass0, pass1, solid_sdf,
                             vcat(pass0, pass1), 1.5)
    all_paths = vcat(pass0, conns, pass1)
    ch_sdf    = channels_sdf(all_paths, 1.5)
"""
function build_connectors(
    paths_a::Vector{Vector{Vec3}},
    paths_b::Vector{Vector{Vec3}},
    solid_sdf,
    obstacle_paths::Vector{Vector{Vec3}},
    channel_radius::Real;
    n_samples::Int          = 24,
    max_iter::Int           = 80,
    relax_step::Float32     = 0.35f0,
    clearance_factor::Float32 = 1.1f0
)
    r         = Float32(channel_radius)
    clearance = clearance_factor * 2f0 * r
    pairs     = _match_endpoints(paths_a, paths_b)

    connectors = Vector{Vec3}[]
    for (i, j) in pairs
        pa = paths_a[i]
        pb = paths_b[j]

        # Tangent directions at junction points
        tA = normalize(pa[end] - pa[end - 1])    # leave along paths_a direction
        tB = normalize(pb[2]   - pb[1])           # arrive aligned with paths_b start

        # Initial Hermite spline
        pts = _hermite_pts(pa[end], tA, pb[1], tB, n_samples)

        # Elastic-band: avoid obstacle channels, stay inside solid
        _relax_connector!(pts, solid_sdf, obstacle_paths, r;
                          clearance = clearance,
                          max_iter  = max_iter,
                          step      = relax_step)

        push!(connectors, pts)
    end

    length(connectors) < length(pairs) &&
        @warn "build_connectors: $(length(pairs) - length(connectors)) connector(s) skipped"

    return connectors
end

# ─────────────────────────────────────────────────────────────
# SDF GENERATION FROM PATHS
# ─────────────────────────────────────────────────────────────

"""
    channels_sdf(paths, profile; up, fixed_up) -> Function (p::Vec3 -> Float32)
    channels_sdf(paths, radius)                -> Function (p::Vec3 -> Float32)

Build a SDF for all channels: union of `sdf_sweep` along each polyline.

- `profile`   : any 2D profile `(x,y) -> Float32` (e.g. `profile_circle`, `profile_figure8`)
- `radius`    : shorthand for `profile_circle(radius)`
- `up`        : hint vector for frame orientation (default Z)
- `fixed_up`  : if `true`, rebuild each frame from scratch using `up` (look-at style).
                Use for helical paths where parallel transport would rotate the cross-section.
"""
function channels_sdf(paths::Vector{Vector{Vec3}}, profile;
                      up::Vec3=Vec3(0f0, 0f0, 1f0),
                      fixed_up::Bool=false)
    valid = filter(path -> length(path) >= 2, paths)
    if length(valid) < length(paths)
        @warn "channels_sdf: $(length(paths) - length(valid)) path(s) with < 2 points dropped"
    end
    isempty(valid) && error("channels_sdf: no valid paths (all have < 2 points)")
    fns = [(p -> sdf_sweep(p, Frames(path; up=up, fixed_up=fixed_up), profile)) for path in valid]
    return p -> mapreduce(f -> f(p), sdf_union, fns)
end

channels_sdf(paths::Vector{Vector{Vec3}}, radius::Real; kw...) =
    channels_sdf(paths, profile_circle(Float32(radius)); kw...)

# Tapered cross-section: profile_fn(z::Float64) → profile (x,y)->Float32.
# Builds one Frames per full path (like channels_sdf) but pre-computes a different
# profile closure per waypoint so the cross-section varies along the path.
function channels_sdf_tapered(paths::Vector{Vector{Vec3}}, profile_fn;
                               up::Vec3=Vec3(0f0,0f0,1f0))
    valid = filter(path -> length(path) >= 2, paths)
    isempty(valid) && error("channels_sdf_tapered: no valid paths")
    fns = map(valid) do path
        fr    = Frames(path; up=up, fixed_up=true)
        profs = [profile_fn(Float64(motor_origin(M)[3])) for M in fr.motors]
        let fr=fr, profs=profs
            p -> begin
                sdfs = Vector{Float32}(undef, length(fr.motors))
                for (i, M) in enumerate(fr.motors)
                    lp      = motor_to_local(M, p)
                    sdfs[i] = profs[i](lp[1], lp[2])
                end
                sdf_smooth_union(sdfs, 0.3f0)
            end
        end
    end
    return p -> mapreduce(f -> f(p), sdf_union, fns)
end

