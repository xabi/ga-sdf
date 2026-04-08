# ============================================================
#  manifold_routing.jl — Topologies for ManifoldProblem
#
#  All functions return Vector{Tuple{Vec3,Vec3}} — a list of
#  directed segments (from, to) forming the pipe network.
#
#  Public API:
#    manifold_star(trunk, sinks)              → segments
#    manifold_mst(trunk, sinks)              → segments
#    manifold_plenum(trunk, sinks, r_tube)   → (sdf_fn, segments, center, r_coll)
#    manifold_annular(trunk, sinks, r_tube)  → (sdf_fn, segments, ring_center, R_ring)
# ============================================================

# ─────────────────────────────────────────────────────────────
# STAR — direct connection from trunk to each sink
# ─────────────────────────────────────────────────────────────

"""
    manifold_star(trunk, sinks) → Vector{Tuple{Vec3,Vec3}}

Direct star topology: one segment per sink, all originating from trunk.
"""
function manifold_star(trunk::Vec3, sinks::Vector{Vec3})
    return [(trunk, s) for s in sinks]
end

# ─────────────────────────────────────────────────────────────
# MST — Minimum Spanning Tree (Prim's algorithm)
# ─────────────────────────────────────────────────────────────

"""
    manifold_mst(trunk, sinks) → Vector{Tuple{Vec3,Vec3}}

Minimum Spanning Tree topology over trunk + sinks.
Uses Prim's algorithm: O(N²).
Returns directed segments oriented away from trunk.
"""
function manifold_mst(trunk::Vec3, sinks::Vector{Vec3})
    isempty(sinks) && return Tuple{Vec3,Vec3}[]

    # All nodes: trunk first, then sinks
    nodes  = vcat([trunk], sinks)
    n      = length(nodes)
    in_mst = falses(n)
    parent = fill(0, n)       # parent index in MST
    key    = fill(Inf32, n)   # cheapest edge to MST

    key[1]    = 0f0
    in_mst[1] = false

    for _ in 1:n
        # Pick node with minimum key not yet in MST
        u = 0
        best = Inf32
        for v in 1:n
            if !in_mst[v] && key[v] < best
                best = key[v]; u = v
            end
        end
        u == 0 && break
        in_mst[u] = true

        # Update keys of neighbours
        for v in 1:n
            in_mst[v] && continue
            d = norm(nodes[u] - nodes[v])
            if d < key[v]
                key[v]    = d
                parent[v] = u
            end
        end
    end

    # Build segment list, directed away from trunk (node 1)
    # Orient each edge: if parent is "closer to trunk" → parent→child
    # We do a BFS from root to set direction correctly.
    depth = fill(typemax(Int), n)
    depth[1] = 0
    queue = [1]
    while !isempty(queue)
        u = popfirst!(queue)
        for v in 2:n   # skip trunk (index 1 never has a parent edge to follow)
            if parent[v] == u && depth[v] == typemax(Int)
                depth[v] = depth[u] + 1
                push!(queue, v)
            end
        end
    end

    segments = Tuple{Vec3,Vec3}[]
    for v in 2:n
        p = parent[v]
        p == 0 && continue
        # Orient: shallower → deeper (away from trunk)
        if depth[p] <= depth[v]
            push!(segments, (nodes[p], nodes[v]))
        else
            push!(segments, (nodes[v], nodes[p]))
        end
    end

    return segments
end

# ─────────────────────────────────────────────────────────────
# PLENUM — spherical collector + axial trunk tube (carved into solid)
# ─────────────────────────────────────────────────────────────

"""
    manifold_plenum(trunk, sinks, r_tube) → (sdf_fn, segments)

Plenum topology: a spherical collector centered on-axis at the mean z of the
sinks, sized to encompass all port positions, connected to `trunk` by a single
axial tube of radius `r_tube`.

Returns:
- `sdf_fn` : SDF of the plenum cavity (negative inside) — to be subtracted
  from the solid with `carve_sdf!`
- `segments` : [(center, trunk)] for pipe sizing bookkeeping
"""
function manifold_plenum(trunk::Vec3, sinks::Vector{Vec3}, r_tube::Float32;
                         solid_sdf=nothing, wall_margin::Float32=1.0f0)
    isempty(sinks) && error("manifold_plenum: no sinks")

    # Collector center: on axis (x=0, y=0) at mean z of ports
    z_mean  = Float32(sum(s[3] for s in sinks) / length(sinks))
    center  = Vec3(0f0, 0f0, z_mean)

    # Collector radius: encompasses all sinks + margin
    r_geom  = maximum(norm(s - center) for s in sinks) + 1.5f0 * r_tube

    # If solid_sdf provided: shrink sphere until it fits inside the remaining solid.
    # Binary search on r ∈ [r_tube, r_geom]: find largest r such that sphere
    # doesn't carve outside the solid (solid_sdf < 0 at all sphere surface points).
    r_coll = if solid_sdf !== nothing
        # Sample sphere surface at 26 directions and check solid_sdf
        dirs = [Vec3(x,y,z) for x in (-1f0,0f0,1f0) for y in (-1f0,0f0,1f0) for z in (-1f0,0f0,1f0)
                if x != 0f0 || y != 0f0 || z != 0f0]
        dirs = [d / norm(d) for d in dirs]
        r_lo, r_hi = r_tube, r_geom
        for _ in 1:12   # 12 bisection steps → ~0.03% precision
            r_mid = (r_lo + r_hi) / 2f0
            # Sphere must stay at least wall_margin inside the solid at all sample directions
            fits  = all(solid_sdf(center + r_mid * d) < -wall_margin for d in dirs)
            fits ? (r_lo = r_mid) : (r_hi = r_mid)
        end
        r_lo
    else
        r_geom
    end

    # SDF: union of sphere (collector) + capsule (trunk tube)
    sdf_fn = let center=center, r_coll=r_coll, trunk=trunk, r_tube=r_tube
        function(p::Vec3)
            d_sphere = norm(p - center) - r_coll
            ab  = trunk - center
            ab2 = dot(ab, ab)
            t   = ab2 > 1f-12 ? clamp(dot(p - center, ab) / ab2, 0f0, 1f0) : 0f0
            d_tube = norm(p - center - t * ab) - r_tube
            min(d_sphere, d_tube)
        end
    end

    segments = [(center, trunk)]
    return sdf_fn, segments, center, r_coll
end

# ─────────────────────────────────────────────────────────────
# ANNULAR — toroidal collector + radial trunk tube (carved into solid)
# ─────────────────────────────────────────────────────────────

"""
    manifold_annular(trunk, sinks, r_tube) → (sdf_fn, segments, ring_center, R_ring)

Annular topology: a toroidal collector centered on-axis at the mean z of the
sinks, with major radius = mean radial distance of the sinks.  Each sink
connects to its nearest point on the ring.  The trunk connects to the ring
entry point (on the ring at the angle of the trunk, or at 0° if trunk is axial).

Avoids the central axis — compatible with a plenum tube running along the axis.

Returns:
- `sdf_fn`      : SDF of the annular cavity (negative inside)
- `segments`    : [(ring_point, sink), ..., (trunk, ring_entry)] bookkeeping
- `ring_center` : center of the torus (on axis)
- `R_ring`      : major radius of the torus
"""
function manifold_annular(trunk::Vec3, sinks::Vector{Vec3}, r_tube::Float32;
                          solid_sdf=nothing, wall_margin::Float32=1.0f0,
                          z_ring_offset::Float32=0.0f0)
    isempty(sinks) && error("manifold_annular: no sinks")

    # Ring center: on axis at mean z of ports + optional offset
    z_mean      = Float32(sum(s[3] for s in sinks) / length(sinks)) + z_ring_offset
    ring_center = Vec3(0f0, 0f0, z_mean)

    # Major radius: mean radial distance of sinks + tube margin
    R_geom = Float32(sum(sqrt(s[1]^2 + s[2]^2) for s in sinks) / length(sinks)) + 1.5f0 * r_tube

    # If solid_sdf provided: find largest R that keeps the torus inside the solid.
    # Sample torus surface at N angles × top/bottom/inner/outer points.
    # NOTE: the "fits" condition is NOT monotone in R (both small R inside void and
    # large R outside wall fail). Initialize R_lo near R_geom to stay in the valid
    # window near the sinks' mean radius, avoiding the inner void at small R.
    R_ring = if solid_sdf !== nothing
        n_ang = 16
        angles = [Float32(2π * i / n_ang) for i in 0:n_ang-1]
        r_mean_sinks = Float32(sum(sqrt(s[1]^2 + s[2]^2) for s in sinks) / length(sinks))
        R_lo = max(r_tube * 2f0, r_mean_sinks - 2f0 * r_tube)
        R_hi = R_geom
        for _ in 1:12
            R_mid = (R_lo + R_hi) / 2f0
            # Sample 4 meridional points on torus surface per angle
            fits = all(
                solid_sdf(ring_center + Vec3(
                    (R_mid + r_tube * cos(Float32(φ))) * cos(θ),
                    (R_mid + r_tube * cos(Float32(φ))) * sin(θ),
                    r_tube * sin(Float32(φ))
                )) < -wall_margin
                for θ in angles for φ in (0f0, Float32(π/2), Float32(π), Float32(3π/2))
            )
            fits ? (R_lo = R_mid) : (R_hi = R_mid)
        end
        R_lo
    else
        R_geom
    end

    # Trunk entry point on ring: project trunk direction onto XY plane
    trunk_xy = Vec3(trunk[1], trunk[2], 0f0)
    trunk_xy_n = norm(trunk_xy)
    entry_dir = trunk_xy_n > 1f-6 ? trunk_xy / trunk_xy_n : Vec3(1f0, 0f0, 0f0)
    ring_entry = ring_center + Vec3(R_ring * entry_dir[1], R_ring * entry_dir[2], 0f0)

    # SDF: torus + capsule from trunk to ring entry
    sdf_fn = let ring_center=ring_center, R_ring=R_ring, r_tube=r_tube,
                 trunk=trunk, ring_entry=ring_entry
        function(p::Vec3)
            # Torus SDF (centered at ring_center, in XY plane)
            q = p - ring_center
            d_torus = sqrt((sqrt(q[1]^2 + q[2]^2) - R_ring)^2 + q[3]^2) - r_tube
            # Trunk tube: capsule from trunk to ring_entry
            ab  = ring_entry - trunk
            ab2 = dot(ab, ab)
            t   = ab2 > 1f-12 ? clamp(dot(p - trunk, ab) / ab2, 0f0, 1f0) : 0f0
            d_trunk = norm(p - trunk - t * ab) - r_tube
            min(d_torus, d_trunk)
        end
    end

    # Segments: sink → nearest point on ring, plus trunk → ring_entry
    segments = Tuple{Vec3,Vec3}[]
    for s in sinks
        # Nearest point on ring: project s onto XY plane, normalize, scale by R_ring
        sxy = Vec3(s[1], s[2], 0f0)
        sxy_n = norm(sxy)
        dir = sxy_n > 1f-6 ? sxy / sxy_n : Vec3(1f0, 0f0, 0f0)
        ring_pt = ring_center + Vec3(R_ring * dir[1], R_ring * dir[2], 0f0)
        push!(segments, (ring_pt, s))
    end
    push!(segments, (trunk, ring_entry))

    return sdf_fn, segments, ring_center, R_ring
end

# ─────────────────────────────────────────────────────────────
# DOME — flat superellipsoid collector + axial trunk tube
# ─────────────────────────────────────────────────────────────

"""
    manifold_dome(trunk, sinks, r_tube; solid_sdf, wall_margin, e1, e2, aspect)
        → (sdf_fn, segments, center, R_dome)

Dome topology: a flat superellipsoid collector (oblate, wide XY / small Z)
centered on-axis at the mean z of the sinks, connected to `trunk` by an
axial tube.

More compact than a sphere when the solid is flat or disc-like (e.g. a flange).

Parameters:
- `e1`, `e2`  : superellipsoid exponents (default 2/2 = oblate ellipsoid)
- `aspect`    : c/a ratio (Z height relative to XY radius, default 0.3)

Returns:
- `sdf_fn`  : SDF of the dome cavity (negative inside)
- `segments`: [(center, trunk)] for pipe sizing
- `center`  : dome center (on axis)
- `R_dome`  : XY radius of the dome
"""
function manifold_dome(trunk::Vec3, sinks::Vector{Vec3}, r_tube::Float32;
                       solid_sdf=nothing, wall_margin::Float32=1.0f0,
                       e1::Float32=2f0, e2::Float32=2f0, aspect::Float32=0.3f0)
    isempty(sinks) && error("manifold_dome: no sinks")

    # Collector center: on axis at mean z of ports
    z_mean = Float32(sum(s[3] for s in sinks) / length(sinks))
    center = Vec3(0f0, 0f0, z_mean)

    # XY radius: encompasses all sinks + margin
    R_geom = maximum(sqrt(s[1]^2 + s[2]^2) for s in sinks) + 1.5f0 * r_tube

    # Fit inside solid: binary search on R_dome
    n_ang  = 16
    angles = [Float32(2π * i / n_ang) for i in 0:n_ang-1]
    φ_vals = Float32[0, π/4, π/2, 3π/4, π]

    R_dome = if solid_sdf !== nothing
        R_lo, R_hi = r_tube * 2f0, R_geom
        for _ in 1:12
            R_mid = (R_lo + R_hi) / 2f0
            h_mid = R_mid * aspect
            fits  = all(
                solid_sdf(center + Vec3(
                    R_mid * cos(φ) * cos(θ),
                    R_mid * cos(φ) * sin(θ),
                    h_mid * sin(φ))) < -wall_margin
                for θ in angles for φ in φ_vals)
            fits ? (R_lo = R_mid) : (R_hi = R_mid)
        end
        R_lo
    else
        R_geom
    end
    h_dome = R_dome * aspect

    # SDF: superellipsoid (oblate) + trunk capsule
    sdf_fn = let center=center, R_dome=R_dome, h_dome=h_dome, e1=e1, e2=e2,
                 trunk=trunk, r_tube=r_tube
        function(p::Vec3)
            q      = p - center
            d_dome = sdf_superellipsoid(q, R_dome, R_dome, h_dome, e1, e2)
            ab     = trunk - center
            ab2    = dot(ab, ab)
            t      = ab2 > 1f-12 ? clamp(dot(p - center, ab) / ab2, 0f0, 1f0) : 0f0
            d_tube = norm(p - center - t * ab) - r_tube
            min(d_dome, d_tube)
        end
    end

    segments = [(center, trunk)]
    return sdf_fn, segments, center, R_dome
end
