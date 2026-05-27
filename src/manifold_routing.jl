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
# ANNULAR — toric ring at outer surface + tangential trunk tube
# ─────────────────────────────────────────────────────────────

"""
    manifold_annular(trunk, sinks, r_tube) → (torus_inner_sdf, trunk_seg, ring_center, R_ring)

Annular topology: the ring is centred at the **outer surface** of the body.

The torus fluid channel (r = r_tube) extends:
- inward into the body wall, connecting to port positions
- outward beyond the body surface, forming the visible ring channel

A matching solid pipe wall (r = r_tube + wall_t) is added OUTSIDE the body
by the caller (clipped to the exterior so it never re-fills internal channels).

If `solid_sdf` is provided, `R_ring` is determined by a binary search for the
outermost radius still inside the solid, placing the ring centerline at the
body outer surface.

Returns:
- `torus_inner_sdf` : fluid channel SDF (negative inside)
- `trunk_seg`       : (ring_entry, trunk_end) — tangential exit
- `ring_center`     : on-axis centre of the ring
- `R_ring`          : major radius of the torus
"""
function manifold_annular(trunk::Vec3, sinks::Vector{Vec3}, r_tube::Float32;
                          solid_sdf=nothing, wall_margin::Float32=1.0f0,
                          z_ring_offset::Float32=0.0f0,
                          trunk_exit::Union{Vec3,Nothing}=nothing,
                          trunk_exit_dir::Union{Vec3,Nothing}=nothing,
                          wall_t::Float32=0.0f0,
                          coaxial_inner_r::Float32=0.0f0)
    isempty(sinks) && error("manifold_annular: no sinks")

    # Ring center: on axis at mean z of ports + optional offset
    z_mean      = Float32(sum(s[3] for s in sinks) / length(sinks)) + z_ring_offset
    ring_center = Vec3(0f0, 0f0, z_mean)

    # Major radius: at port average radius (where channels actually are).
    # If solid_sdf shows R_geom is outside the body, shrink inward.
    R_geom = Float32(sum(sqrt(s[1]^2 + s[2]^2) for s in sinks) / length(sinks))

    R_ring = if solid_sdf !== nothing
        trunk_xy   = Vec3(trunk[1], trunk[2], 0f0)
        trunk_xy_n = norm(trunk_xy)
        probe_dir  = trunk_xy_n > 1f-6 ? trunk_xy / trunk_xy_n : Vec3(1f0, 0f0, 0f0)
        probe_pt   = r -> solid_sdf(ring_center + Vec3(r * probe_dir[1], r * probe_dir[2], 0f0))
        if probe_pt(R_geom) < 0f0
            R_geom   # already inside solid — use it
        else
            # Shrink inward until inside
            R_lo, R_hi = r_tube, R_geom
            for _ in 1:12
                R_mid = (R_lo + R_hi) / 2f0
                probe_pt(R_mid) < 0f0 ? (R_lo = R_mid) : (R_hi = R_mid)
            end
            R_lo
        end
    else
        R_geom
    end

    # Trunk entry point and tangential exit
    trunk_xy    = Vec3(trunk[1], trunk[2], 0f0)
    trunk_xy_n  = norm(trunk_xy)
    entry_dir   = trunk_xy_n > 1f-6 ? trunk_xy / trunk_xy_n : Vec3(1f0, 0f0, 0f0)
    ring_entry  = ring_center + Vec3(R_ring * entry_dir[1], R_ring * entry_dir[2], 0f0)
    tangent_dir = Vec3(-entry_dir[2], entry_dir[1], 0f0)

    # ── Trunk SDF: IK chain or straight capsule ────────────────────────────────
    # Coaxial mode: trunk fluid is an annulus [coaxial_inner_r, coaxial_inner_r + r_tube]
    # and its solid jacket is an annulus [coaxial_inner_r + r_tube, coaxial_inner_r + r_tube + wall_t].
    coax = coaxial_inner_r > 0f0
    r_fluid_in  = coax ? coaxial_inner_r           : 0f0
    r_fluid_out = coax ? coaxial_inner_r + r_tube  : r_tube
    r_solid_out = r_fluid_out + wall_t

    if trunk_exit !== nothing
        ik_pts          = ik_fabrik(ring_entry, tangent_dir, trunk_exit;
                                    exit_dir=trunk_exit_dir)
        trunk_end       = ik_pts[end]
        pipe_fn         = (r::Float32) -> ik_trunk_sdf(ik_pts, r)
        trunk_sdf_inner = if coax
            let f_out=pipe_fn(r_fluid_out), f_in=pipe_fn(r_fluid_in)
                p::Vec3 -> max(f_out(p), -f_in(p))
            end
        else
            pipe_fn(r_fluid_out)
        end
        elbow_outer     = if coax
            let f_out=pipe_fn(r_solid_out), f_in=pipe_fn(r_fluid_out)
                p::Vec3 -> max(f_out(p), -f_in(p))
            end
        else
            pipe_fn(r_solid_out)
        end
    else
        L_trunk         = R_ring * 0.5f0 + 4f0 * r_tube
        trunk_end       = ring_entry + L_trunk * tangent_dir
        cap_fn          = (r::Float32) -> let A=ring_entry, B=trunk_end, rr=r
            p::Vec3 -> sdf_capsule(p, A, B, rr)
        end
        trunk_sdf_inner = if coax
            let f_out=cap_fn(r_fluid_out), f_in=cap_fn(r_fluid_in)
                p::Vec3 -> max(f_out(p), -f_in(p))
            end
        else
            cap_fn(r_fluid_out)
        end
        elbow_outer     = if coax
            let f_out=cap_fn(r_solid_out), f_in=cap_fn(r_fluid_out)
                p::Vec3 -> max(f_out(p), -f_in(p))
            end
        else
            nothing
        end
    end

    # ── Torus + trunk union (identical structure in both cases) ────────────────
    torus_inner_sdf = let rc=ring_center, R=R_ring, r=r_tube, tsdf=trunk_sdf_inner
        function(p::Vec3)
            q = p - rc
            d_ring = sqrt((sqrt(q[1]^2 + q[2]^2) - R)^2 + q[3]^2) - r
            min(d_ring, tsdf(p))
        end
    end

    return torus_inner_sdf, (ring_entry, trunk_end), ring_center, R_ring, elbow_outer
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
