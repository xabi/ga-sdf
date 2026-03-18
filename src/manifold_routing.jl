# ============================================================
#  manifold_routing.jl — Topologies for ManifoldProblem
#
#  All functions return Vector{Tuple{Vec3,Vec3}} — a list of
#  directed segments (from, to) forming the pipe network.
#
#  Public API:
#    manifold_star(trunk, sinks)          → segments
#    manifold_mst(trunk, sinks)           → segments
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
