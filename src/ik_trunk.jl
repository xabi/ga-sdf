# ============================================================
#  ik_trunk.jl — Inverse kinematics (FABRIK) for pipe trunks
#
#  Implements FABRIK (Aristidou & Lasenby 2011) in 3D using
#  PGA R(3,0,1) motors.
#
#  The core step mirrors the 2D PGA version:
#    2D: XL = xlator(A & B, seg_len)   (join → translator motor)
#        P  = XL >>> A                 (sandwich product)
#    3D: T  = Motor(seg_len * normalize(B - A))  (translation motor)
#        P  = apply_motor(T, A)        (same sandwich, 3D)
#
#  After convergence the joint positions are lifted to a Motor
#  chain via _align_rotor, enabling slerp_se3 interpolation and
#  sdf_sweep for smooth pipe rendering.
#
#  Public API:
#    ik_fabrik(anchor, anchor_dir, exit_pt; kwargs) → Vector{Vec3}
#    ik_trunk_sdf(pts, r; smooth_k)                 → SDF closure
# ============================================================

# ─────────────────────────────────────────────────────────────
# CORE — single span FABRIK
# ─────────────────────────────────────────────────────────────

"""
    _fabrik_span(A, B, n_segs, seg_len; anchor_dir, exit_dir, max_iter, tol) → Vector{Vec3}

Solve one FABRIK span: a chain of `n_segs` rigid links of length `seg_len`
rooted at `A` (pinned) and reaching `B` (pinned).

`anchor_dir` constrains the direction of the first segment (entry).
`exit_dir`   constrains the direction of the last segment (exit), symmetric dual.

Each FABRIK step is a PGA translation motor applied via sandwich product:
    T = Motor(seg_len * normalize(target - current))   # pure translation
    new_pos = apply_motor(T, current)                  # = current + seg_len·dir
"""
function _fabrik_span(A::Vec3, B::Vec3,
                      n_segs::Int, seg_len::Float32;
                      anchor_dir::Union{Vec3,Nothing} = nothing,
                      exit_dir::Union{Vec3,Nothing}   = nothing,
                      max_iter::Int = 40,
                      tol::Float32  = 0.2f0)::Vector{Vec3}

    # Initialise along anchor_dir (tangent stub) so FABRIK starts geometrically
    # consistent with the ring exit; falls back to A→B if no direction given.
    init_dir = anchor_dir !== nothing ? normalize(anchor_dir) : normalize(B - A)
    pts = Vector{Vec3}(undef, n_segs + 1)
    for i in 0:n_segs
        pts[i+1] = A + Float32(i) * seg_len * init_dir
    end

    if exit_dir !== nothing && n_segs >= 2
        pts[end-1] = B - seg_len * normalize(exit_dir)
    end

    for _ in 1:max_iter

        # ── Backward pass: pull chain from tip B ──────────────
        pts[end] = B
        if exit_dir !== nothing && n_segs >= 2
            pts[end-1] = B - seg_len * normalize(exit_dir)
        end
        back_end = exit_dir !== nothing ? length(pts)-2 : length(pts)-1
        for i in back_end : -1 : 1
            d = pts[i] - pts[i+1]
            n = norm(d)
            n < 1f-8 && (d = Vec3(0f0, 0f0, 1f0); n = 1f0)
            pts[i] = pts[i+1] + seg_len * (d / n)
        end

        # ── Forward pass: push from root A ────────────────────
        pts[1] = A
        if anchor_dir !== nothing && n_segs >= 2
            pts[2] = A + seg_len * normalize(anchor_dir)
        end
        start_i  = anchor_dir !== nothing ? 3 : 2
        fwd_end  = exit_dir   !== nothing ? length(pts)-2 : length(pts)
        for i in start_i:fwd_end
            d = pts[i] - pts[i-1]
            n = norm(d)
            n < 1f-8 && (d = Vec3(0f0, 0f0, 1f0); n = 1f0)
            pts[i] = pts[i-1] + seg_len * (d / n)
        end
        if exit_dir !== nothing && n_segs >= 2
            pts[end-1] = B - seg_len * normalize(exit_dir)
        end

        norm(pts[end] - B) < tol && break
    end

    pts[end] = B   # snap: guarantee exact endpoint
    return pts
end

# ─────────────────────────────────────────────────────────────
# PUBLIC — multi-waypoint FABRIK solver
# ─────────────────────────────────────────────────────────────

"""
    ik_fabrik(anchor, anchor_dir, exit_pt; kwargs) → Vector{Vec3}

Inverse kinematics (FABRIK) for a pipe trunk.

Solves a single chain from `anchor` (entry direction `anchor_dir`) to
`exit_pt` (exit direction `exit_dir`).

# Keyword arguments
- `n_segs`   : number of links (default 8); more = smoother curve
- `seg_len`  : fixed link length [mm]; 0 = auto from distance / n_segs
- `exit_dir` : direction of last segment (nothing = unconstrained)
- `max_iter` : FABRIK iterations (default 40)
- `tol`      : convergence tolerance [mm] (default 0.2)
"""
function ik_fabrik(anchor::Vec3, anchor_dir::Vec3, exit_pt::Vec3;
                   n_segs::Int                    = 8,
                   seg_len::Float32               = 0f0,
                   exit_dir::Union{Vec3,Nothing}  = nothing,
                   max_iter::Int                  = 40,
                   tol::Float32                   = 0.2f0)::Vector{Vec3}

    span_dist = norm(exit_pt - anchor)
    sl = seg_len > 1f-6 ? seg_len : span_dist / Float32(n_segs)
    ns = max(2, round(Int, span_dist / sl))
    sl = span_dist / Float32(ns)

    return _fabrik_span(anchor, exit_pt, ns, sl;
                        anchor_dir = normalize(anchor_dir),
                        exit_dir   = exit_dir,
                        max_iter   = max_iter,
                        tol        = tol)
end

# ─────────────────────────────────────────────────────────────
# SDF — pipe SDF from IK joint positions
# ─────────────────────────────────────────────────────────────

"""
    ik_trunk_sdf(pts, r; smooth_k) → p::Vec3 → Float32

Build a smooth pipe SDF from FABRIK joint positions.
Uses `sdf_pipe` (smooth union of capsules) at constant radius `r`.
"""
function ik_trunk_sdf(pts::Vector{Vec3}, r::Float32;
                      smooth_k::Float32 = 0.3f0)
    r_fn = mod_constant(r)
    return p::Vec3 -> sdf_pipe(p, pts, r_fn; smooth_k)
end
