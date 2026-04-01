# ============================================================
#  cem_wiring.jl — Tube wire routing between two ports
#  Hermite cubic spline : position + tangent at each end.
#  Exit point is searched automatically on a face to avoid
#  collisions with obstacle paths.
# ============================================================

using Printf
using Meshing: isosurface, MarchingCubes
using GeometryBasics: Point3f, TriangleFace, Mesh, faces
using FileIO: save
import GaSdf

_wiring_path_length(path::Vector{Vec3}) = sum(
    let d = path[i+1] - path[i]; sqrt(d[1]^2 + d[2]^2 + d[3]^2) end
    for i in 1:length(path)-1; init=0.0)

# ── Helpers ───────────────────────────────────────────────────────────────────

_wv3cross(a::Vec3, b::Vec3) = Vec3(
    a[2]*b[3] - a[3]*b[2],
    a[3]*b[1] - a[1]*b[3],
    a[1]*b[2] - a[2]*b[1])

_wv3norm(v::Vec3) = sqrt(v[1]^2 + v[2]^2 + v[3]^2)

_wv3normalize(v::Vec3) = let n = _wv3norm(v); n > 1f-10 ? v/n : Vec3(1f0,0f0,0f0) end

# Minimum distance from point p to polyline segment i→i+1
function _min_dist_to_paths(p::Vec3, obstacles::Vector{Vector{Vec3}})
    min_d = Inf32
    for path in obstacles
        for i in 1:length(path)-1
            a = path[i]; b = path[i+1]
            ab = b - a
            len2 = ab[1]^2 + ab[2]^2 + ab[3]^2
            if len2 < 1f-10
                d = _wv3norm(p - a)
            else
                t = clamp(((p[1]-a[1])*ab[1] + (p[2]-a[2])*ab[2] + (p[3]-a[3])*ab[3]) / len2,
                          0f0, 1f0)
                q = a + t * ab
                d = _wv3norm(p - q)
            end
            min_d = min(min_d, d)
        end
    end
    min_d
end

# Find best exit point on face circle avoiding obstacles (N_cand candidates)
function _find_free_exit(face_center::Vec3, face_normal::Vec3, face_radius::Float32,
                         obstacles::Vector{Vector{Vec3}}, N_cand::Int = 36)
    n = _wv3normalize(face_normal)
    # Orthonormal basis on face plane
    ref = abs(n[1]) < 0.9f0 ? Vec3(1f0,0f0,0f0) : Vec3(0f0,1f0,0f0)
    u   = _wv3normalize(_wv3cross(n, ref))
    v   = _wv3cross(n, u)

    best_p = face_center + face_radius * u
    best_d = -1f0

    for k in 0:N_cand-1
        θ = Float32(k) * 2f0 * π / Float32(N_cand)
        p_cand = face_center + face_radius * (cos(θ)*u + sin(θ)*v)
        d = isempty(obstacles) ? Inf32 : _min_dist_to_paths(p_cand, obstacles)
        if d > best_d
            best_d = d
            best_p = p_cand
        end
    end

    return best_p, best_d
end

# ─────────────────────────────────────────────────────────────
# PROBLEM
# ─────────────────────────────────────────────────────────────

"""
    WiringProblem(p_start, t_start,
                  face_center, face_normal, face_radius,
                  profile, r_bound; kwargs...)

Smooth tube from a port to the best free point on an exit face.

**Positional:**
- `p_start`      : start position [mm]
- `t_start`      : start tangent (unit, outward)
- `face_center`  : centre of the exit face [mm]
- `face_normal`  : outward normal of the exit face (unit)
- `face_radius`  : search radius on the exit face [mm] (0 → use face_center directly)
- `profile`      : 2-D profile `(x,y)::Float32 → Float32`
- `r_bound`      : bounding radius of profile [mm]

**Keywords:**
- `obstacles`      : `Vector{Vector{Vec3}}` of paths to avoid (default [])
- `solid`          : host body SDF for carving (`nothing` = free-space)
- `bbox_min/max`   : bounding box for rendering [mm]
- `resolution`     : path + render step [mm]  (default 0.5)
- `tangent_scale`  : Hermite curve width = scale × |p_end − p_start| (default 0.5)
"""
struct WiringProblem <: CEMProblem
    p_start       :: Vec3
    t_start       :: Vec3
    face_center   :: Vec3
    face_normal   :: Vec3
    face_radius   :: Float32
    profile       :: Any
    r_bound       :: Float32
    obstacles     :: Vector{Vector{Vec3}}
    solid         :: Any
    bbox_min      :: Vec3
    bbox_max      :: Vec3
    resolution    :: Float32
    tangent_scale :: Float32
end

function WiringProblem(
        p_start     :: Vec3, t_start     :: Vec3,
        face_center :: Vec3, face_normal :: Vec3, face_radius :: Real,
        profile, r_bound :: Real;
        obstacles     :: Vector{Vector{Vec3}} = Vector{Vec3}[],
        solid         = nothing,
        bbox_min      :: Vec3 = Vec3(-1f3,-1f3,-1f3),
        bbox_max      :: Vec3 = Vec3( 1f3, 1f3, 1f3),
        resolution    :: Real = 0.5,
        tangent_scale :: Real = 0.5)
    nn(v) = _wv3normalize(v)
    WiringProblem(p_start, nn(t_start), face_center, nn(face_normal), Float32(face_radius),
                  profile, Float32(r_bound), obstacles,
                  solid, bbox_min, bbox_max,
                  Float32(resolution), Float32(tangent_scale))
end

# ─────────────────────────────────────────────────────────────
# SOLUTION
# ─────────────────────────────────────────────────────────────

struct WiringSolution <: CEMSolution
    problem    :: WiringProblem
    path       :: Vector{Vec3}
    p_end      :: Vec3           # chosen exit point on face
    sdf_tube   :: Any
    sdf_carved :: Any
    bbox_min   :: Vec3
    bbox_max   :: Vec3
    resolution :: Float32
end

GaSdf.geometry_sdf(s::WiringSolution)    = s.sdf_carved
GaSdf.remaining_solid(s::WiringSolution) = s.sdf_carved
GaSdf.bbox(s::WiringSolution)            = (s.bbox_min, s.bbox_max)
GaSdf.physics(s::WiringSolution)         = (L_mm = _wiring_path_length(s.path),)

# ─────────────────────────────────────────────────────────────
# SOLVE  —  Hermite cubic spline
# ─────────────────────────────────────────────────────────────

"""
Hermite cubic basis:  p(t) with t ∈ [0,1]
  h00 =  2t³ − 3t² + 1      (blends p0)
  h10 =   t³ − 2t² + t      (blends m0, scaled tangent)
  h01 = −2t³ + 3t²           (blends p1)
  h11 =   t³ −  t²           (blends m1, scaled tangent)
"""
function _hermite(p0::Vec3, m0::Vec3, p1::Vec3, m1::Vec3, t::Float32)
    t2 = t*t; t3 = t2*t
    h00 =  2f0*t3 - 3f0*t2 + 1f0
    h10 =       t3 - 2f0*t2 + t
    h01 = -2f0*t3 + 3f0*t2
    h11 =       t3 -      t2
    h00*p0 + h10*m0 + h01*p1 + h11*m1
end

function solve(prob::WiringProblem; verbose::Bool=true)
    p0 = prob.p_start

    # Find exit point on face (best angle avoiding obstacles)
    p1, free_d = if prob.face_radius > 1f-3
        _find_free_exit(prob.face_center, prob.face_normal, prob.face_radius, prob.obstacles)
    else
        prob.face_center, Inf32
    end
    t_end = prob.face_normal   # wire arrives along face normal

    d  = _wv3norm(p1 - p0)
    scale = prob.tangent_scale * d
    m0    =  prob.t_start * scale
    m1    = -t_end        * scale   # negate: t_end is outward, we arrive INTO it

    # Arc-length estimation
    n_est   = max(10, ceil(Int, d * 3f0 / prob.resolution))
    arc_len = sum(begin
        ta = Float32(i-1) / Float32(n_est)
        tb = Float32(i)   / Float32(n_est)
        pa = _hermite(p0, m0, p1, m1, ta)
        pb = _hermite(p0, m0, p1, m1, tb)
        _wv3norm(pb - pa)
    end for i in 1:n_est)

    n_steps = max(4, ceil(Int, arc_len / prob.resolution))
    path    = Vector{Vec3}(undef, n_steps + 1)
    for i in 0:n_steps
        path[i+1] = _hermite(p0, m0, p1, m1, Float32(i)/Float32(n_steps))
    end

    # SDFs
    sdf_tube = channels_sdf([path], prob.profile)
    sdf_carved = if prob.solid === nothing
        sdf_tube
    else
        let s=prob.solid, ch=sdf_tube
            p::Vec3 -> sdf_subtract(Float32(s(p)), ch(p))
        end
    end

    # Bbox
    pad = prob.r_bound + 2f0
    q0 = path[1]
    bmin = Vec3(q0[1]-pad, q0[2]-pad, q0[3]-pad)
    bmax = Vec3(q0[1]+pad, q0[2]+pad, q0[3]+pad)
    for q in path
        bmin = Vec3(min(bmin[1],q[1]-pad), min(bmin[2],q[2]-pad), min(bmin[3],q[3]-pad))
        bmax = Vec3(max(bmax[1],q[1]+pad), max(bmax[2],q[2]+pad), max(bmax[3],q[3]+pad))
    end
    default_inf = 999f0
    if prob.solid !== nothing && prob.bbox_min[1] > -default_inf
        bmin = prob.bbox_min
        bmax = prob.bbox_max
    end

    verbose && @printf("WiringProblem: L=%.1f mm  arc=%.1f mm  exit_clearance=%.1f mm  p_end=(%.1f,%.1f,%.1f)\n",
                       _wiring_path_length(path), arc_len, free_d, p1[1], p1[2], p1[3])

    WiringSolution(prob, path, p1, sdf_tube, sdf_carved, bmin, bmax, prob.resolution)
end

# ─────────────────────────────────────────────────────────────
# RENDER
# ─────────────────────────────────────────────────────────────

function render_wire(sol::WiringSolution;
                     prefix     :: String  = "wire",
                     resolution :: Float32 = sol.resolution,
                     output_dir :: String  = "output")
    mkpath(output_dir)
    outfile = joinpath(output_dir, "$(prefix).stl")
    println("\n=== render WiringSolution → $outfile ===")

    p        = sol.problem
    r_bound  = p.r_bound

    if p.solid !== nothing
        grid, xs, ys, zs = voxelize(p.solid, sol.bbox_min, sol.bbox_max, resolution)
        carve_path!(grid, xs, ys, zs, [sol.path], p.profile, r_bound)
    else
        dx = resolution
        xs = range(sol.bbox_min[1], sol.bbox_max[1]; step=dx) |> collect
        ys = range(sol.bbox_min[2], sol.bbox_max[2]; step=dx) |> collect
        zs = range(sol.bbox_min[3], sol.bbox_max[3]; step=dx) |> collect
        grid = fill(r_bound * 2f0, length(xs), length(ys), length(zs))
        paint_path!(grid, xs, ys, zs, [sol.path], p.profile, r_bound)
    end

    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris])
    save(outfile, mesh)
    @printf("  → %s  (%d faces)\n", outfile, length(faces(mesh)))
end
