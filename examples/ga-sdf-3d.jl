# ============================================================
#  ga-sdf-3d.jl — SDF pipeline : voxelisation → Marching Cubes → STL
#
#  Dependencies :
#    pkg> add LinearAlgebra StaticArrays Meshing GeometryBasics FileIO MeshIO
#    pkg> add CUDA                          # optional
#
#  Interactive use :
#    julia> include("ga-sdf-3d.jl")
#    julia> render("trefoil")
#    julia> render("gyroid"; resolution=0.15, use_gpu=false)
# ============================================================

using GaSdf
using Meshing
using GeometryBasics: Point3f, TriangleFace, coordinates, faces
import GeometryBasics
using FileIO
using MeshIO

# ─────────────────────────────────────────────────────────────
# SCENES
# ─────────────────────────────────────────────────────────────

"""Scene 1 : spherical shell with radial holes (centers via GA)."""
function scene_perforated_shell(p::Vec3)
    shell = sdf_subtract(sdf_sphere(p, 10f0), sdf_sphere(p, 8f0))
    cs    = rotational_symmetry_centers(Vec3(0f0,0f0,0f0), 9f0, 8, Bivec3(1f0, 0f0, 0f0))
    holes = sdf_union(Float32[sdf_sphere(p - c, 1.5f0) for c in cs])
    sdf_subtract(shell, holes)
end

"""Scene 2 : capsule lattice connecting geodesic points."""
function scene_geodesic_lattice(p::Vec3)
    radius = 8f0
    r_rod  = 0.5f0
    pts    = radius .* geodesic_centers(20)
    sdfs   = Float32[]
    for i in 1:length(pts), j in (i+1):length(pts)
        norm(pts[i] - pts[j]) < radius * 0.85f0 &&
            push!(sdfs, sdf_capsule(p, pts[i], pts[j], r_rod))
    end
    isempty(sdfs) ? 1f9 : sdf_smooth_union(sdfs, 0.3f0)
end

"""Scene 3 : finite grid of spheres with per-cell varying radius."""
function scene_sphere_grid(p::Vec3)
    s  = Vec3(4f0, 4f0, 4f0)
    id = floor.(p ./ s)
    pr = repeat_finite(p, s, Vec3(-3f0,-3f0,-1f0), Vec3(3f0,3f0,1f0))
    sdf_sphere(pr, 1f0 + 0.4f0*sin(id[1]*1.7f0 + id[2]*2.3f0))
end

"""Scene 4 : trefoil knot — sdf_pipe with a sinusoidal LineModulation."""
function scene_trefoil_knot(p::Vec3)
    n  = 60; sc = 4.0f0
    pts = Vector{Vec3}(undef, n + 1)
    for i in 1:(n + 1)
        t = Float32(2π * (i-1) / n)
        pts[i] = Vec3(sc*(sin(t) + 2f0*sin(2f0*t)),
                      sc*(cos(t) - 2f0*cos(2f0*t)),
                      sc*(-sin(3f0*t)))
    end
    sdf_pipe(p, pts, mod_wave(1.0, 0.35, 3.0); smooth_k=0.4f0)
end

"""Scene 5 : gyroid shell clipped by a sphere."""
scene_gyroid(p::Vec3)         = sdf_intersect(sdf_gyroid(p),         sdf_sphere(p, 10f0))

"""Scene 5b : Schwartz P shell clipped by a sphere."""
scene_schwartz_p(p::Vec3)     = sdf_intersect(sdf_schwartz_p(p),     sdf_sphere(p, 10f0))

"""Scene 5c : Schwartz D shell clipped by a sphere."""
scene_schwartz_d(p::Vec3)     = sdf_intersect(sdf_schwartz_d(p),     sdf_sphere(p, 10f0))

"""Scene 5d : Lidinoid shell clipped by a sphere."""
scene_lidinoid(p::Vec3)       = sdf_intersect(sdf_lidinoid(p),       sdf_sphere(p, 10f0))

"""Scene 5e : radial gyroid shell clipped by a sphere."""
scene_radial_gyroid(p::Vec3)  = sdf_intersect(sdf_radial_gyroid(p),  sdf_sphere(p, 10f0))

"""Scene 6 : three interlocked rings at orthogonal orientations via GA rotors."""
function scene_interlocked_rings(p::Vec3)
    R = 7f0; r = 0.6f0
    d1 = sdf_torus(p, R, r)
    d2 = sdf_torus(apply_rotor(make_rotor(Bivec3(0f0, 1f0, 0f0), Float32(π/2)), p), R, r)
    d3 = sdf_torus(apply_rotor(make_rotor(Bivec3(1f0, 0f0, 0f0), Float32(π/2)), p), R, r)
    sdf_smooth_union(Float32[d1, d2, d3, sdf_sphere(p, 1.8f0)], 0.5f0)
end

"""
Scene 8 : helix with elliptical cross-section via Frames (parallel transport) + sdf_sweep.
The path is a 3-turn helix; the cross-section is an ellipse oriented by the moving frame.
"""
function scene_helix_sweep(p::Vec3)
    n = 120; turns = 3; R = 6f0; H = 10f0
    pts = [Vec3(R*cos(Float32(2π*turns*i/n)),
                R*sin(Float32(2π*turns*i/n)),
                H*(Float32(i)/n - 0.5f0)) for i in 0:n]
    sdf_sweep(p, pts_to_motors(pts), profile_ellipse(1.5, 0.7))
end

"""
Scene 9 : figure-8 knot with rectangular cross-section via Frames + sdf_sweep.
The figure-8 knot is a parametric curve; sdf_pipe with mod_smooth for comparison.
"""
function scene_figure8_sweep(p::Vec3)
    n  = 100; sc = 5f0
    pts = [let t = Float32(2π * i / n)
               Vec3(sc*(sin(t) + 2f0*sin(2f0*t)),
                    sc*(cos(t) - 2f0*cos(2f0*t)),
                    sc*(-sin(3f0*t))) end for i in 0:n]
    sdf_sweep(p, pts_to_motors(pts; up=Vec3(0f0,0f0,1f0)), profile_rect(0.8, 1.4))
end

"""Scene 13 : superformula + polygon profiles swept along a helix."""
function scene_profiles(p::Vec3)
    n = 80; turns = 2; R = 5f0; H = 8f0
    pts = [Vec3(R*cos(Float32(2π*turns*i/n)),
                R*sin(Float32(2π*turns*i/n)),
                H*(Float32(i)/n - 0.5f0)) for i in 0:n]
    F = pts_to_motors(pts)
    compose(
        place(q -> sdf_sweep(q, F, profile_superformula(5, 2, 7, 7, 1.2)), Vec3(-13f0,0f0,0f0)),
        place(q -> sdf_sweep(q, F, profile_polygon(6, 1.2)),                Vec3(  0f0,0f0,0f0)),
        place(q -> sdf_sweep(q, F, profile_superformula(8, 1, 8, 8, 1.2)), Vec3( 13f0,0f0,0f0)),
    )(p)
end

"""Scene 10 : vase via sdf_revolve — r(z) = 2 + 1.5·sin(z·0.6)."""
function scene_vase(p::Vec3)
    wall = 0.25f0
    outer = sdf_revolve(p, (r, z) -> r - (2f0 + 1.5f0*sin(z*0.6f0)))
    inner = sdf_revolve(p, (r, z) -> r - (2f0 + 1.5f0*sin(z*0.6f0) - wall))
    bottom = p[3] + 6f0                       # close the base
    sdf_subtract(sdf_intersect(outer, bottom), inner)
end

"""Scene 11 : superellipsoid showcase — three shapes side by side."""
function scene_superellipsoids(p::Vec3)
    compose(
        place(q -> sdf_superellipsoid(q, 4f0, 4f0, 4f0, 0.5f0, 0.5f0), Vec3(-11f0, 0f0, 0f0)),  # spiky
        place(q -> sdf_superellipsoid(q, 4f0, 3f0, 5f0, 2.0f0, 1.0f0), Vec3(  0f0, 0f0, 0f0)),  # pillow
        place(q -> sdf_superellipsoid(q, 4f0, 4f0, 4f0, 3.5f0, 3.5f0), Vec3( 11f0, 0f0, 0f0)),  # cube-ish
    )(p)
end

"""Scene 12 : pipe segment elbow — 90° bent pipe + lens cap via sdf_lens."""
function scene_elbow(p::Vec3)
    pipe = sdf_pipe_segment(p, 5f0, 0.8f0, Float32(π/2))
    cap1 = sdf_lens(in_frame(p, LocalFrame(Vec3( 5f0, 0f0, 0f0), Vec3(1f0,0f0,0f0))), 0.8f0, 0.4f0)
    cap2 = sdf_lens(in_frame(p, LocalFrame(Vec3( 0f0, 5f0, 0f0), Vec3(0f0,1f0,0f0))), 0.8f0, 0.4f0)
    sdf_smooth_union(Float32[pipe, cap1, cap2], 0.3f0)
end

"""Scene 14 : 4-turn helical coil (spring)."""
scene_helix_coil(p::Vec3) = sdf_helix(p, 5f0, 0.4f0, 2f0, 4f0; n_seg=30)

"""Scene 15 : external thread column."""
scene_thread(p::Vec3) = sdf_thread(p, 3f0, 1.2f0, 0.3f0, 10f0)

"""Scene 16 : diamond-knurled grip cylinder."""
scene_knurl(p::Vec3) = sdf_knurl(p, 4f0, 7f0, 0.22f0, 28, 14)

"""Scene 17 : smooth B-spline tube — S-curve path via bspline_pts."""
function scene_bspline_tube(p::Vec3)
    ctrl = [Vec3(-8f0, 0f0, -6f0), Vec3(-8f0, 0f0, -6f0),
            Vec3(-4f0, 4f0, -3f0), Vec3( 0f0,-4f0,  0f0),
            Vec3( 4f0, 4f0,  3f0), Vec3( 8f0, 0f0,  6f0),
            Vec3( 8f0, 0f0,  6f0)]
    pts = bspline_pts(ctrl, 120)
    sdf_sweep(p, pts_to_motors(pts), profile_ellipse(1.0f0, 0.6f0))
end

"""Scene 18 : mechanical showcase — thread + knurl + coil arranged via GA."""
function scene_mechanical(p::Vec3)
    centers = rotational_symmetry_centers(Vec3(0f0,0f0,0f0), 18f0, 3, Bivec3(0f0,0f0,1f0))
    compose(
        place(scene_helix_coil, centers[1]),
        place(scene_thread,     centers[2]),
        place(scene_knurl,      centers[3]),
    )(p)
end

"""Scene 7 : 4 scenes arranged in a circle via GA rotational_symmetry_centers."""
function scene_showcase(p::Vec3)
    centers = rotational_symmetry_centers(Vec3(0f0,0f0,0f0), 26f0, 4, Bivec3(0f0,0f0,1f0))
    compose(
        place(scene_trefoil_knot,      centers[1]),
        place(scene_gyroid,            centers[2]),
        place(scene_interlocked_rings, centers[3]),
        place(scene_perforated_shell,  centers[4]),
    )(p)
end

# ─────────────────────────────────────────────────────────────
# MARCHING CUBES → STL
# ─────────────────────────────────────────────────────────────

function export_stl(grid, xs, ys, zs, filename::String)
    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = GeometryBasics.Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris]
    )
    save(filename, mesh)
    println("STL exported : $filename  ($(length(coordinates(mesh))) vertices, $(length(faces(mesh))) faces)")
end

# ─────────────────────────────────────────────────────────────
# MAIN PIPELINE
# ─────────────────────────────────────────────────────────────

"""
    run_pipeline(scene_fn, output; bbox_min, bbox_max, resolution, use_gpu)

Full pipeline : SDF → voxels → Marching Cubes → STL.
"""
function run_pipeline(
    scene_fn,
    output::String      = "output.stl";
    bbox_min::Vec3      = Vec3(-15f0, -15f0, -15f0),
    bbox_max::Vec3      = Vec3( 15f0,  15f0,  15f0),
    resolution::Float32 = 0.5f0,
    use_gpu::Bool       = true
)
    println("\n=== SDF + GA R³ → STL Pipeline ===")
    println("Volume     : $bbox_min → $bbox_max mm")
    println("Resolution : $resolution mm")
    t0 = time()
    grid, xs, ys, zs = voxelize(scene_fn, bbox_min, bbox_max, resolution; use_gpu=use_gpu)
    println("Voxelization   : $(round(time()-t0, digits=2))s")
    t1 = time()
    export_stl(grid, xs, ys, zs, output)
    println("Marching Cubes : $(round(time()-t1, digits=2))s")
    println("Total          : $(round(time()-t0, digits=2))s")
end

# ─────────────────────────────────────────────────────────────
# INTERACTIVE ENTRY POINT
# ─────────────────────────────────────────────────────────────

const SCENES = Dict(
    "trefoil"  => (scene_trefoil_knot,       Vec3(-14f0,-14f0, -6f0), Vec3( 14f0,  14f0,  6f0)),
    "gyroid"        => (scene_gyroid,         Vec3(-12f0,-12f0,-12f0), Vec3(12f0, 12f0, 12f0)),
    "schwartz_p"    => (scene_schwartz_p,     Vec3(-12f0,-12f0,-12f0), Vec3(12f0, 12f0, 12f0)),
    "schwartz_d"    => (scene_schwartz_d,     Vec3(-12f0,-12f0,-12f0), Vec3(12f0, 12f0, 12f0)),
    "lidinoid"      => (scene_lidinoid,       Vec3(-12f0,-12f0,-12f0), Vec3(12f0, 12f0, 12f0)),
    "radial_gyroid" => (scene_radial_gyroid,  Vec3(-12f0,-12f0,-12f0), Vec3(12f0, 12f0, 12f0)),
    "rings"    => (scene_interlocked_rings,  Vec3(-10f0,-10f0,-10f0), Vec3( 10f0,  10f0, 10f0)),
    "shell"    => (scene_perforated_shell,   Vec3(-15f0,-15f0,-15f0), Vec3( 15f0,  15f0, 15f0)),
    "lattice"  => (scene_geodesic_lattice,   Vec3(-12f0,-12f0,-12f0), Vec3( 12f0,  12f0, 12f0)),
    "grid"     => (scene_sphere_grid,        Vec3(-14f0,-14f0, -6f0), Vec3( 14f0,  14f0,  6f0)),
    "showcase"      => (scene_showcase,       Vec3(-42f0,-42f0,-16f0), Vec3( 42f0,  42f0, 16f0)),
    "helix"         => (scene_helix_sweep,    Vec3( -9f0, -9f0, -7f0), Vec3(  9f0,   9f0,  7f0)),
    "figure8"       => (scene_figure8_sweep,  Vec3(-14f0,-14f0, -6f0), Vec3( 14f0,  14f0,  6f0)),
    "vase"          => (scene_vase,           Vec3( -6f0, -6f0,-10f0), Vec3(  6f0,   6f0,  6f0)),
    "superellipso"  => (scene_superellipsoids,Vec3(-18f0,-8f0,  -8f0), Vec3( 18f0,   8f0,  8f0)),
    "elbow"         => (scene_elbow,          Vec3( -8f0,-8f0,  -3f0), Vec3(  8f0,   8f0,  3f0)),
    "profiles"      => (scene_profiles,       Vec3(-22f0,-9f0,  -6f0), Vec3( 22f0,   9f0,  6f0)),
    "coil"          => (scene_helix_coil,     Vec3( -8f0,-8f0,  -6f0), Vec3(  8f0,   8f0,  6f0)),
    "thread"        => (scene_thread,         Vec3( -6f0,-6f0,  -7f0), Vec3(  6f0,   6f0,  7f0)),
    "knurl"         => (scene_knurl,          Vec3( -7f0,-7f0,  -5f0), Vec3(  7f0,   7f0,  5f0)),
    "bspline"       => (scene_bspline_tube,   Vec3(-12f0,-8f0,  -8f0), Vec3( 12f0,   8f0,  8f0)),
    "mechanical"    => (scene_mechanical,     Vec3(-28f0,-28f0,-10f0), Vec3( 28f0,  28f0, 10f0)),
)

"""
    render(scene; resolution, output, use_gpu)

Available scenes : $(join(sort(collect(keys(SCENES))), ", "))

  render("trefoil")
  render("gyroid";  resolution=0.15)
  render("rings";   output="rings.stl", use_gpu=false)
"""
function render(scene::String = "trefoil";
                resolution::Real = 0.25,
                output::String   = "output.stl",
                use_gpu::Bool    = true)
    haskey(SCENES, scene) || error("Unknown scene \"$scene\". Available: $(join(sort(collect(keys(SCENES))), ", "))")
    fn, bmin, bmax = SCENES[scene]
    run_pipeline(fn, output; bbox_min=bmin, bbox_max=bmax, resolution=Float32(resolution), use_gpu=use_gpu)
end
