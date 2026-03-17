# ============================================================
#  demo_cooling.jl — Surface coverage cooling demo
#
#  Each "Problem" section is self-contained.
#  Add new problems by copying the template at the bottom.
#
#  Usage:
#    julia demo_cooling.jl
#    julia -e 'include("demo_cooling.jl"); demo_sphere()'
# ============================================================

include(joinpath(@__DIR__, "..", "cem", "cem_framework.jl"))

# ─────────────────────────────────────────────────────────────
# Helpers
# ─────────────────────────────────────────────────────────────

const OUTPUT_DIR = joinpath(@__DIR__, "..", "output")

"""Render both the cooled solid and the channels alone into output/."""
function render_all(sol::CoolingSolution; prefix="out", resolution=0.5f0)
    resolution = Float32(resolution)
    mkpath(OUTPUT_DIR)
    render(sol;
           output     = joinpath(OUTPUT_DIR, "$(prefix)_solid.stl"),
           resolution = resolution,
           use_gpu    = false)

    (bmin, bmax) = bbox(sol)
    grid, xs, ys, zs = voxelize(sol._channel_sdf, bmin, bmax, resolution; use_gpu=false)
    _export_stl(grid, xs, ys, zs, joinpath(OUTPUT_DIR, "$(prefix)_channels.stl"))
end

# ─────────────────────────────────────────────────────────────
# ── Problem 1 : Hollow sphere, hot inside, 8 meridional channels
# ─────────────────────────────────────────────────────────────

"""
    demo_sphere(; R, t, d, n_ch, resolution)

Hollow sphere (R_inner=R, wall=t mm) with hot gas inside.
Cooling channels run geodesically from south pole to north pole.

Convention reminder:
  hot_surface_sdf = 0 on inner surface, > 0 in wall, < 0 in hot zone
  For a sphere: sdf_sphere(p, R) satisfies this naturally.
"""
function demo_sphere(;
        R          = 20f0,    # inner radius [mm]
        t          =  6f0,    # wall thickness [mm]
        d          =  2f0,    # channel depth from inner surface [mm]
        cap_h      =  3f0,    # height of polar inlet/outlet cap [mm]
        n_ch       =  8,
        resolution = 0.8f0)

    println("\n══ Problem 1 : Sphere surface cooling ══\n")

    # Geometry ────────────────────────────────────────────────
    # hot_surface_sdf : 0 on inner sphere, > 0 in wall material, < 0 in hot zone
    sphere_hot  = p -> sdf_sphere(p, R)
    # Wall solid : annular shell   (negative inside wall material)
    sphere_wall = p -> sdf_subtract(sdf_sphere(p, R + t), sdf_sphere(p, R))

    # Entry / exit : polar caps ON the channel shell (radius R+d)
    #   entry_fn < 0  when  z < -(R+d) + cap_h   (south pole)
    #   exit_fn  < 0  when  z >  (R+d) - cap_h   (north pole)
    entry_fn = p ->  p[3] + (R + d - cap_h)
    exit_fn  = p -> -(p[3] - (R + d - cap_h))

    pad  = R + t + 3f0
    bbox_min = Vec3(-pad, -pad, -pad)
    bbox_max = Vec3( pad,  pad,  pad)

    # Solve ───────────────────────────────────────────────────
    cool_sol = solve(CoolingProblem(
        1e-5,      # Q_flow_m3s : total coolant flow [m³/s]
        293.0,     # T_fluid_K  : inlet temperature [K]
        50_000.0,  # dp_max_Pa  : max pressure drop [Pa]
        sphere_hot;
        solid            = sphere_wall,
        channel_depth_mm = Float64(d),
        channel_d_mm     = 1.5,
        fluid            = WATER_60C,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = bbox_min,
        bbox_max         = bbox_max,
        resolution       = resolution))

    println(cool_sol)
    println("Physics : ", physics(cool_sol))

    # Render ──────────────────────────────────────────────────
    render_all(cool_sol; prefix="sphere_cooling", resolution=resolution)

    return cool_sol
end

# ─────────────────────────────────────────────────────────────
# ── Problem 2 : Cylinder liner, hot inside, axial channels
# ─────────────────────────────────────────────────────────────

"""
    demo_cylinder(; R, h, d, n_ch, resolution)

Solid cylinder with hot gas flowing OUTSIDE.  Channels run axially
just inside the outer surface from bottom to top.
"""
function demo_cylinder(;
        R          = 15f0,    # cylinder radius [mm]
        h          = 40f0,    # height [mm]
        d          =  2f0,    # channel depth from outer surface [mm]
        cap_h      =  2f0,    # axial cap height [mm]
        n_ch       = 12,
        resolution = 0.8f0)

    println("\n══ Problem 2 : Cylinder surface cooling (hot outside) ══\n")

    # Hot gas outside: flip sign so inside = wall material (> 0), outside = hot zone (< 0)
    cyl_hot   = p -> -sdf_cylinder(p, R, h)
    cyl_solid = p ->  sdf_cylinder(p, R, h)

    # Axial caps : bottom (z < -h/2 + cap_h) and top (z > h/2 - cap_h)
    entry_fn = p ->   p[3] + (h/2 - cap_h)  # < 0 when z < -h/2 + cap_h
    exit_fn  = p -> -(p[3] - (h/2 - cap_h)) # < 0 when z >  h/2 - cap_h

    pad      = R + 3f0
    bbox_min = Vec3(-pad, -pad, -(h/2 + 3f0))
    bbox_max = Vec3( pad,  pad,   h/2 + 3f0)

    cool_sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, cyl_hot;
        solid            = cyl_solid,
        channel_depth_mm = Float64(d),
        channel_d_mm     = 1.5,
        fluid            = WATER_60C,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = bbox_min,
        bbox_max         = bbox_max,
        resolution       = resolution,
        path_method      = :surface_revolution,
        profile_fn       = _ -> Float32(R),
        z_base           = Float64(-h/2 + cap_h),
        z_tip            = Float64( h/2 - cap_h)))

    println(cool_sol)
    render_all(cool_sol; prefix="cylinder_cooling", resolution=resolution)

    return cool_sol
end

# ─────────────────────────────────────────────────────────────
# ── Problem 3 : True cone, fluid enters at base, exits at apex
# ─────────────────────────────────────────────────────────────

"""
    sdf_cone_iq(p, half_angle, H) -> Float32

Signed distance to the INTERIOR of a cone (IQ formula, Z-axis):
  - apex    at z = H  (tip)
  - base    at z = 0  (open circle of radius R = H*tan(half_angle))
  - H       : height [same units as coordinates]
  - half_angle : half-opening angle [radians]

Returns negative inside (hot zone), positive outside (wall material).
Satisfies the hot_surface_sdf convention for CoolingProblem.

Adapted from Inigo Quilez's sdCone (Y-axis, apex at origin).
Substitution: IQ's w.y -> p[3] - H  (shifts apex to z = H).
"""
function sdf_cone_iq(p::Vec3, half_angle::Float32, H::Float32)
    R   = H * tan(half_angle)      # base radius
    qx  = R;  qy = -H             # IQ's q = (R, -H)
    wx  = sqrt(p[1]^2 + p[2]^2)   # radial distance
    wy  = p[3] - H                 # 0 at apex, -H at base

    dqq = qx^2 + qy^2

    # Closest point on the lateral slant
    t_a = clamp((wx * qx + wy * qy) / dqq, 0f0, 1f0)
    ax  = wx - qx * t_a;  ay = wy - qy * t_a

    # Closest point on the base cap
    t_b = clamp(wx / qx, 0f0, 1f0)
    bx  = wx - qx * t_b;  by = wy - qy   # wy + H = p[3]

    k = sign(qy)   # = -1
    d = min(ax^2 + ay^2, bx^2 + by^2)
    s = max(k * (wx * qy - wy * qx), k * (wy - qy))

    sqrt(d) * sign(s)
end

"""
    demo_cone(; R, H, d, tube_r, n_ch, resolution, entry_dilate, exit_dilate, spiral_strength, spiral_dir)

Solid cone with hot gas flowing OUTSIDE.  Two independent cooling circuits:

  1. Surface channels  — run along the outer wall (annular entry at base,
                         convergent exit near apex).  Entry zone excludes
                         the central axis to avoid conflict with circuit 2.

  2. Central axial tube — single bore from the apex (hot tip) straight down
                          to the base centre (cold).

Geometry:
      z = H  (apex -- surface exit + tube hot inlet)
        /\\
       /  \\    surface channels (outer shell)
      /  ||\\   central tube (axis)
     /  ||  \\
  z = 0  (base -- surface ring inlets + tube cold outlet at centre)
                    hot gas outside
"""
function demo_cone(;
        R          = 20f0,   # base radius [mm]
        H          = 50f0,   # cone height [mm]
        d          =  2f0,   # channel depth from outer surface [mm]
        tube_r     =  1.5f0, # central axial tube radius [mm]
        cap_h      =  4f0,   # axial zone height for entry/exit [mm]
        n_ch       = 12,
        resolution = 0.8f0,
        entry_dilate = 1,
        exit_dilate = 1,
        spiral_strength = 0.0,
        spiral_dir = 1.0)

    resolution = Float32(resolution)
    println("\n══ Problem 3 : Cone cooling — outer surface + central tube ══\n")

    half_angle = Float32(atan(R / H))

    # Geometry ────────────────────────────────────────────────
    # Simple sign-flip: the framework clips the shell to inside the solid
    # automatically via solid_sdf= in CoolingProblem (no manual clipping here).
    cone_hot   = p -> -sdf_cone_iq(p, half_angle, H)  # > 0 in solid, < 0 outside
    cone_solid = p ->  sdf_cone_iq(p, half_angle, H)  # < 0 in solid (for carving)

    # ── Circuit 1 : surface coverage channels ────────────────
    # z_exit is set so that all n_ch channels fit around the cone circumference
    # at the exit ring without overlapping:  2π·r_exit ≥ n_ch · 2·channel_d
    channel_d_mm_f32 = 1.5f0
    r_exit_min = Float32(n_ch) * channel_d_mm_f32 * 2f0 / Float32(2π)
    z_exit     = H * max(1f0 - r_exit_min / R, 0.5f0) - cap_h
    @printf("Surface channels exit ring: z = %.1f mm  (cone r = %.1f mm for %d channels)\n",
            z_exit, R * (H - z_exit) / H, n_ch)

    entry_fn = p ->  p[3] - cap_h      # < 0 when z < cap_h  (base ring)
    exit_fn  = p -> -(p[3] - z_exit)   # < 0 when z > z_exit

    pad      = R + 3f0
    bbox_min = Vec3(-pad, -pad,    -3f0)
    bbox_max = Vec3( pad,  pad, H + 3f0)

    surface_sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, cone_hot;
        solid            = cone_solid,
        channel_depth_mm = Float64(d),
        channel_d_mm     = 1.5,
        fluid            = LOX,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = bbox_min,
        bbox_max         = bbox_max,
        resolution       = resolution,
        spiral_strength  = spiral_strength,
        spiral_dir       = spiral_dir,
        path_method      = :surface_revolution,
        profile_fn       = z -> Float32(R * (H - z) / H),
        z_base           = Float64(cap_h),
        z_tip            = Float64(z_exit)))

    println(surface_sol)
    println("Physics (surface) : ", physics(surface_sol))

    # ── Circuit 2 : central axial tube (apex → base centre) ──
    apex   = Vec3(0f0, 0f0, H)
    base_c = Vec3(0f0, 0f0, 0f0)
    tube_ch = p -> sdf_capsule(p, apex, base_c, tube_r)

    # ── Combined solid ────────────────────────────────────────
    # surface_sol._geometry_sdf already has surface channels carved into cone_solid;
    # subtract the central tube on top.
    combined_sdf = p -> sdf_subtract(surface_sol._geometry_sdf(p), tube_ch(p))

    # ── Render ────────────────────────────────────────────────
    println("\nRendering combined solid...")
    mkpath(OUTPUT_DIR)
    grid, xs, ys, zs = voxelize(combined_sdf, bbox_min, bbox_max, resolution; use_gpu=false)
    _export_stl(grid, xs, ys, zs, joinpath(OUTPUT_DIR, "cone_cooling_solid.stl"))

    all_ch_sdf = p -> sdf_union(surface_sol._channel_sdf(p), tube_ch(p))
    grid2, xs2, ys2, zs2 = voxelize(all_ch_sdf, bbox_min, bbox_max, resolution; use_gpu=false)
    _export_stl(grid2, xs2, ys2, zs2, joinpath(OUTPUT_DIR, "cone_cooling_channels.stl"))

    return surface_sol
end

# ─────────────────────────────────────────────────────────────
# ── Problem 4 : Cone — Voronoi growth method (compare with Problem 3)
# ─────────────────────────────────────────────────────────────

"""
    demo_cone_voronoi(; kwargs...)

Same cone geometry as `demo_cone` but uses `path_method=:voronoi` for
guaranteed full surface coverage with disjoint channels.
"""
function demo_cone_voronoi(;
        R          = 20f0,
        H          = 50f0,
        d          =  2f0,
        cap_h      =  4f0,
        n_ch       = 12,
        resolution = 0.8f0)

    resolution = Float32(resolution)
    println("\\n══ Problem 4 : Cone Voronoi surface coverage ══\\n")

    half_angle = Float32(atan(R / H))
    cone_hot   = p -> -sdf_cone_iq(p, half_angle, H)
    cone_solid = p ->  sdf_cone_iq(p, half_angle, H)

    channel_d_mm_f32 = 1.5f0
    r_exit_min = Float32(n_ch) * channel_d_mm_f32 * 2f0 / Float32(2π)
    z_exit     = H * max(1f0 - r_exit_min / R, 0.5f0) - cap_h

    entry_fn = p ->  p[3] - cap_h
    exit_fn  = p -> -(p[3] - z_exit)

    pad      = R + 3f0
    bbox_min = Vec3(-pad, -pad,    -3f0)
    bbox_max = Vec3( pad,  pad, H + 3f0)

    sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, cone_hot;
        solid            = cone_solid,
        channel_depth_mm = Float64(d),
        channel_d_mm     = 1.5,
        fluid            = LOX,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = bbox_min,
        bbox_max         = bbox_max,
        resolution       = resolution,
        path_method      = :voronoi))

    println(sol)
    render_all(sol; prefix="cone_voronoi", resolution=resolution)
    return sol
end

# ─────────────────────────────────────────────────────────────
# ── Template — copy to add a new problem ─────────────────────
# ─────────────────────────────────────────────────────────────
#=
function demo_mypart(; resolution=0.8f0)
    println("\n══ Problem N : <description> ══\n")

    # 1. Define hot_surface_sdf
    #    Convention: = 0 on hot face, > 0 in wall material, < 0 in hot zone
    my_hot  = p -> ...
    my_wall = p -> ...

    # 2. Entry / exit zones on the channel shell
    entry_fn = p -> ...   # < 0 at inlet region
    exit_fn  = p -> ...   # < 0 at outlet region

    # 3. Solve
    sol = solve(CoolingProblem(
        Q_flow_m3s, T_fluid_K, dp_max_Pa, my_hot;
        solid            = my_wall,
        channel_depth_mm = 2.0,
        channel_d_mm     = 1.5,
        fluid            = WATER_60C,        # or LOX, RP1, LH2
        n_channels       = 8,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = Vec3(...),
        bbox_max         = Vec3(...),
        resolution       = resolution))

    println(sol)
    render_all(sol; prefix="mypart_cooling", resolution=resolution)
    return sol
end
=#

# ─────────────────────────────────────────────────────────────
# Entry point — run all demos
# ─────────────────────────────────────────────────────────────

if abspath(PROGRAM_FILE) == @__FILE__
    demo_sphere()
    # demo_cylinder()    # uncomment to run
    # demo_cone()        # uncomment to run
end
