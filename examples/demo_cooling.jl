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
    (bmin, bmax) = bbox(sol)

    solid_path = joinpath(OUTPUT_DIR, "$(prefix)_solid.stl")
    ch_path    = joinpath(OUTPUT_DIR, "$(prefix)_channels.stl")
    println("\n=== render CoolingSolution → $solid_path ===")
    println("Volume     : $bmin → $bmax mm")
    println("Resolution : $resolution mm")
    t0 = time()

    # 1. Voxelize the solid body (cheap — simple analytical SDF)
    grid, xs, ys, zs = voxelize(sol._solid_sdf, bmin, bmax, resolution; use_gpu=false)
    println("Voxelization   : $(round(time()-t0, digits=2))s")

    # 2. Carve channels + port connectors (through-holes at entry/exit)
    ch_grid    = fill(1f0, size(grid)...)
    connectors = port_connectors(vcat(sol._ports_entry, sol._ports_exit),
                                 sol._solid_sdf, sol.channel_radius_mm)
    carve_channels!(grid, ch_grid, xs, ys, zs, sol.paths, sol.channel_radius_mm)
    carve_channels!(grid, ch_grid, xs, ys, zs, connectors, sol.channel_radius_mm)

    t1 = time()
    _export_stl(grid, xs, ys, zs, solid_path)
    println("Marching Cubes : $(round(time()-t1, digits=2))s")
    println("Total          : $(round(time()-t0, digits=2))s")

    _export_stl(ch_grid, xs, ys, zs, ch_path)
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
# ── Problem 4 : Cone — iso-contour field method
# ─────────────────────────────────────────────────────────────

"""
    demo_cone_field(; kwargs...)

Same cone geometry as `demo_cone` but uses `path_method=:field`:
iso-contour following (cross(n, ∇φ)) with a small exit drift.
`spiral_strength` = progress_weight (0.02–0.5),  `spiral_dir` = ±1.
"""
function demo_cone_field(;
        R               = 20f0,
        H               = 50f0,
        d               =  2f0,
        cap_h           =  4f0,
        n_ch            = 12,
        resolution      = 1.0f0,
        progress_weight = 0.1f0,
        spiral_dir      = 1f0)

    resolution = Float32(resolution)
    println("\n══ Problem 4 : Cone field coverage ══\n")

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
        path_method      = :field,
        spiral_strength  = Float64(progress_weight),
        spiral_dir       = Float64(spiral_dir)))

    println(sol)
    render_all(sol; prefix="cone_field", resolution=resolution)
    return sol
end

# ─────────────────────────────────────────────────────────────
# ── Problem 4b : Bicone — two cones joined at their bases
# ─────────────────────────────────────────────────────────────

"""
    demo_bicone_field(; kwargs...)

Two cones joined at their bases (wide equator at z=H, tips at z=0 and z=2H).
Hot gas flows outside the bicone solid.
Entry = bottom tip (z ≈ 0), exit = top tip (z ≈ 2H).
Channels spiral around the bicone from one tip to the other.
"""
function demo_bicone_field(;
        R               = 20f0,
        H               = 25f0,    # half-height (each cone is H tall)
        d               =  2f0,
        cap_h           =  5f0,
        n_ch            = 20,
        resolution      = 1.0f0,
        progress_weight = 0.1f0,
        spiral_dir      = 1f0,
        path_method     = :field)

    resolution = Float32(resolution)
    H          = Float32(H)
    println("\n══ Bicone field coverage ══\n")

    # Proper bicone SDF — no base-cap singularity.
    # In (r,z) space the bicone is a diamond with vertices (0,0),(R,H),(0,2H).
    # The 4 half-plane inequalities define the interior; max of their signed
    # distances gives the correct SDF (negative inside, positive outside).
    L  = sqrt(R^2 + H^2)
    bicone_sdf = let R=R, H=H, L=L
        function(p::Vec3)
            r    = sqrt(p[1]^2 + p[2]^2)
            z    = Float32(p[3])
            # signed distance to each bounding half-plane (< 0 inside)
            d_bot = (r * H - z         * R) / L   # bottom slant
            d_top = (r * H - (2f0*H-z) * R) / L   # top slant
            max(d_bot, d_top, -z, z - 2f0*H)
        end
    end

    bicone_hot   = p -> -bicone_sdf(p)   # > 0 in solid (metal), < 0 outside (hot zone)
    bicone_solid = p ->  bicone_sdf(p)   # < 0 in metal (allowed), >= 0 outside (excluded)

    # Entry: near bottom tip (z < cap_h)
    entry_fn = p ->  p[3] - cap_h
    # Exit: near top tip (z > 2H - cap_h)
    exit_fn  = p -> -(p[3] - (2f0*H - cap_h))

    pad      = R + 3f0
    bbox_min = Vec3(-pad, -pad,         -3f0)
    bbox_max = Vec3( pad,  pad, 2f0*H + 3f0)

    sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, bicone_hot;
        solid            = bicone_solid,
        channel_depth_mm = Float64(d),
        channel_d_mm     = 1.5,
        fluid            = LOX,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = bbox_min,
        bbox_max         = bbox_max,
        resolution       = resolution,
        path_method      = path_method,
        spiral_strength  = Float64(progress_weight),
        spiral_dir       = Float64(spiral_dir)))

    println(sol)
    render_all(sol; prefix="bicone_$(path_method)", resolution=resolution)
    return sol
end

# ─────────────────────────────────────────────────────────────
# ── Problem 5 : Bicone complet — cooling + manifolds inlet/outlet
# ─────────────────────────────────────────────────────────────

"""
    demo_bicone_full(; kwargs...)

Bicone with cooling channels + inlet manifold (trunk below) + outlet manifold (trunk above).
Chains: CoolingProblem → ManifoldProblem(:distribute) + ManifoldProblem(:collect).
"""
function demo_bicone_full(;
        R               = 20f0,
        H               = 25f0,
        d               =  2f0,
        cap_h           =  5f0,
        n_ch            =  8,
        resolution      =  1.0f0,
        progress_weight =  0.1f0,
        spiral_dir      =  1f0,
        topology        = :mst)

    resolution = Float32(resolution)
    H          = Float32(H)
    println("\n══ Bicone complet : cooling + manifolds ══\n")

    # ── Bicone SDF ────────────────────────────────────────────
    L = sqrt(R^2 + H^2)
    bicone_sdf = let R=R, H=H, L=L
        function(p::Vec3)
            r = sqrt(p[1]^2 + p[2]^2); z = Float32(p[3])
            max((r*H - z*R)/L, (r*H - (2f0*H-z)*R)/L, -z, z - 2f0*H)
        end
    end
    bicone_hot   = p -> -bicone_sdf(p)
    bicone_solid = p ->  bicone_sdf(p)

    entry_fn = p ->  p[3] - cap_h
    exit_fn  = p -> -(p[3] - (2f0*H - cap_h))

    pad      = R + 3f0
    bbox_min = Vec3(-pad, -pad,         -3f0)
    bbox_max = Vec3( pad,  pad, 2f0*H + 3f0)

    # ── 1. Cooling channels ───────────────────────────────────
    cool_sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, bicone_hot;
        solid            = bicone_solid,
        channel_depth_mm = Float64(d),
        channel_d_mm     = 1.5,
        fluid            = LOX,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = bbox_min,
        bbox_max         = bbox_max,
        resolution       = resolution,
        path_method      = :field,
        spiral_strength  = Float64(progress_weight),
        spiral_dir       = Float64(spiral_dir)))

    println(cool_sol)

    # ── 2. Inlet manifold (trunk below, distributes to entry ports) ──
    trunk_in  = Vec3(0f0, 0f0, -Float32(H) * 0.4f0)
    mani_in   = solve(ManifoldProblem(:distribute, 2e-5, trunk_in, cool_sol;
                      topology=topology, dp_max_Pa=20_000.0))

    # ── 3. Outlet manifold (trunk above, collects from exit ports) ───
    trunk_out = Vec3(0f0, 0f0, 2f0*H + Float32(H) * 0.4f0)
    mani_out  = solve(ManifoldProblem(:collect, 2e-5, trunk_out, cool_sol;
                      topology=topology, dp_max_Pa=20_000.0))

    # ── 4. Render ────────────────────────────────────────────
    render_all(cool_sol; prefix="bicone_full_cooling", resolution=resolution)

    mkpath(OUTPUT_DIR)
    (bmin_in,  bmax_in)  = bbox(mani_in)
    (bmin_out, bmax_out) = bbox(mani_out)
    grid, xs, ys, zs = voxelize(mani_in._geometry_sdf,  bmin_in,  bmax_in,  resolution; use_gpu=false)
    _export_stl(grid, xs, ys, zs, joinpath(OUTPUT_DIR, "bicone_full_manifold_in.stl"))
    grid, xs, ys, zs = voxelize(mani_out._geometry_sdf, bmin_out, bmax_out, resolution; use_gpu=false)
    _export_stl(grid, xs, ys, zs, joinpath(OUTPUT_DIR, "bicone_full_manifold_out.stl"))

    println("\nDone.")
    return cool_sol, mani_in, mani_out
end

# ─────────────────────────────────────────────────────────────
# Note: demo_cone_voronoi removed — :voronoi path method deleted (see harmonic_paths.jl)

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
