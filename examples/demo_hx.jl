# ============================================================
#  demo_hx.jl — Figure-8 two-fluid heat exchanger demos
#
#    demo_hx_size()      # sizing report only, no render
#    demo_hx_cylinder()  # HX in a solid cylinder → output/hx_cyl.stl
#    demo_hx_annular()   # HX in an annular ring  → output/hx_ann.stl
# ============================================================

using GaSdf

@isdefined(WiringProblem) || include(joinpath(@__DIR__, "..", "cem", "cem_wiring.jl"))

const OUTPUT_DIR_HX = joinpath(@__DIR__, "..", "output")

# ─────────────────────────────────────────────────────────────

function demo_hx_size(;
        Q_W        = 3_000.0,
        dp_max_hot = 50_000.0,
        dp_max_cold= 30_000.0,
        k_wall     = 16.0,
        R_mm       = 30.0,
        L_mm       = 80.0,
        r_lobe     = 2.5,
        w_wall     = 0.4,
        wall_t     = 0.5,
        resolution = 1.0f0)

    R = Float32(R_mm);  Lh = Float32(L_mm / 2)
    sol = solve(HeatExchangerProblem(
        Float64(Q_W),
        fluid(:rp1), 350.0, Float64(dp_max_hot),
        fluid(:lox),  90.0, Float64(dp_max_cold),
        Float64(k_wall);
        solid       = p -> sdf_cylinder(p, R, Lh),
        lateral_sdf = let R=R; p -> R - sqrt(p[1]^2 + p[2]^2) end,
        bbox_min    = Vec3(-R - 2f0, -R - 2f0, -Lh - 2f0),
        bbox_max    = Vec3( R + 2f0,  R + 2f0,  Lh + 2f0),
        r_lobe      = Float64(r_lobe),
        w_wall      = Float64(w_wall),
        wall_t      = Float64(wall_t),
        resolution  = Float32(resolution)))
    println(sol)
    return sol
end

# ─────────────────────────────────────────────────────────────

function demo_hx_cylinder(;
        Q_W        = 3_000.0,
        dp_max_hot = 50_000.0,
        dp_max_cold= 30_000.0,
        k_wall     = 16.0,
        R_mm       = 50.0,
        L_mm       = 120.0,
        r_lobe     = 2.5,
        w_wall     = 0.4,
        wall_t     = 0.5,
        resolution = 0.5f0,
        render_res = 0.25f0,
        n_layers   = 2,
        layer_gap_mm = 8.0,
        pitch_factor = 1.2,
        spiral_dir = 1.0f0,
        wall_margin_mm = 10.0)

    R = Float32(R_mm);  Lh = Float32(L_mm / 2)
    sol = solve(HeatExchangerProblem(
        Float64(Q_W),
        fluid(:rp1), 350.0, Float64(dp_max_hot),
        fluid(:lox),  90.0, Float64(dp_max_cold),
        Float64(k_wall);
        solid       = p -> sdf_cylinder(p, R, Lh),
        lateral_sdf = let R=R; p -> R - sqrt(p[1]^2 + p[2]^2) end,
        bbox_min    = Vec3(-R - 2f0, -R - 2f0, -Lh - 2f0),
        bbox_max    = Vec3( R + 2f0,  R + 2f0,  Lh + 2f0),
        r_lobe      = Float64(r_lobe),
        w_wall      = Float64(w_wall),
        wall_t      = Float64(wall_t),
        resolution     = Float32(resolution),
        n_layers       = n_layers,
        layer_gap_mm   = layer_gap_mm,
        pitch_factor   = Float64(pitch_factor),
        spiral_dir     = Float32(spiral_dir),
        wall_margin_mm = Float64(wall_margin_mm)))
    println(sol)
    render_hx(sol; prefix="hx_cyl", resolution=render_res, output_dir=OUTPUT_DIR_HX)
    Base.invokelatest(render_hx_channels, sol; prefix="hx_cyl_channels", resolution=render_res, output_dir=OUTPUT_DIR_HX, tight_bbox=true)

    # ── Wiring : connexions spirale → centre de la base du cylindre ────────
    r_wire    = Float32(r_lobe)
    w_wire    = Float32(w_wall)
    r_bound_w = r_wire + Float32(wall_t)
    prof_wire = profile_figure8(r_wire, 2f0 * w_wire)

    # Recherche auto de la zone libre sur chaque face — le second wire évite le premier
    face_r    = R * 0.5f0   # rayon de recherche sur la face du cylindre
    entry_z   = sol.entry_point[3] >= 0f0 ? Lh : -Lh
    exit_z    = sol.exit_point[3]  >= 0f0 ? Lh : -Lh

    w_entry = solve(WiringProblem(
        sol.entry_point, sol.entry_tangent,
        Vec3(0f0, 0f0, entry_z), Vec3(0f0, 0f0, sign(entry_z)), face_r,
        prof_wire, r_bound_w; resolution=Float32(resolution)))

    w_exit = solve(WiringProblem(
        sol.exit_point, sol.exit_tangent,
        Vec3(0f0, 0f0, exit_z), Vec3(0f0, 0f0, sign(exit_z)), face_r,
        prof_wire, r_bound_w;
        obstacles = [w_entry.path],
        resolution = Float32(resolution)))

    # ── Render combiné : une seule voxelisation, trois carve_path! ──────────
    println("\n=== render combiné HX + wires → hx_cyl_full.stl ===")
    solid_fn   = p -> sdf_cylinder(p, R, Lh)
    grid, xs, ys, zs = voxelize(solid_fn, sol.bbox_min, sol.bbox_max, render_res)
    _prof_hx   = profile_figure8(Float32(r_lobe) + Float32(wall_t), 2f0 * Float32(w_wall))
    _rbound_hx = 2f0 * (Float32(r_lobe) + Float32(wall_t)) + Float32(w_wall)
    carve_path_cps!(grid, xs, ys, zs, sol.paths,      _prof_hx,  _rbound_hx; fixed_up=true)
    carve_path_cps!(grid, xs, ys, zs, [w_entry.path], prof_wire, r_bound_w;  fixed_up=true)
    carve_path_cps!(grid, xs, ys, zs, [w_exit.path],  prof_wire, r_bound_w;  fixed_up=true)
    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = Mesh([Point3f(v...) for v in verts], [TriangleFace{Int}(t...) for t in tris])
    outfile = joinpath(OUTPUT_DIR_HX, "hx_cyl_full.stl")
    save(outfile, mesh)
    @printf("  → %s  (%d faces)\n", outfile, length(faces(mesh)))

    # ── Channels combinés : HX + wires (paint, pas de solide) ───────────────
    println("\n=== render channels combinés HX + wires → hx_cyl_full_channels.stl ===")
    all_pts  = Iterators.flatten([Iterators.flatten(sol.paths), w_entry.path, w_exit.path])
    pts_vec  = collect(all_pts)
    pad      = r_bound_w + render_res * 2f0
    cmin     = Vec3(minimum(p[1] for p in pts_vec) - pad,
                    minimum(p[2] for p in pts_vec) - pad,
                    minimum(p[3] for p in pts_vec) - pad)
    cmax     = Vec3(maximum(p[1] for p in pts_vec) + pad,
                    maximum(p[2] for p in pts_vec) + pad,
                    maximum(p[3] for p in pts_vec) + pad)
    cxs = range(cmin[1], cmax[1]; step=render_res) |> collect
    cys = range(cmin[2], cmax[2]; step=render_res) |> collect
    czs = range(cmin[3], cmax[3]; step=render_res) |> collect
    cgrid = fill(r_bound_w * 2f0, length(cxs), length(cys), length(czs))
    paint_path_cps!(cgrid, cxs, cys, czs, sol.paths,      _prof_hx,  _rbound_hx; fixed_up=true)
    paint_path_cps!(cgrid, cxs, cys, czs, [w_entry.path], prof_wire, r_bound_w;  fixed_up=true)
    paint_path_cps!(cgrid, cxs, cys, czs, [w_exit.path],  prof_wire, r_bound_w;  fixed_up=true)
    verts, tris = isosurface(cgrid, MarchingCubes(iso=0.0f0), cxs, cys, czs)
    cmesh   = Mesh([Point3f(v...) for v in verts], [TriangleFace{Int}(t...) for t in tris])
    coutfile = joinpath(OUTPUT_DIR_HX, "hx_cyl_full_channels.stl")
    save(coutfile, cmesh)
    @printf("  → %s  (%d faces)\n", coutfile, length(faces(cmesh)))

    return sol
end

# ─────────────────────────────────────────────────────────────

function demo_hx_annular(;
        Q_W        = 4_000.0,
        dp_max_hot = 60_000.0,
        dp_max_cold= 40_000.0,
        k_wall     = 16.0,
        R_inner    = 20.0,
        R_outer    = 45.0,
        L_mm       = 60.0,
        r_lobe     = 2.0,
        w_wall     = 0.3,
        wall_t     = 0.4,
        resolution = 0.5f0,
        render_res = 0.5f0,
        n_layers   = 1,
        layer_gap_mm = 0.5,
        pitch_factor = 2.3)

    Ri = Float32(R_inner);  Ro = Float32(R_outer);  Lh = Float32(L_mm / 2)
    sol = solve(HeatExchangerProblem(
        Float64(Q_W),
        fluid(:rp1), 350.0, Float64(dp_max_hot),
        fluid(:lox),  90.0, Float64(dp_max_cold),
        Float64(k_wall);
        solid       = p -> sdf_subtract(sdf_cylinder(p, Ro, Lh),
                                        sdf_cylinder(p, Ri, Lh + 1f0)),
        lateral_sdf = let Ro=Ro, Ri=Ri
                          p -> min(Ro - sqrt(p[1]^2 + p[2]^2),
                                   sqrt(p[1]^2 + p[2]^2) - Ri)
                      end,
        bbox_min    = Vec3(-Ro - 2f0, -Ro - 2f0, -Lh - 2f0),
        bbox_max    = Vec3( Ro + 2f0,  Ro + 2f0,  Lh + 2f0),
        r_lobe      = Float64(r_lobe),
        w_wall      = Float64(w_wall),
        wall_t      = Float64(wall_t),
        resolution  = Float32(resolution),
        n_layers    = n_layers,
        layer_gap_mm= layer_gap_mm,
        pitch_factor= Float64(pitch_factor)))
    println(sol)
    render_hx(sol; prefix="hx_ann", resolution=render_res, output_dir=OUTPUT_DIR_HX)
    Base.invokelatest(render_hx_channels, sol; prefix="hx_ann_channels", resolution=render_res, output_dir=OUTPUT_DIR_HX, tight_bbox=true)
    return sol
end

# ─────────────────────────────────────────────────────────────
if abspath(PROGRAM_FILE) == @__FILE__
    demo_hx_size()
end
