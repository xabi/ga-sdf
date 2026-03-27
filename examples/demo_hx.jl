# ============================================================
#  demo_hx.jl — Figure-8 two-fluid heat exchanger demos
#
#  One serpentine figure-8 tube through an arbitrary volume.
#  Hot fluid (upper lobe) and cold fluid (lower lobe) in counterflow.
#
#    demo_hx_size()      # sizing report only, no render
#    demo_hx_cylinder()  # HX in a solid cylinder → output/hx_cyl.stl
#    demo_hx_annular()   # HX in an annular ring  → output/hx_ann.stl
# ============================================================

using GaSdf

const OUTPUT_DIR_HX = joinpath(@__DIR__, "..", "output")

_slab(p::Vec3, z0::Float32, dz::Float32) = abs(p[3] - z0) - dz

# ─────────────────────────────────────────────────────────────

function demo_hx_size(;
        Q_W             = 3_000.0,
        dp_max_hot      = 50_000.0,
        dp_max_cold     = 30_000.0,
        k_wall          = 16.0,
        R_mm            = 30.0,
        L_mm            = 80.0,
        r_lobe          = 2.5,
        w_wall          = 0.4,
        wall_t          = 0.5,
        resolution      = 1.0f0,
        n_channels      = 1,
        progress_weight = 0.15f0)

    R = Float32(R_mm);  Lh = Float32(L_mm / 2)
    sol = solve(HeatExchangerProblem(
        Float64(Q_W),
        fluid(:rp1), 350.0, Float64(dp_max_hot),
        fluid(:lox),  90.0, Float64(dp_max_cold),
        Float64(k_wall);
        solid           = p -> sdf_cylinder(p, R, Lh),
        lateral_sdf     = let R=R; p -> R - sqrt(p[1]^2 + p[2]^2) end,
        entry_sdf       = p -> _slab(p, -Lh, 2f0),
        exit_sdf        = p -> _slab(p,  Lh, 2f0),
        bbox_min        = Vec3(-R - 2f0, -R - 2f0, -Lh - 2f0),
        bbox_max        = Vec3( R + 2f0,  R + 2f0,  Lh + 2f0),
        r_lobe          = Float64(r_lobe),
        w_wall          = Float64(w_wall),
        wall_t          = Float64(wall_t),
        resolution      = Float32(resolution),
        n_channels      = n_channels,
        progress_weight = Float32(progress_weight)))
    println(sol)
    return sol
end

# ─────────────────────────────────────────────────────────────

function demo_hx_cylinder(;
        Q_W             = 3_000.0,
        dp_max_hot      = 50_000.0,
        dp_max_cold     = 30_000.0,
        k_wall          = 16.0,
        R_mm            = 50.0,
        L_mm            = 120.0,
        r_lobe          = 2.5,
        w_wall          = 0.4,
        wall_t          = 0.5,
        resolution      = 1.0f0,   # path planning resolution
        render_res      = 0.5f0,   # STL render resolution
        n_channels      = 1,
        n_layers        = 2,
        layer_gap_mm    = 3.0,
        progress_weight = 0.10f0,
        pitch_factor    = 2.8,
        spiral_dir      = 1.0f0)

    R = Float32(R_mm);  Lh = Float32(L_mm / 2)
    sol = solve(HeatExchangerProblem(
        Float64(Q_W),
        fluid(:rp1), 350.0, Float64(dp_max_hot),
        fluid(:lox),  90.0, Float64(dp_max_cold),
        Float64(k_wall);
        solid           = p -> sdf_cylinder(p, R, Lh),
        lateral_sdf     = let R=R; p -> R - sqrt(p[1]^2 + p[2]^2) end,
        entry_sdf       = p -> _slab(p, -Lh, 2f0),
        exit_sdf        = p -> _slab(p,  Lh, 2f0),
        bbox_min        = Vec3(-R - 2f0, -R - 2f0, -Lh - 2f0),
        bbox_max        = Vec3( R + 2f0,  R + 2f0,  Lh + 2f0),
        r_lobe          = Float64(r_lobe),
        w_wall          = Float64(w_wall),
        wall_t          = Float64(wall_t),
        resolution      = Float32(resolution),
        n_channels      = n_channels,
        n_layers        = n_layers,
        layer_gap_mm    = layer_gap_mm,
        progress_weight = Float32(progress_weight),
        pitch_factor    = Float64(pitch_factor),
        spiral_dir      = Float32(spiral_dir)))
    println(sol)
    render_hx(sol; prefix="hx_cyl", resolution=render_res, output_dir=OUTPUT_DIR_HX)
    Base.invokelatest(render_hx_channels, sol; prefix="hx_cyl_channels", resolution=render_res, output_dir=OUTPUT_DIR_HX, tight_bbox=true)
    return sol
end

# ─────────────────────────────────────────────────────────────

function demo_hx_annular(;
        Q_W             = 4_000.0,
        dp_max_hot      = 60_000.0,
        dp_max_cold     = 40_000.0,
        k_wall          = 16.0,
        R_inner         = 20.0,
        R_outer         = 45.0,
        L_mm            = 60.0,
        r_lobe          = 2.0,
        w_wall          = 0.3,
        wall_t          = 0.4,
        resolution      = 0.5f0,
        n_channels      = 1,
        progress_weight = 0.15f0)

    Ri = Float32(R_inner);  Ro = Float32(R_outer);  Lh = Float32(L_mm / 2)
    sol = solve(HeatExchangerProblem(
        Float64(Q_W),
        fluid(:rp1), 350.0, Float64(dp_max_hot),
        fluid(:lox),  90.0, Float64(dp_max_cold),
        Float64(k_wall);
        solid           = p -> sdf_subtract(sdf_cylinder(p, Ro, Lh),
                                            sdf_cylinder(p, Ri, Lh + 1f0)),
        lateral_sdf     = let Ro=Ro, Ri=Ri
                              p -> min(Ro - sqrt(p[1]^2 + p[2]^2),
                                       sqrt(p[1]^2 + p[2]^2) - Ri)
                          end,
        entry_sdf       = p -> _slab(p, -Lh, 2f0),
        exit_sdf        = p -> _slab(p,  Lh, 2f0),
        bbox_min        = Vec3(-Ro - 2f0, -Ro - 2f0, -Lh - 2f0),
        bbox_max        = Vec3( Ro + 2f0,  Ro + 2f0,  Lh + 2f0),
        r_lobe          = Float64(r_lobe),
        w_wall          = Float64(w_wall),
        wall_t          = Float64(wall_t),
        resolution      = Float32(resolution),
        n_channels      = n_channels,
        progress_weight = Float32(progress_weight)))
    println(sol)
    render_hx(sol; prefix="hx_ann", output_dir=OUTPUT_DIR_HX)
    Base.invokelatest(render_hx_channels, sol; prefix="hx_ann_channels", output_dir=OUTPUT_DIR_HX, tight_bbox=true)
    return sol
end

# ─────────────────────────────────────────────────────────────
if abspath(PROGRAM_FILE) == @__FILE__
    demo_hx_size()
end
