# ============================================================
#  demo_chamber.jl — Combustion chamber CEM demo
#
#  Run each step in order:
#    demo_chamber_raw()    # 1. geometry only — verify shape
#    demo_chamber_cool()   # 2. + cooling channels
# ============================================================

using GaSdf
using Printf

const OUTPUT_DIR_CH = joinpath(@__DIR__, "..", "output")

# ─────────────────────────────────────────────────────────────
# Step 1 — Geometry only
# ─────────────────────────────────────────────────────────────

"""
    demo_chamber_raw(; F_N, p_c, resolution)

Render the annular chamber geometry (no channels) to STL.
Output: output/chamber_raw.stl
"""
function demo_chamber_raw(;
        F_N        = 10_000.0,
        p_c        = 5e6,
        resolution = 0.5)

    params = size_aerospike(Float64(F_N), Float64(p_c))
    ch     = chamber_setup(params)

    mkpath(OUTPUT_DIR_CH)
    grid, xs, ys, zs = voxelize(ch.chamber_sdf, ch.bbox_min, ch.bbox_max,
                                Float32(resolution); use_gpu=false)
    export_stl(grid, xs, ys, zs, joinpath(OUTPUT_DIR_CH, "chamber_raw.stl"))
    println("STL → output/chamber_raw.stl")
    return ch
end

# ─────────────────────────────────────────────────────────────
# Step 2 — Cooling channels
# ─────────────────────────────────────────────────────────────

"""
    demo_chamber_cool(; F_N, p_c, n_channels, channel_r_mm, resolution, cps, cps_wall_t)

Annular chamber with longitudinal cooling channels.
Output: output/chamber_solid.stl, output/chamber_channels.stl
"""
function demo_chamber_cool(;
        F_N            = 10_000.0,
        p_c            = 5e6,
        n_channels     = 24,
        channel_r_mm   = 0.8,
        min_wall_mm    = 0.6,
        cps_wall_t_mm  = 1.0,
        spiral_turns   = 0.5,
        resolution     = 0.5,
        cps            = true)

    params = size_aerospike(Float64(F_N), Float64(p_c))
    ch     = chamber_setup(params;
                           n_channels    = n_channels,
                           channel_r_mm  = channel_r_mm,
                           min_wall_mm   = min_wall_mm,
                           cps_wall_t_mm = cps_wall_t_mm,
                           spiral_turns  = spiral_turns)

    mkpath(OUTPUT_DIR_CH)
    t0 = time()

    grid, xs, ys, zs = voxelize(ch.chamber_sdf, ch.bbox_min, ch.bbox_max,
                                Float32(resolution); use_gpu=false)
    ch_grid = fill(1f0, size(grid)...)

    if cps
        carve_channels_cps!(grid, ch_grid, xs, ys, zs, ch.cooling_paths, ch.channel_r_mm;
                            wall_t=ch.cps_wall_t_mm)
    else
        carve_channels!(grid, ch_grid, xs, ys, zs, ch.cooling_paths, ch.channel_r_mm)
    end

    solid_path = joinpath(OUTPUT_DIR_CH, "chamber_solid.stl")
    ch_path    = joinpath(OUTPUT_DIR_CH, "chamber_channels.stl")
    export_stl(grid, xs, ys, zs, solid_path)
    export_stl(ch_grid, xs, ys, zs, ch_path)
    @printf("Total : %.2fs\n", time() - t0)
    println("STL → output/chamber_solid.stl  +  chamber_channels.stl")
    return ch
end

# ─────────────────────────────────────────────────────────────
# Step 3 — Chamber + spike together
# ─────────────────────────────────────────────────────────────

"""
    demo_chamber_spike(; kwargs...)

Full assembly: spike + annular chamber, each with cooling channels.
The spike h_base is set to L_c+L_conv so it fits inside the chamber.
Output: output/assembly_spike.stl, output/assembly_chamber.stl
"""
function demo_chamber_spike(;
        F_N            = 10_000.0,
        p_c            = 5e6,
        n_ch_spike     = 12,
        n_ch_chamber   = 24,
        channel_r_mm   = 0.5,
        resolution     = 0.5,
        cps            = true,
        cps_wall_t     = 0.1)

    params     = size_aerospike(Float64(F_N), Float64(p_c))
    h_base     = params.L_c + params.L_conv  # align spike height with chamber

    # ── Spike ─────────────────────────────────────────────────────────────────
    geo = spike_setup(params; h_base=Float32(h_base))

    entry_fn = p -> -(p[3] - (h_base - 8f0))
    exit_fn  = p ->   p[3] + (geo.L_spike - 3f0)

    cool_spike = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, geo.spike_hot;
        solid            = geo.spike_sdf,
        channel_depth_mm = 2.0,
        channel_d_mm     = 1.0,
        fluid            = LOX,
        n_channels       = n_ch_spike,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = geo.bbox_min,
        bbox_max         = geo.bbox_max,
        resolution       = Float32(resolution),
        path_method      = :field,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - 8f0),
        z_tip            = Float64(-geo.L_spike + 3f0)))

    # ── Chamber ───────────────────────────────────────────────────────────────
    ch = chamber_setup(params;
                       n_channels       = n_ch_chamber,
                       channel_r_mm     = channel_r_mm,
                       channel_depth_mm = 0.8,
                       spiral_turns     = 0.5)

    mkpath(OUTPUT_DIR_CH)

    # Render spike
    render_all(cool_spike; prefix="assembly_spike", resolution=Float32(resolution),
               output_dir=OUTPUT_DIR_CH, cps=cps, cps_wall_t=cps_wall_t)

    # Render chamber
    t0 = time()
    grid_ch, xs, ys, zs = voxelize(ch.chamber_sdf, ch.bbox_min, ch.bbox_max,
                                   Float32(resolution); use_gpu=false)
    ch_grid = fill(1f0, size(grid_ch)...)
    if cps
        carve_channels_cps!(grid_ch, ch_grid, xs, ys, zs, ch.cooling_paths, ch.channel_r_mm;
                            wall_t=Float32(cps_wall_t))
    else
        carve_channels!(grid_ch, ch_grid, xs, ys, zs, ch.cooling_paths, ch.channel_r_mm)
    end
    export_stl(grid_ch, xs, ys, zs, joinpath(OUTPUT_DIR_CH, "assembly_chamber.stl"))
    export_stl(ch_grid, xs, ys, zs, joinpath(OUTPUT_DIR_CH, "assembly_chamber_channels.stl"))
    @printf("Chamber render : %.2fs\n", time() - t0)

    return cool_spike, ch
end

# ─────────────────────────────────────────────────────────────
if abspath(PROGRAM_FILE) == @__FILE__
    demo_chamber_raw()
end
