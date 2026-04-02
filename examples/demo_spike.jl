# ============================================================
#  demo_spike.jl — Aerospike spike CEM demo, step by step
#
#  Run each step in order:
#    demo_spike_raw()        # 1. geometry only — verify shape
#    demo_spike_cool()       # 2. + cooling channels
#    demo_spike_manifolds()  # 3. + manifolds (collect + distribute)
#    demo_spike_full()       # 4. + infill
# ============================================================

using GaSdf
using Printf

const OUTPUT_DIR = joinpath(@__DIR__, "..", "output")

# ─────────────────────────────────────────────────────────────
# Step 1 — Geometry only
# ─────────────────────────────────────────────────────────────

"""
    demo_spike_raw(; F_N, p_c, h_base, resolution)

Render the raw spike geometry (Angelino profile + frustum base) to STL.
No CEM — just verify the shape is correct before adding problems.

`h_base` defaults to `L_c + L_conv` from sizing (full chamber height).

Output: output/spike_raw.stl
"""
function demo_spike_raw(;
        F_N        = 10_000.0,
        p_c        = 5e6,
        h_base     = nothing,
        resolution = 0.5)

    params = size_aerospike(Float64(F_N), Float64(p_c))
    geo    = h_base === nothing ? spike_setup(params) :
                                  spike_setup(params; h_base=Float32(h_base))

    @printf("  R_throat  = %.2f mm\n", geo.R_throat)
    @printf("  L_spike   = %.1f mm\n", geo.L_spike)
    @printf("  h_base    = %.1f mm\n", geo.h_base)
    @printf("  R_c       = %.2f mm\n", params.R_c)
    mkpath(OUTPUT_DIR)
    grid, xs, ys, zs = voxelize(geo.spike_sdf, geo.bbox_min, geo.bbox_max,
                                Float32(resolution); use_gpu=false)
    export_stl(grid, xs, ys, zs, joinpath(OUTPUT_DIR, "spike_raw.stl"))
end

# ─────────────────────────────────────────────────────────────
# Step 2 — Cooling channels
# ─────────────────────────────────────────────────────────────

"""
    demo_spike_cool(; kwargs...) → CoolingSolution

Spike + cooling channels only (no manifolds, no infill).

Output: output/spike_cool_solid.stl, output/spike_cool_channels.stl
"""
function demo_spike_cool(;
        F_N         = 10_000.0,
        p_c         = 5e6,
        h_base      = nothing,
        d           = 2.0,
        cap_h_entry = 5.0,
        cap_h_exit  = 3.0,
        n_ch        = 12,
        resolution  = 0.5,
        spiral_dir  = 1.0,
        cps         = false)

    params      = size_aerospike(Float64(F_N), Float64(p_c))
    cap_h_entry = Float32(cap_h_entry)
    cap_h_exit  = Float32(cap_h_exit)
    resolution  = Float32(resolution)
    geo     = h_base === nothing ? spike_setup(params) :
                                   spike_setup(params; h_base=Float32(h_base))
    h_base  = geo.h_base
    L_spike = geo.L_spike

    entry_fn = p -> -(p[3] - (h_base - cap_h_entry))
    exit_fn  = p ->   p[3] + (L_spike - cap_h_exit)

    cool_sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, geo.spike_hot;
        solid            = geo.spike_sdf,
        channel_depth_mm = Float64(d),
        channel_d_mm     = 1.0,
        fluid            = LOX,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = geo.bbox_min,
        bbox_max         = geo.bbox_max,
        resolution       = resolution,
        path_method      = :field,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - cap_h_entry),
        z_tip            = Float64(-L_spike + cap_h_exit),
        spiral_dir       = Float64(spiral_dir)))

    println(cool_sol)
    render_all(cool_sol; prefix="spike_cool", resolution=resolution, output_dir=OUTPUT_DIR, cps=cps)
    return cool_sol
end

# ─────────────────────────────────────────────────────────────
# Step 3 — Manifolds
# ─────────────────────────────────────────────────────────────

"""
    demo_spike_manifolds(; kwargs...) → (cool_sol, mani_in, mani_out)

Spike + cooling + manifolds (no infill).

Output: output/spike_mani_solid.stl, output/spike_mani_channels.stl
"""
function demo_spike_manifolds(;
        F_N         = 10_000.0,
        p_c         = 5e6,
        h_base      = nothing,
        d           = 2.0,
        cap_h_entry = 5.0,
        cap_h_exit  = 3.0,
        n_ch        = 12,
        resolution  = 0.5,
        spiral_dir  = 1.0,
        cps         = false)

    params      = size_aerospike(Float64(F_N), Float64(p_c))
    cap_h_entry = Float32(cap_h_entry)
    cap_h_exit  = Float32(cap_h_exit)
    resolution  = Float32(resolution)
    geo     = h_base === nothing ? spike_setup(params) :
                                   spike_setup(params; h_base=Float32(h_base))
    h_base  = geo.h_base
    L_spike = geo.L_spike

    entry_fn = p -> -(p[3] - (h_base - cap_h_entry))
    exit_fn  = p ->   p[3] + (L_spike - cap_h_exit)

    cool_sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, geo.spike_hot;
        solid            = geo.spike_sdf,
        channel_depth_mm = Float64(d),
        channel_d_mm     = 1.0,
        fluid            = LOX,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = geo.bbox_min,
        bbox_max         = geo.bbox_max,
        resolution       = resolution,
        path_method      = :field,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - cap_h_entry),
        z_tip            = Float64(-L_spike + cap_h_exit),
        spiral_dir       = Float64(spiral_dir)))

    trunk_out = Vec3(0f0, 0f0, h_base + 2f0)
    mani_out  = solve(ManifoldProblem(:collect, 2e-5, trunk_out, cool_sol;
                      topology=:plenum, dp_max_Pa=20_000.0, upstream=cool_sol))

    trunk_in = Vec3(0f0, 0f0, h_base + 4f0)
    mani_in  = solve(ManifoldProblem(:distribute, 2e-5, trunk_in, cool_sol;
                     topology=:annular, dp_max_Pa=20_000.0, upstream=mani_out))

    render_all(cool_sol; prefix="spike_mani", resolution=resolution,
               output_dir=OUTPUT_DIR,
               carved_manifolds=ManifoldSolution[mani_in, mani_out],
               cps=cps)

    return cool_sol, mani_in, mani_out
end

# ─────────────────────────────────────────────────────────────
# Step 4 — Full chain
# ─────────────────────────────────────────────────────────────

"""
    demo_spike_full(; kwargs...) → (cool_sol, mani_in, mani_out, infill_sol)

Complete chain: cooling + manifolds + gyroid infill in deep interior.

Output: output/spike_full_solid.stl, output/spike_full_channels.stl
"""
function demo_spike_full(;
        F_N         = 10_000.0,
        p_c         = 5e6,
        h_base      = nothing,
        d           = 2.0,
        cap_h_entry = 8.0,
        cap_h_exit  = 3.0,
        n_ch        = 12,
        resolution  = 0.3,
        spiral_dir  = 1.0,
        cps         = false,
        cps_wall_t  = 0.0)

    params      = size_aerospike(Float64(F_N), Float64(p_c))
    cap_h_entry = Float32(cap_h_entry)
    cap_h_exit  = Float32(cap_h_exit)
    resolution  = Float32(resolution)
    geo     = h_base === nothing ? spike_setup(params) :
                                   spike_setup(params; h_base=Float32(h_base))
    h_base  = geo.h_base
    L_spike = geo.L_spike

    entry_fn = p -> -(p[3] - (h_base - cap_h_entry))
    exit_fn  = p ->   p[3] + (L_spike - cap_h_exit)

    cool_sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, geo.spike_hot;
        solid            = geo.spike_sdf,
        channel_depth_mm = Float64(d),
        channel_d_mm     = 1.0,
        fluid            = LOX,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = geo.bbox_min,
        bbox_max         = geo.bbox_max,
        resolution       = resolution,
        path_method      = :field,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - cap_h_entry),
        z_tip            = Float64(-L_spike + cap_h_exit),
        spiral_dir       = Float64(spiral_dir)))

    trunk_out = Vec3(0f0, 0f0, h_base + 2f0)
    mani_out  = solve(ManifoldProblem(:collect, 2e-5, trunk_out, cool_sol;
                      topology=:dome, dp_max_Pa=20_000.0, upstream=cool_sol))

    trunk_in = Vec3(0f0, 0f0, h_base + 4f0)
    mani_in  = solve(ManifoldProblem(:distribute, 2e-5, trunk_in, cool_sol;
                     topology=:annular, dp_max_Pa=20_000.0, upstream=mani_out))

    infill_sol = solve(InfillProblem(mani_in, 2.0;
                       min_volume_mm3 = 200,
                       lattice_fn     = (p, t) -> sdf_gyroid(p, 0.25f0, t),
                       lattice_t      = 0.3f0))

    render_all(cool_sol; prefix="spike_full", resolution=resolution,
               output_dir=OUTPUT_DIR,
               carved_manifolds=ManifoldSolution[mani_in, mani_out],
               infill=infill_sol,
               cps=cps, cps_wall_t=cps_wall_t)

    return cool_sol, mani_in, mani_out, infill_sol
end

# ─────────────────────────────────────────────────────────────
if abspath(PROGRAM_FILE) == @__FILE__
    demo_spike_raw()
end
