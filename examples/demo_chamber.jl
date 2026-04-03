# ============================================================
#  demo_chamber.jl — Combustion chamber CEM demo
#
#  Run each step in order:
#    demo_chamber_raw()         # 1. geometry only — verify shape
#    demo_chamber_cool()        # 2. + cooling channels (ChamberSolution)
#    demo_chamber_manifolds()   # 3. + manifolds (cowl collect + injector distribute)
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
# Step 2 — Cooling channels via ChamberSolution
# ─────────────────────────────────────────────────────────────

"""
    demo_chamber_cool(; kwargs...) → ChamberSolution

Annular chamber with longitudinal CPS cooling channels.
Output: output/chamber_solid.stl, output/chamber_channels.stl
"""
function demo_chamber_cool(;
        F_N            = 10_000.0,
        p_c            = 5e6,
        n_channels     = 48,
        channel_r_mm   = 1.5,
        min_wall_mm    = 0.6,
        cps_wall_t_mm  = 1.0,
        spiral_turns   = 0.5,
        resolution     = 0.5)

    ch_sol = solve(ChamberProblem(Float64(F_N), Float64(p_c);
                                  n_channels    = n_channels,
                                  channel_r_mm  = channel_r_mm,
                                  min_wall_mm   = min_wall_mm,
                                  cps_wall_t_mm = cps_wall_t_mm,
                                  spiral_turns  = spiral_turns))
    println(ch_sol)

    mkpath(OUTPUT_DIR_CH)
    render_all(ch_sol; prefix="chamber", resolution=Float32(resolution),
               output_dir=OUTPUT_DIR_CH)
    return ch_sol
end

# ─────────────────────────────────────────────────────────────
# Step 3 — Manifolds
# ─────────────────────────────────────────────────────────────

"""
    demo_chamber_manifolds(; kwargs...) → (ch_sol, mani_collect, mani_distrib)

Chamber + cooling channels + manifolds:
- Collector  : annular ring on the cowl (bec), trunk radially outward at z≈0
- Distributor: annular ring on the injector face, trunk axially above dome

Output: output/chamber_mani_solid.stl, output/chamber_mani_channels.stl
"""
function demo_chamber_manifolds(;
        F_N            = 10_000.0,
        p_c            = 5e6,
        n_channels     = 48,
        channel_r_mm   = 1.5,
        min_wall_mm    = 0.6,
        cps_wall_t_mm  = 1.0,
        spiral_turns   = 0.5,
        resolution     = 0.5,
        dp_max_Pa      = 20_000.0)

    ch_sol = solve(ChamberProblem(Float64(F_N), Float64(p_c);
                                  n_channels    = n_channels,
                                  channel_r_mm  = channel_r_mm,
                                  min_wall_mm   = min_wall_mm,
                                  cps_wall_t_mm = cps_wall_t_mm,
                                  spiral_turns  = spiral_turns))
    println(ch_sol)

    p = physics(ch_sol)

    # Distributor: anneau au bec (z≈0). Le fluide entre ici et est distribué dans les canaux.
    R_trunk_distrib = Float32(p.R_cowl_t_mm + p.wall_t_mm + 5f0)
    trunk_distrib   = Vec3(R_trunk_distrib, 0f0, Float32(p.z_exit_mm))
    mani_distrib    = solve(ManifoldProblem(:distribute, 6e-5, trunk_distrib, ch_sol;
                            topology=:annular, dp_max_Pa=dp_max_Pa, wall_margin=0.0))

    # Collector: anneau au fond de chambre. Le fluide sort des canaux et est collecté.
    trunk_collect = Vec3(0f0, 0f0, Float32(p.z_fond_mm + 4f0))
    mani_collect  = solve(ManifoldProblem(:collect, 6e-5, trunk_collect, ch_sol;
                          topology=:annular, dp_max_Pa=dp_max_Pa, upstream=mani_distrib))

    mkpath(OUTPUT_DIR_CH)
    render_all(ch_sol; prefix="chamber_mani", resolution=Float32(resolution),
               output_dir=OUTPUT_DIR_CH,
               carved_manifolds=ManifoldSolution[mani_distrib, mani_collect])

    println(mani_distrib)
    println(mani_collect)
    return ch_sol, mani_distrib, mani_collect
end

# ─────────────────────────────────────────────────────────────
if abspath(PROGRAM_FILE) == @__FILE__
    demo_chamber_raw()
end
