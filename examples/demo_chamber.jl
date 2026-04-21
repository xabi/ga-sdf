# ============================================================
#  demo_chamber.jl — Combustion chamber CEM demo
#
#  Run each step in order:
#    demo_chamber_raw()         # 1. geometry only — verify shape
#    demo_chamber_cool()        # 2. + cooling channels (CoolingSolution)
#    demo_chamber_manifolds()   # 3. + manifolds (cowl collect + injector distribute)
# ============================================================

using GaSdf
using Printf

const OUTPUT_DIR_CH = joinpath(@__DIR__, "..", "output")

# ─────────────────────────────────────────────────────────────
# Step 1 — Geometry only
# ─────────────────────────────────────────────────────────────

"""
    demo_chamber_raw(; F_N, p_c, resolution) → ChamberSolution

Render the annular chamber geometry (no channels) to STL.
Output: output/chamber_raw_solid.stl
"""
function demo_chamber_raw(;
        F_N        = 10_000.0,
        p_c        = 5e6,
        resolution = 0.5)

    ch_sol = solve(ChamberProblem(Float64(F_N), Float64(p_c)))
    println(ch_sol)

    mkpath(OUTPUT_DIR_CH)
    render_all(ch_sol; prefix="chamber_raw", resolution=Float32(resolution),
               output_dir=OUTPUT_DIR_CH)
    return ch_sol
end

# ─────────────────────────────────────────────────────────────
# Step 2 — Cooling channels via ChamberCoolingProblem
# ─────────────────────────────────────────────────────────────

"""
    demo_chamber_cool(; kwargs...) → CoolingSolution

Annular chamber with NLP-optimised longitudinal cooling channels.
Output: output/chamber_solid.stl, output/chamber_channels.stl
"""
function demo_chamber_cool(;
        F_N               = 10_000.0,
        p_c               = 5e6,
        n_channels        = nothing,
        Q_flow_m3s        = 8e-5,
        dp_max_Pa_ch      = 10_000.0,
        channel_aspect_ratio = 4.0,
        resolution        = 0.5)

    ch_geo = solve(ChamberProblem(Float64(F_N), Float64(p_c)))
    ch_sol = solve(ChamberCoolingProblem(ch_geo;
                       Q_flow_m3s           = Q_flow_m3s,
                       dp_max_Pa_ch         = dp_max_Pa_ch,
                       n_channels           = n_channels,
                       channel_aspect_ratio = channel_aspect_ratio))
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
- Distributor: annular ring at the cowl (bec, z≈0), trunk radially outward
- Collector  : annular ring at the injector face, trunk axially above dome

Output: output/chamber_mani_solid.stl, output/chamber_mani_channels.stl
"""
function demo_chamber_manifolds(;
        F_N               = 10_000.0,
        p_c               = 5e6,
        n_channels        = nothing,
        Q_flow_m3s        = 8e-5,
        dp_max_Pa_ch      = 10_000.0,
        channel_aspect_ratio = 4.0,
        resolution        = 0.5,
        dp_max_Pa         = 20_000.0)

    ch_geo = solve(ChamberProblem(Float64(F_N), Float64(p_c)))
    ch_sol = solve(ChamberCoolingProblem(ch_geo;
                       Q_flow_m3s           = Q_flow_m3s,
                       dp_max_Pa_ch         = dp_max_Pa_ch,
                       n_channels           = n_channels,
                       channel_aspect_ratio = channel_aspect_ratio))
    println(ch_sol)

    p = physics(ch_geo)   # geometry params: wall_t_mm, R_cowl_t_mm, z_exit_mm, z_fond_mm

    # Distributor: anneau au bec (z≈z_exit). Fluide entre ici → distribué dans les canaux.
    R_trunk_distrib = Float32(p.R_cowl_t_mm + p.wall_t_mm + 5f0)
    trunk_distrib   = Vec3(R_trunk_distrib, 0f0, Float32(p.z_exit_mm))
    mani_distrib    = solve(ManifoldProblem(:distribute, Q_flow_m3s, trunk_distrib, ch_sol;
                            topology=:annular, dp_max_Pa=dp_max_Pa, wall_margin=0.0))

    # Collector: anneau au fond de chambre. Fluide sort des canaux → collecté.
    mani_collect    = solve(ManifoldProblem(:collect, Q_flow_m3s, ch_sol;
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
