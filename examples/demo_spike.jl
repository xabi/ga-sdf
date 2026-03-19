# ============================================================
#  demo_spike.jl — Aerospike spike CEM demo, step by step
#
#  Run each step in order:
#    demo_spike_raw()        # 1. geometry only — verify shape
#    demo_spike_cool()       # 2. + cooling channels
#    demo_spike_manifolds()  # 3. + manifolds (collect + distribute)
#    demo_spike_full()       # 4. + infill
# ============================================================

include(joinpath(@__DIR__, "demo_cooling.jl"))
include(joinpath(@__DIR__, "..", "cem", "cem_aerospike.jl"))

# ─────────────────────────────────────────────────────────────
# Shared geometry helpers
# ─────────────────────────────────────────────────────────────

"""Build spike SDFs and routing data from engine params.

Diamond orientation:
  z = -L_spike : spike tip  (R_tip, narrow)
  z = 0        : shared base plane  (R_spike_t spike, R_c body — wide)
  z = +h_base  : mounting end  (R_mount, narrow)
"""
function _spike_setup(params, h_base::Float32;
                      R_base::Float32  = params.R_spike_t,        # outer radius at z=0 (spike root)
                      R_mount::Float32 = params.wall_t * 2f0,     # outer radius at z=h_base (tip)
                      base_power::Float32 = 2f0)                  # taper curve exponent
    # Single accurate SDF for spike+body — true solid-of-revolution distance
    spike_sdf, R_throat, L_spike =
        aerospike_spike_body_sdf(params, h_base, R_mount, base_power)
    spike_hot = p -> -spike_sdf(p)   # > 0 in wall, < 0 in hot zone

    # xp/rp for profile_fn (channel routing) — same profile as the SDF
    xp, rp = _spike_contour(params)
    scale   = R_throat / rp[1]
    rp      = rp .* Float32(scale)

    # profile_fn: spike outer radius at axial coordinate z
    #   z ∈ [0, +h_base]   → body  (narrows R_throat → R_mount, t^power)
    #   z ∈ [-L_spike, 0]  → spike (narrows R_throat → R_tip, Angelino)
    function spike_profile_fn(z::Float64)
        if z > 0.0
            t = clamp(Float32(z / h_base), 0f0, 1f0)
            return Float32(R_throat + (R_mount - R_throat) * t^base_power)
        else
            x_local = Float32(-z)
            return _interp_linear(x_local, xp, rp)
        end
    end

    pad      = params.R_c + 5f0
    bbox_min = Vec3(-pad, -pad, -L_spike - 3f0)
    bbox_max = Vec3( pad,  pad,  h_base  + 3f0)

    (spike_sdf=spike_sdf, spike_hot=spike_hot,
     profile_fn=spike_profile_fn, bbox_min=bbox_min, bbox_max=bbox_max,
     R_throat=R_throat, L_spike=L_spike, R_mount=R_mount)
end

# ─────────────────────────────────────────────────────────────
# Step 1 — Geometry only
# ─────────────────────────────────────────────────────────────

"""
    demo_spike_raw(; F_N, p_c, h_base, resolution)

Render the raw spike geometry (Angelino profile + frustum base) to STL.
No CEM — just verify the shape is correct before adding problems.

Output: output/spike_raw.stl
"""
function demo_spike_raw(;
        F_N        = 10_000.0,
        p_c        = 5e6,
        h_base     = 15.0,
        resolution = 0.5)

    params = size_aerospike(Float64(F_N), Float64(p_c))
    h_base = Float32(h_base)
    geo    = _spike_setup(params, h_base)

    @printf("  R_throat  = %.2f mm\n", geo.R_throat)
    @printf("  L_spike   = %.1f mm\n", geo.L_spike)
    @printf("  h_base    = %.1f mm\n", h_base)
    @printf("  R_c       = %.2f mm\n", params.R_c)
    mkpath(OUTPUT_DIR)
    grid, xs, ys, zs = voxelize(geo.spike_sdf, geo.bbox_min, geo.bbox_max,
                                Float32(resolution); use_gpu=false)
    _export_stl(grid, xs, ys, zs, joinpath(OUTPUT_DIR, "spike_raw.stl"))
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
        h_base      = 15.0,
        d           = 2.0,
        cap_h_entry = 5.0,
        cap_h_exit  = 3.0,
        n_ch        = 12,
        resolution  = 0.5,
        spiral_dir  = 1.0)

    params      = size_aerospike(Float64(F_N), Float64(p_c))
    h_base      = Float32(h_base)
    cap_h_entry = Float32(cap_h_entry)
    cap_h_exit  = Float32(cap_h_exit)
    resolution  = Float32(resolution)
    geo     = _spike_setup(params, h_base)
    L_spike = geo.L_spike

    # entry near base top (+z), exit near spike tip (-z)
    entry_fn = p -> -(p[3] - (h_base - cap_h_entry))    # < 0 when z > h_base - cap_h_entry
    exit_fn  = p ->   p[3] + (L_spike - cap_h_exit)     # < 0 when z < -L_spike + cap_h_exit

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
    render_all(cool_sol; prefix="spike_cool", resolution=resolution)
    return cool_sol
end

# ─────────────────────────────────────────────────────────────
# Step 3 — Manifolds
# ─────────────────────────────────────────────────────────────

"""
    demo_spike_manifolds(; kwargs...) → (cool_sol, mani_in, mani_out)

Spike + cooling + manifolds (no infill).

- mani_out : :collect / :plenum — axial trunk above throat (z > 0)
- mani_in  : :distribute / :annular — trunk below base (z < -L_spike - h_base)

Output: output/spike_mani_solid.stl, output/spike_mani_channels.stl
"""
function demo_spike_manifolds(;
        F_N         = 10_000.0,
        p_c         = 5e6,
        h_base      = 15.0,
        d           = 2.0,
        cap_h_entry = 5.0,
        cap_h_exit  = 3.0,
        n_ch        = 12,
        resolution  = 0.5,
        spiral_dir  = 1.0)

    params      = size_aerospike(Float64(F_N), Float64(p_c))
    h_base      = Float32(h_base)
    cap_h_entry = Float32(cap_h_entry)
    cap_h_exit  = Float32(cap_h_exit)
    resolution  = Float32(resolution)
    geo     = _spike_setup(params, h_base)
    L_spike = geo.L_spike

    # entry near base top (+z), exit near spike tip (-z)
    entry_fn = p -> -(p[3] - (h_base - cap_h_entry))    # < 0 when z > h_base - cap_h_entry
    exit_fn  = p ->   p[3] + (L_spike - cap_h_exit)     # < 0 when z < -L_spike + cap_h_exit

    # Cooling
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
        path_method      = :surface_revolution,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - cap_h_entry),
        z_tip            = Float64(-L_spike + cap_h_exit),
        spiral_dir       = Float64(spiral_dir)))

    # Outlet manifold — collect near throat, trunk above
    # Outlet manifold — collect near tip (-z), trunk below spike
    renorm1   = solve(RenormProblem(cool_sol))
    trunk_out = Vec3(0f0, 0f0, -L_spike - 2f0)
    mani_out  = solve(ManifoldProblem(:collect, 2e-5, trunk_out, cool_sol;
                      topology=:plenum, dp_max_Pa=20_000.0, upstream=renorm1))

    # Inlet manifold — distribute near base top (+z), annular, trunk above base
    renorm2  = solve(RenormProblem(mani_out))
    trunk_in = Vec3(0f0, 0f0, h_base + 2f0)
    mani_in  = solve(ManifoldProblem(:distribute, 2e-5, trunk_in, cool_sol;
                     topology=:annular, dp_max_Pa=20_000.0, upstream=renorm2))

    render_all(cool_sol; prefix="spike_mani", resolution=resolution,
               carved_manifolds=ManifoldSolution[mani_in, mani_out])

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
        h_base      = 15.0,
        d           = 2.0,
        cap_h_entry = 5.0,
        cap_h_exit  = 3.0,
        n_ch        = 12,
        resolution  = 0.5,
        spiral_dir  = 1.0)

    params      = size_aerospike(Float64(F_N), Float64(p_c))
    h_base      = Float32(h_base)
    cap_h_entry = Float32(cap_h_entry)
    cap_h_exit  = Float32(cap_h_exit)
    resolution  = Float32(resolution)
    geo     = _spike_setup(params, h_base)
    L_spike = geo.L_spike

    # entry near base top (+z), exit near spike tip (-z)
    entry_fn = p -> -(p[3] - (h_base - cap_h_entry))    # < 0 when z > h_base - cap_h_entry
    exit_fn  = p ->   p[3] + (L_spike - cap_h_exit)     # < 0 when z < -L_spike + cap_h_exit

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
        path_method      = :surface_revolution,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - cap_h_entry),
        z_tip            = Float64(-L_spike + cap_h_exit),
        spiral_dir       = Float64(spiral_dir)))

    renorm1   = solve(RenormProblem(cool_sol))
    trunk_out = Vec3(0f0, 0f0, 2f0)
    mani_out  = solve(ManifoldProblem(:collect, 2e-5, trunk_out, cool_sol;
                      topology=:plenum, dp_max_Pa=20_000.0, upstream=renorm1))

    renorm2  = solve(RenormProblem(mani_out))
    trunk_in = Vec3(0f0, 0f0, h_base + 2f0)
    mani_in  = solve(ManifoldProblem(:distribute, 2e-5, trunk_in, cool_sol;
                     topology=:annular, dp_max_Pa=20_000.0, upstream=renorm2))

    renorm3    = solve(RenormProblem(mani_in))
    infill_sol = solve(InfillProblem(renorm3, 2.0;
                       min_volume_mm3 = 200,
                       lattice_fn     = (p, t) -> sdf_gyroid(p, 0.25f0, t),
                       lattice_t      = 0.3f0))

    render_all(cool_sol; prefix="spike_full", resolution=resolution,
               carved_manifolds=ManifoldSolution[mani_in, mani_out],
               infill=infill_sol)

    return cool_sol, mani_in, mani_out, infill_sol
end

# ─────────────────────────────────────────────────────────────
if abspath(PROGRAM_FILE) == @__FILE__
    demo_spike_raw()
end
