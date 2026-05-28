# ============================================================
#  demo_engine.jl — Aerospike engine demos : spike, chamber, junction
#
#  SPIKE — étape par étape :
#    demo_spike_raw()         # 1. géométrie seule
#    demo_spike_cool()        # 2. + canaux de refroidissement
#    demo_spike_manifolds()   # 3. + manifolds
#    demo_spike_full()        # 4. + infill gyroïde
#    demo_spike_helix()       # 5. hélice double couche (wall-building)
#
#  CHAMBRE — étape par étape :
#    demo_chamber_raw()       # 1. géométrie seule
#    demo_chamber_cool()      # 2. + canaux (NLP ChamberCoolingProblem)
#    demo_chamber_manifolds() # 3. + manifolds annulaires
#
#  JUNCTION — assemblage spike + chambre :
#    demo_junction_spike()    # grille voxel spike  → output/*.jls
#    demo_junction_chamber()  # grille voxel chambre → output/*.jls
#    demo_junction_assemble() # combine + export STL final
# ============================================================

using GaSdf
using Printf
using Serialization

const OUTPUT_DIR = joinpath(@__DIR__, "..", "output")

# ─────────────────────────────────────────────────────────────
# Helpers save/load grilles voxel (junction)
# ─────────────────────────────────────────────────────────────

function save_voxel_grid(path::String, grid, xs, ys, zs)
    serialize(path, (grid=grid, xs=xs, ys=ys, zs=zs))
    println("Saved voxel grid → $path  ($(size(grid)[1])×$(size(grid)[2])×$(size(grid)[3]))")
end

function load_voxel_grid(path::String)
    d = deserialize(path)
    println("Loaded voxel grid ← $path  ($(size(d.grid)[1])×$(size(d.grid)[2])×$(size(d.grid)[3]))")
    d.grid, d.xs, d.ys, d.zs
end

# ============================================================
# SPIKE
# ============================================================

"""
    demo_spike_raw(; F_N, p_c, h_base, resolution)

Géométrie seule du spike (profil Angelino + frustum).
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

    @printf("  R_throat = %.2f mm\n", geo.R_throat)
    @printf("  L_spike  = %.1f mm\n", geo.L_spike)
    @printf("  h_base   = %.1f mm\n", geo.h_base)
    mkpath(OUTPUT_DIR)
    grid, xs, ys, zs = voxelize(geo.spike_sdf, geo.bbox_min, geo.bbox_max,
                                Float32(resolution))
    export_stl(grid, xs, ys, zs, joinpath(OUTPUT_DIR, "spike_raw.stl"))
end

"""
    demo_spike_cool(; kwargs...) → CoolingSolution

Spike + canaux harmoniques. Output: output/spike_cool_{solid,channels}.stl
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

    params = size_aerospike(Float64(F_N), Float64(p_c))
    geo    = h_base === nothing ? spike_setup(params) :
                                  spike_setup(params; h_base=Float32(h_base))
    h_base  = Float32(h_base === nothing ? geo.h_base : h_base)
    L_spike = geo.L_spike
    res     = Float32(resolution)

    entry_fn = p -> -(p[3] - (h_base - Float32(cap_h_entry)))
    exit_fn  = p ->   p[3] + (L_spike - Float32(cap_h_exit))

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
        resolution       = res,
        path_method      = :field,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - Float32(cap_h_entry)),
        z_tip            = Float64(-L_spike + Float32(cap_h_exit)),
        spiral_dir       = Float64(spiral_dir)))

    println(cool_sol)
    mkpath(OUTPUT_DIR)
    render_all(cool_sol; prefix="spike_cool", resolution=res,
               output_dir=OUTPUT_DIR, cps=cps)
    return cool_sol
end

"""
    demo_spike_manifolds(; kwargs...) → (cool_sol, mani_in, mani_out)

Spike + canaux + manifolds. Output: output/spike_mani_{solid,channels}.stl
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

    params = size_aerospike(Float64(F_N), Float64(p_c))
    geo    = h_base === nothing ? spike_setup(params) :
                                  spike_setup(params; h_base=Float32(h_base))
    h_base  = Float32(h_base === nothing ? geo.h_base : h_base)
    L_spike = geo.L_spike
    res     = Float32(resolution)

    entry_fn = p -> -(p[3] - (h_base - Float32(cap_h_entry)))
    exit_fn  = p ->   p[3] + (L_spike - Float32(cap_h_exit))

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
        resolution       = res,
        path_method      = :field,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - Float32(cap_h_entry)),
        z_tip            = Float64(-L_spike + Float32(cap_h_exit)),
        spiral_dir       = Float64(spiral_dir)))

    trunk_out = Vec3(0f0, 0f0, h_base + 2f0)
    mani_out  = solve(ManifoldProblem(:collect, 2e-5, trunk_out, cool_sol;
                      topology=:plenum, dp_max_Pa=20_000.0, upstream=cool_sol))
    R_trunk   = Float32(geo.R_mount) + 10f0
    trunk_in  = Vec3(R_trunk, 0f0, h_base + 4f0)
    mani_in   = solve(ManifoldProblem(:distribute, 2e-5, trunk_in, cool_sol;
                      topology=:annular, dp_max_Pa=20_000.0, upstream=mani_out,
                      trunk_exit=trunk_in,
                      trunk_exit_dir=Vec3(0f0, 0f0, 1f0)))

    mkpath(OUTPUT_DIR)
    render_all(cool_sol; prefix="spike_mani", resolution=res,
               output_dir=OUTPUT_DIR,
               carved_manifolds=ManifoldSolution[mani_in, mani_out], cps=cps)
    return cool_sol, mani_in, mani_out
end

"""
    demo_spike_full(; kwargs...) → (cool_sol, mani_in, mani_out, infill_sol)

Spike complet : canaux + manifolds + infill gyroïde.
Output: output/spike_full_{solid,channels}.stl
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

    params = size_aerospike(Float64(F_N), Float64(p_c))
    geo    = h_base === nothing ? spike_setup(params) :
                                  spike_setup(params; h_base=Float32(h_base))
    h_base  = Float32(h_base === nothing ? geo.h_base : h_base)
    L_spike = geo.L_spike
    res     = Float32(resolution)

    entry_fn = p -> -(p[3] - (h_base - Float32(cap_h_entry)))
    exit_fn  = p ->   p[3] + (L_spike - Float32(cap_h_exit))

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
        resolution       = res,
        path_method      = :field,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - Float32(cap_h_entry)),
        z_tip            = Float64(-L_spike + Float32(cap_h_exit)),
        spiral_dir       = Float64(spiral_dir)))

    trunk_out = Vec3(0f0, 0f0, h_base + 2f0)
    mani_out  = solve(ManifoldProblem(:collect, 2e-5, trunk_out, cool_sol;
                      topology=:dome, dp_max_Pa=20_000.0, upstream=cool_sol))
    R_trunk   = Float32(geo.R_mount) + 10f0
    trunk_in  = Vec3(R_trunk, 0f0, h_base + 4f0)
    mani_in   = solve(ManifoldProblem(:distribute, 2e-5, trunk_in, cool_sol;
                      topology=:annular, dp_max_Pa=20_000.0, upstream=mani_out,
                      trunk_exit=trunk_in,
                      trunk_exit_dir=Vec3(0f0, 0f0, 1f0)))

    infill_sol = solve(InfillProblem(mani_in, 2.0;
                       min_volume_mm3 = 200,
                       lattice_fn     = (p, t) -> sdf_gyroid(p, 0.25f0, t),
                       lattice_t      = 0.3f0))

    mkpath(OUTPUT_DIR)
    render_all(cool_sol; prefix="spike_full", resolution=res,
               output_dir=OUTPUT_DIR,
               carved_manifolds=ManifoldSolution[mani_in, mani_out],
               infill=infill_sol, cps=cps, cps_wall_t=cps_wall_t)
    return cool_sol, mani_in, mani_out, infill_sol
end

# ============================================================
# SPIKE — HELIX COOLING
# ============================================================

"""
    demo_spike_helix(; kwargs...) → (sol, manifolds)

Spike avec refroidissement par hélice double couche (wall-building) + manifolds.
Output: output/spike_helix_{solid,channels}.stl
"""
function demo_spike_helix(;
        F_N            = 10_000.0,
        p_c            = 5e6,
        h_base         = 45.0,
        truncation     = 0.4,
        Q_flow_m3s     = 1e-3,
        dp_max_Pa      = 20_000.0,
        T_cool_in_K    = 300.0,
        gap_max_mm     = 10.0,
        resolution     = 0.3,
        with_manifolds = true)

    sol = solve(HelixCoolingProblem(Float64(F_N), Float64(p_c), Float64(h_base);
        fluid       = RP1,
        Q_flow_m3s  = Q_flow_m3s,
        dp_max_Pa   = dp_max_Pa,
        T_cool_in_K = T_cool_in_K,
        truncation  = truncation,
        gap_max_mm  = gap_max_mm,
        resolution  = Float32(resolution)))

    manifolds = ManifoldSolution[]
    if with_manifolds
        z_hi = Float32(sol.params.h_base_mm)

        # Collect: inner layer exits → axial trunk
        trunk_out = Vec3(0f0, 0f0, z_hi + 2f0)
        mani_out  = solve(ManifoldProblem(:collect, Q_flow_m3s, trunk_out, sol;
                          topology=:annular, dp_max_Pa=dp_max_Pa, upstream=sol))

        # Distribute: external trunk → outer layer entries
        R_trunk  = Float32(sol.params.R_throat_mm) + 10f0
        trunk_in = Vec3(R_trunk, 0f0, z_hi + 4f0)
        mani_in  = solve(ManifoldProblem(:distribute, Q_flow_m3s, trunk_in, sol;
                          topology=:annular, dp_max_Pa=dp_max_Pa, upstream=mani_out,
                          trunk_exit=trunk_in,
                          trunk_exit_dir=Vec3(0f0, 0f0, 1f0)))

        manifolds = ManifoldSolution[mani_in, mani_out]
    end

    mkpath(OUTPUT_DIR)
    render_all(sol; prefix="spike_helix", resolution=Float32(resolution),
               output_dir=OUTPUT_DIR, carved_manifolds=manifolds)
    return sol, manifolds
end

"""
    demo_junction_spike_helix(chamber_sol; kwargs...) → (sol, mani_in, mani_out)

Spike hélice pour assemblage junction avec chambre.
Output: output/{prefix}_{solid,channels}.stl
"""
function demo_junction_spike_helix(chamber_sol::ChamberSolution;
        resolution     = 0.5,
        Q_flow_m3s     = 1e-3,
        dp_max_Pa      = 20_000.0,
        truncation     = 0.4,
        gap_max_mm     = 10.0,
        prefix         = "junction_spike_helix")

    ch_prob = chamber_sol.problem
    F_N     = ch_prob.F_N
    p_c     = ch_prob.p_c_Pa
    res     = Float32(resolution)
    h_base  = Float64(physics(chamber_sol).z_fond_mm)

    sol = solve(HelixCoolingProblem(F_N, p_c, h_base;
        fluid       = RP1,
        Q_flow_m3s  = Q_flow_m3s,
        dp_max_Pa   = dp_max_Pa,
        truncation  = truncation,
        gap_max_mm  = gap_max_mm,
        resolution  = res))

    z_hi = Float32(sol.params.h_base_mm)

    # Coaxial trunks: both fluid ports exit at the same point on the axis (z_hi + 30).
    # mani_in  = inner pipe (circular), feeds the inner channel ring.
    # mani_out = outer pipe (annular jacket wrapping mani_in), drains the outer channel ring.
    dp_mani  = 200_000.0
    wall_t   = 0.3
    z_top    = z_hi + 30f0
    trunk_pt = Vec3(0f0, 0f0, z_top)

    # Distribute (inner): straight axial pipe from inner ring up to trunk_pt
    mani_in  = solve(ManifoldProblem(:distribute, Q_flow_m3s, trunk_pt, sol;
                      topology=:annular, dp_max_Pa=dp_mani, pipe_wall_t=wall_t,
                      trunk_exit=trunk_pt,
                      trunk_exit_dir=Vec3(0f0, 0f0, 1f0)))

    # Collect (outer): annular jacket around mani_in
    r_coax   = mani_in.pipe_radius_mm + Float32(wall_t)
    mani_out = solve(ManifoldProblem(:collect, Q_flow_m3s, trunk_pt, sol;
                      topology=:annular, dp_max_Pa=dp_mani, pipe_wall_t=wall_t,
                      upstream=mani_in,
                      coaxial_inner_r=Float64(r_coax),
                      trunk_exit=trunk_pt,
                      trunk_exit_dir=Vec3(0f0, 0f0, 1f0)))

    manifolds = ManifoldSolution[mani_in, mani_out]

    mkpath(OUTPUT_DIR)
    result = render_all(sol; prefix=prefix, resolution=res,
                        output_dir=OUTPUT_DIR, carved_manifolds=manifolds)

    # Save grids for junction assembly
    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_solid.jls"),         result.solid_grid, result.xs, result.ys, result.zs)
    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_channels.jls"),      result.ch_grid,    result.xs, result.ys, result.zs)
    # Helix is additive (walls built in solid) — no subtractive channels to carve during assembly
    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_channels_only.jls"), fill(1f0, size(result.solid_grid)), result.xs, result.ys, result.zs)

    return sol, mani_in, mani_out
end

"""
    demo_junction_chamber_helix(; kwargs...) → (sol, mani_in, mani_out)

Chambre hélice (wall-building) pour assemblage junction.
Manifolds coaxiaux radiaux côté bec.
Output: output/{prefix}_{solid,channels}.{stl,jls}
"""
function demo_junction_chamber_helix(;
        F_N            = 10_000.0,
        p_c            = 5e6,
        dome_shape     = :hemisphere,
        L_star         = 1.2,
        resolution     = 0.5,
        Q_flow_m3s     = 2e-3,
        dp_max_Pa      = 20_000.0,
        T_cool_in_K    = 300.0,
        gap_max_mm     = 10.0,
        prefix         = "junction_chamber_helix")

    res = Float32(resolution)

    sol = solve(ChamberHelixCoolingProblem(Float64(F_N), Float64(p_c);
        fluid       = RP1,
        Q_flow_m3s  = Q_flow_m3s,
        dp_max_Pa   = dp_max_Pa,
        T_cool_in_K = T_cool_in_K,
        dome_shape  = dome_shape,
        L_star      = L_star,
        gap_max_mm  = gap_max_mm,
        resolution  = res))

    # Coaxial trunks exit radially from the bec (outside cowl, just below throat).
    R_cowl_t = Float32(sol.params.R_throat_mm)
    wall_t   = Float32(sol.params.wall_t_mm)
    R_trunk  = R_cowl_t + wall_t + 12f0
    z_trunk  = Float32(sol.params.z_throat_mm) - 4f0
    trunk_pt = Vec3(R_trunk, 0f0, z_trunk)

    dp_mani = 200_000.0
    pipe_w  = 0.3

    # Distribute (inner channel layer)
    mani_in  = solve(ManifoldProblem(:distribute, Q_flow_m3s, trunk_pt, sol;
                      topology=:annular, dp_max_Pa=dp_mani, pipe_wall_t=pipe_w,
                      trunk_exit=trunk_pt,
                      trunk_exit_dir=Vec3(1f0, 0f0, 0f0)))

    # Collect (outer channel layer) — coaxial annulus wrapping mani_in
    r_coax   = mani_in.pipe_radius_mm + Float32(pipe_w)
    mani_out = solve(ManifoldProblem(:collect, Q_flow_m3s, trunk_pt, sol;
                      topology=:annular, dp_max_Pa=dp_mani, pipe_wall_t=pipe_w,
                      upstream=mani_in,
                      coaxial_inner_r=Float64(r_coax),
                      trunk_exit=trunk_pt,
                      trunk_exit_dir=Vec3(1f0, 0f0, 0f0)))

    manifolds = ManifoldSolution[mani_in, mani_out]

    mkpath(OUTPUT_DIR)
    result = render_all(sol; prefix=prefix, resolution=res,
                        output_dir=OUTPUT_DIR, carved_manifolds=manifolds)

    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_solid.jls"),    result.solid_grid, result.xs, result.ys, result.zs)
    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_channels.jls"), result.ch_grid,    result.xs, result.ys, result.zs)

    return sol, mani_in, mani_out
end

"""
    demo_junction_helix_all(; kwargs...)

Pipeline complet : spike helix + chamber helix + assemblage final.
Output: output/junction_helix_all_{solid,channels}.stl
"""
function demo_junction_helix_all(;
        F_N             = 10_000.0,
        p_c             = 5e6,
        dome_shape      = :hemisphere,
        L_star          = 1.2,
        resolution      = 0.3,
        Q_chamber_m3s   = 2e-3,
        Q_spike_m3s     = 1e-3,
        dp_max_Pa       = 20_000.0,
        truncation      = 0.4,
        dome_uturn_r_min_mm = 0.0,   # >0 = chamber helix ends earlier (larger U-turn radius near dome)
        formats         = (:vtk,),   # final output formats — (:vtk,), (:stl,), or (:stl, :vtk)
        output_prefix   = "junction_helix_all")

    res = Float32(resolution)
    mkpath(OUTPUT_DIR)

    # ── 1. Solve chamber + its manifolds ─────────────────────────────────────
    ch_sol = solve(ChamberHelixCoolingProblem(Float64(F_N), Float64(p_c);
        fluid       = RP1,
        Q_flow_m3s  = Q_chamber_m3s,
        dp_max_Pa   = dp_max_Pa,
        dome_shape  = dome_shape,
        L_star      = L_star,
        dome_uturn_r_min_mm = dome_uturn_r_min_mm,
        resolution  = res))

    R_cowl_t = Float32(ch_sol.params.R_throat_mm)
    ch_wall_t = Float32(ch_sol.params.wall_t_mm)
    R_trunk  = R_cowl_t + ch_wall_t + 12f0
    z_trunk  = Float32(ch_sol.params.z_throat_mm) - 4f0
    ch_trunk_pt = Vec3(R_trunk, 0f0, z_trunk)
    dp_mani = 200_000.0
    pipe_w  = 0.3

    ch_mani_in  = solve(ManifoldProblem(:distribute, Q_chamber_m3s, ch_trunk_pt, ch_sol;
                          topology=:annular, dp_max_Pa=dp_mani, pipe_wall_t=pipe_w,
                          trunk_exit=ch_trunk_pt, trunk_exit_dir=Vec3(1f0, 0f0, 0f0)))
    r_coax_ch   = ch_mani_in.pipe_radius_mm + Float32(pipe_w)
    ch_mani_out = solve(ManifoldProblem(:collect, Q_chamber_m3s, ch_trunk_pt, ch_sol;
                          topology=:annular, dp_max_Pa=dp_mani, pipe_wall_t=pipe_w,
                          upstream=ch_mani_in, coaxial_inner_r=Float64(r_coax_ch),
                          trunk_exit=ch_trunk_pt, trunk_exit_dir=Vec3(1f0, 0f0, 0f0)))
    ch_manifolds = ManifoldSolution[ch_mani_in, ch_mani_out]

    # ── 2. Solve spike + its manifolds (depends on chamber z_fond) ──────────
    h_base = Float64(physics(ch_sol).z_fond_mm)
    sp_sol = solve(HelixCoolingProblem(F_N, p_c, h_base;
        fluid=RP1, Q_flow_m3s=Q_spike_m3s, dp_max_Pa=dp_max_Pa,
        truncation=truncation, resolution=res))

    z_hi     = Float32(sp_sol.params.h_base_mm)
    sp_trunk_pt = Vec3(0f0, 0f0, z_hi + 30f0)
    sp_mani_in  = solve(ManifoldProblem(:distribute, Q_spike_m3s, sp_trunk_pt, sp_sol;
                          topology=:annular, dp_max_Pa=dp_mani, pipe_wall_t=pipe_w,
                          trunk_exit=sp_trunk_pt, trunk_exit_dir=Vec3(0f0, 0f0, 1f0)))
    r_coax_sp   = sp_mani_in.pipe_radius_mm + Float32(pipe_w)
    sp_mani_out = solve(ManifoldProblem(:collect, Q_spike_m3s, sp_trunk_pt, sp_sol;
                          topology=:annular, dp_max_Pa=dp_mani, pipe_wall_t=pipe_w,
                          upstream=sp_mani_in, coaxial_inner_r=Float64(r_coax_sp),
                          trunk_exit=sp_trunk_pt, trunk_exit_dir=Vec3(0f0, 0f0, 1f0)))
    sp_manifolds = ManifoldSolution[sp_mani_in, sp_mani_out]

    # ── 3. Compute union bbox (chamber + spike + all manifolds) ──────────────
    function _expand(bmin, bmax, b1, b2)
        Vec3(min(bmin[1], b1[1]), min(bmin[2], b1[2]), min(bmin[3], b1[3])),
        Vec3(max(bmax[1], b2[1]), max(bmax[2], b2[2]), max(bmax[3], b2[3]))
    end
    ubmin, ubmax = bbox(ch_sol)
    for m in ch_manifolds; (b1, b2) = bbox(m); ubmin, ubmax = _expand(ubmin, ubmax, b1, b2); end
    let (b1, b2) = bbox(sp_sol); ubmin, ubmax = _expand(ubmin, ubmax, b1, b2); end
    for m in sp_manifolds; (b1, b2) = bbox(m); ubmin, ubmax = _expand(ubmin, ubmax, b1, b2); end
    println("\nUnion bbox: $(ubmin) → $(ubmax)")

    # ── 4. Render both on the SAME union bbox (sparse, grids share dims) ────
    # Intermediates: skip disk writes (formats=()), we only need the grids.
    result_ch = render_all(ch_sol; prefix="junction_chamber_helix", resolution=res,
                            output_dir=OUTPUT_DIR, carved_manifolds=ch_manifolds,
                            bbox_override=(ubmin, ubmax), formats=())
    result_sp = render_all(sp_sol; prefix="junction_spike_helix", resolution=res,
                            output_dir=OUTPUT_DIR, carved_manifolds=sp_manifolds,
                            bbox_override=(ubmin, ubmax), formats=())

    # ── 5. Sparse merge: min-fuse chamber and spike (in place into chamber) ──
    println("\nMerge sparse — chamber+spike → solid+channels")
    sparse_min!(result_ch.solid_grid, result_sp.solid_grid)
    sparse_min!(result_ch.ch_grid,    result_sp.ch_grid)
    println("Merged solid: $(round(memory_bytes(result_ch.solid_grid)/1024^2, digits=1)) MB  " *
            "ch: $(round(memory_bytes(result_ch.ch_grid)/1024^2, digits=1)) MB")

    # ── 6. Export final mesh (format(s) per `formats` kwarg) ────────────────
    solid_path = joinpath(OUTPUT_DIR, "$(output_prefix)_solid")
    ch_path    = joinpath(OUTPUT_DIR, "$(output_prefix)_channels")
    println("\nExport assemblé ($(join(formats, ", ")))...")
    export_mesh(result_ch.solid_grid, result_ch.xs, result_ch.ys, result_ch.zs, solid_path; formats=formats)
    export_mesh(result_ch.ch_grid,    result_ch.xs, result_ch.ys, result_ch.zs, ch_path;    formats=formats)
end

# ============================================================
# CHAMBRE
# ============================================================

"""
    demo_chamber_raw(; F_N, p_c, resolution) → ChamberSolution

Géométrie seule (paroi structurale, pas de canaux).
Output: output/chamber_raw_solid.stl
"""
function demo_chamber_raw(;
        F_N        = 10_000.0,
        p_c        = 5e6,
        resolution = 0.5)

    ch_sol = solve(ChamberProblem(Float64(F_N), Float64(p_c)))
    println(ch_sol)
    mkpath(OUTPUT_DIR)
    render_all(ch_sol; prefix="chamber_raw", resolution=Float32(resolution),
               output_dir=OUTPUT_DIR)
    return ch_sol
end

"""
    demo_chamber_cool(; kwargs...) → CoolingSolution

Chambre + canaux longitudinaux NLP-optimisés.
Output: output/chamber_{solid,channels}.stl
"""
function demo_chamber_cool(;
        F_N               = 10_000.0,
        p_c               = 5e6,
        n_channels        = nothing,
        Q_flow_m3s        = 2e-3,
        dp_max_Pa_ch      = 500_000.0,
        channel_aspect_ratio = 4.0,
        resolution        = 0.5)

    ch_geo = solve(ChamberProblem(Float64(F_N), Float64(p_c)))
    ch_sol = solve(ChamberCoolingProblem(ch_geo;
                       Q_flow_m3s           = Q_flow_m3s,
                       dp_max_Pa_ch         = dp_max_Pa_ch,
                       n_channels           = n_channels,
                       channel_aspect_ratio = channel_aspect_ratio))
    println(ch_sol)
    mkpath(OUTPUT_DIR)
    render_all(ch_sol; prefix="chamber", resolution=Float32(resolution),
               output_dir=OUTPUT_DIR)
    return ch_sol
end

"""
    demo_chamber_helix(; kwargs...) → ChamberHelixCoolingSolution

Chambre avec refroidissement par hélice double couche (wall-building) — comme le spike helix.
Output: output/chamber_helix_{solid,channels}.stl
"""
function demo_chamber_helix(;
        F_N            = 10_000.0,
        p_c            = 5e6,
        dome_shape     = :hemisphere,
        L_star         = 1.2,
        Q_flow_m3s     = 1e-3,
        dp_max_Pa      = 20_000.0,
        T_cool_in_K    = 300.0,
        gap_max_mm     = 10.0,
        dome_uturn_r_min_mm = 0.0,   # >0 = helix ends earlier (larger U-turn radius near dome)
        formats        = (:vtk,),
        resolution     = 0.3)

    sol = solve(ChamberHelixCoolingProblem(Float64(F_N), Float64(p_c);
        fluid       = RP1,
        Q_flow_m3s  = Q_flow_m3s,
        dp_max_Pa   = dp_max_Pa,
        T_cool_in_K = T_cool_in_K,
        dome_shape  = dome_shape,
        L_star      = L_star,
        gap_max_mm  = gap_max_mm,
        dome_uturn_r_min_mm = dome_uturn_r_min_mm,
        resolution  = Float32(resolution)))

    mkpath(OUTPUT_DIR)
    render_all(sol; prefix="chamber_helix", resolution=Float32(resolution),
               output_dir=OUTPUT_DIR, formats=formats)
    return sol
end

"""
    demo_chamber_manifolds(; kwargs...) → (ch_sol, mani_distrib, mani_collect)

Chambre + canaux + manifolds annulaires (distributeur bec, collecteur fond).
Output: output/chamber_mani_{solid,channels}.stl
"""
function demo_chamber_manifolds(;
        F_N               = 10_000.0,
        p_c               = 5e6,
        n_channels        = nothing,
        Q_flow_m3s        = 2e-3,
        dp_max_Pa_ch      = 500_000.0,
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

    p = physics(ch_geo)   # wall_t_mm, R_cowl_t_mm, z_exit_mm, z_fond_mm

    R_trunk_distrib = Float32(p.R_cowl_t_mm + p.wall_t_mm + 5f0)
    trunk_distrib   = Vec3(R_trunk_distrib, 0f0, Float32(p.z_exit_mm))
    mani_distrib    = solve(ManifoldProblem(:distribute, Q_flow_m3s, trunk_distrib, ch_sol;
                            topology=:annular, dp_max_Pa=dp_max_Pa, wall_margin=0.0))
    mani_collect    = solve(ManifoldProblem(:collect, Q_flow_m3s, ch_sol;
                            topology=:annular, dp_max_Pa=dp_max_Pa, upstream=mani_distrib))

    mkpath(OUTPUT_DIR)
    render_all(ch_sol; prefix="chamber_mani", resolution=Float32(resolution),
               output_dir=OUTPUT_DIR,
               carved_manifolds=ManifoldSolution[mani_distrib, mani_collect])

    println(mani_distrib)
    println(mani_collect)
    return ch_sol, mani_distrib, mani_collect
end

# ============================================================
# JUNCTION — spike + chambre → assemblage STL final
# ============================================================

"""
    demo_junction_spike(; kwargs...) → (cool_sol, mani_in, mani_out)

Voxelise le spike (SpikeCoolingProblem NLP + infill) et sauvegarde les grilles.
Doit être lancé avant `demo_junction_assemble()`.
"""
function demo_junction_spike(chamber_sol::ChamberSolution;
        resolution     = 0.5,
        Q_flow_m3s     = 2e-4,
        dp_max_Pa      = 10e6,
        with_infill    = true,
        lattice_t      = 0.3f0,
        min_volume_mm3 = 200,
        prefix         = "junction_spike")

    ch_prob = chamber_sol.problem
    F_N     = ch_prob.F_N
    p_c     = ch_prob.p_c_Pa
    res     = Float32(resolution)
    params  = size_aerospike(F_N, p_c; cowl_factor=ch_prob.cowl_factor)
    h_base  = Float32(physics(chamber_sol).z_fond_mm)
    geo     = spike_setup(params; h_base=h_base)

    cool_sol = solve(SpikeCoolingProblem(F_N, p_c, chamber_sol;
        cowl_factor          = ch_prob.cowl_factor,
        Q_flow_m3s           = Q_flow_m3s,
        dp_max_Pa            = dp_max_Pa,
        T_wall_max_K         = 2500.0,
        fluid                = LOX,
        resolution           = res,
        channel_depth_mm     = 1.0,
        r_min_mm             = 0.7,
        n_channels           = 12,
        path_method          = :screw,
        spiral_turns         = 1.5))

    # mani_out : collecteur axial (dome) à la pointe → tube axial vers le haut
    trunk_out = Vec3(0f0, 0f0, Float32(h_base + 2f0))
    mani_out  = solve(ManifoldProblem(:collect, 2e-5, trunk_out, cool_sol;
                      topology=:dome, dp_max_Pa=dp_max_Pa, upstream=cool_sol))

    # mani_in : anneau distributeur au niveau des ports d'entrée, à l'extérieur radial du corps
    # Même approche que les manifolds de la chambre : trunk positionné radialement à l'extérieur,
    # au même niveau z que les ports d'entrée des canaux.
    ports_in  = port_positions(cool_sol)
    z_in      = Float32(sum(p[3] for p in ports_in) / length(ports_in))
    R_trunk   = geo.R_mount + 10f0
    # Exit: outside the spike, at same height as trunk_out, going +Z (parallel)
    trunk_in  = Vec3(R_trunk, 0f0, Float32(h_base + 4f0))
    mani_in   = solve(ManifoldProblem(:distribute, 2e-5, trunk_in, cool_sol;
                      topology=:annular, dp_max_Pa=dp_max_Pa, upstream=mani_out,
                      wall_margin=0.0, pipe_wall_t=1.5,
                      trunk_exit=trunk_in,
                      trunk_exit_dir=Vec3(0f0, 0f0, 1f0)))

    bmin, bmax = bbox(cool_sol)
    manifolds  = ManifoldSolution[mani_in, mani_out]

    infill_sol = if with_infill
        println("\n=== infill spike ===")
        solve(InfillProblem(mani_in, 2.0;
              min_volume_mm3 = min_volume_mm3,
              lattice_fn     = (p, t) -> sdf_gyroid(p, 0.25f0, t),
              lattice_t      = lattice_t))
    else
        nothing
    end

    println("\n=== voxelise spike solid ===")
    grid, ch_grid, xs, ys, zs = voxelize_scene(cool_sol, bmin, bmax, res;
        manifolds=manifolds, infill=infill_sol)

    ch_grid_only = fill(1.0f0, size(grid))
    _dummy_solid = fill(-1.0f0, size(grid))
    cool_sol._carve!(_dummy_solid, ch_grid_only, xs, ys, zs)

    mkpath(OUTPUT_DIR)
    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_solid.jls"),        grid,         xs, ys, zs)
    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_channels.jls"),     ch_grid,      xs, ys, zs)
    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_channels_only.jls"),ch_grid_only, xs, ys, zs)

    return cool_sol, mani_in, mani_out
end

"""
    demo_junction_chamber(; kwargs...) → (ch_geo, ch_sol, mani_distrib, mani_collect)

Voxelise la chambre (ChamberCoolingProblem NLP + manifolds) et sauvegarde les grilles.
Doit être lancé avant `demo_junction_assemble()`.
"""
function demo_junction_chamber(;
        F_N               = 10_000.0,
        p_c               = 5e6,
        cowl_factor       = 1.5,
        n_channels        = nothing,
        Q_flow_m3s        = 2e-3,
        dp_max_Pa_ch      = 500_000.0,
        wall_t_min_mm     = 2.0,
        z_entry_offset_mm = 15.0,
        z_exit_offset_mm  = 1.0,
        resolution        = 0.35,
        dp_max_Pa         = 20_000.0,
        dome_shape        = :hemisphere,
        L_star            = 1.2,
        prefix            = "junction_chamber")

    res    = Float32(resolution)
    ch_geo = solve(ChamberProblem(Float64(F_N), Float64(p_c);
                                  cowl_factor       = cowl_factor,
                                  wall_t_min_mm     = wall_t_min_mm,
                                  z_entry_offset_mm = z_entry_offset_mm,
                                  z_exit_offset_mm  = z_exit_offset_mm,
                                  dome_shape        = dome_shape,
                                  L_star            = L_star))
    ch_sol = solve(ChamberCoolingProblem(ch_geo;
                                  n_channels        = n_channels,
                                  Q_flow_m3s        = Q_flow_m3s,
                                  dp_max_Pa_ch      = dp_max_Pa_ch))
    p      = physics(ch_geo)

    R_trunk_distrib = Float32(p.R_cowl_t_mm + p.wall_t_mm + 5f0)
    trunk_distrib   = Vec3(R_trunk_distrib, 0f0, Float32(p.z_exit_mm))
    mani_distrib    = solve(ManifoldProblem(:distribute, Q_flow_m3s, trunk_distrib, ch_sol;
                            topology=:annular, dp_max_Pa=dp_max_Pa, wall_margin=0.0))
    mani_collect    = solve(ManifoldProblem(:collect, Q_flow_m3s, ch_sol;
                            topology=:annular, dp_max_Pa=dp_max_Pa, upstream=mani_distrib))

    manifolds  = ManifoldSolution[mani_distrib, mani_collect]

    # Extend bbox to include manifolds
    bmin, bmax = bbox(ch_sol)
    for m in manifolds
        mb1, mb2 = bbox(m)
        bmin = Vec3(min(bmin[1], mb1[1]), min(bmin[2], mb1[2]), min(bmin[3], mb1[3]))
        bmax = Vec3(max(bmax[1], mb2[1]), max(bmax[2], mb2[2]), max(bmax[3], mb2[3]))
    end

    println("\n=== voxelise chamber solid ===")
    grid, ch_grid, xs, ys, zs = voxelize_scene(ch_sol, bmin, bmax, res;
        manifolds=manifolds)

    mkpath(OUTPUT_DIR)
    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_solid.jls"),    grid,    xs, ys, zs)
    save_voxel_grid(joinpath(OUTPUT_DIR, "$(prefix)_channels.jls"), ch_grid, xs, ys, zs)

    return ch_geo, ch_sol, mani_distrib, mani_collect
end

"""
    demo_junction_assemble(; spike_prefix, chamber_prefix, output_prefix, kwargs...)

Charge les grilles spike et chambre, les combine par union voxel (min()),
et exporte les STL assemblés.
"""
function demo_junction_assemble(;
        spike_prefix   = "junction_spike",
        chamber_prefix = "junction_chamber",
        output_prefix  = "junction",
        spike_z_offset = 0.0,
        spike_r_scale  = 1.0,
        post_radius_mm = 0.0)

    sp_solid_path  = joinpath(OUTPUT_DIR, "$(spike_prefix)_solid.jls")
    sp_ch_path     = joinpath(OUTPUT_DIR, "$(spike_prefix)_channels.jls")
    sp_chonly_path = joinpath(OUTPUT_DIR, "$(spike_prefix)_channels_only.jls")
    ch_solid_path  = joinpath(OUTPUT_DIR, "$(chamber_prefix)_solid.jls")
    ch_ch_path     = joinpath(OUTPUT_DIR, "$(chamber_prefix)_channels.jls")

    for f in [sp_solid_path, sp_ch_path, sp_chonly_path, ch_solid_path, ch_ch_path]
        isfile(f) || error("Fichier manquant : $f\nLancer demo_junction_spike() et demo_junction_chamber() d'abord.")
    end

    g_sp, xs_sp, ys_sp, zs_sp = load_voxel_grid(sp_solid_path)
    g_ch_sp, _, _, _           = load_voxel_grid(sp_ch_path)
    g_ch_sp_only, _, _, _      = load_voxel_grid(sp_chonly_path)
    g_ch, xs_ch, ys_ch, zs_ch = load_voxel_grid(ch_solid_path)
    g_ch_ch, _, _, _           = load_voxel_grid(ch_ch_path)

    zs_sp = zs_sp .+ Float32(spike_z_offset)
    xs_sp = xs_sp .* Float32(spike_r_scale)
    ys_sp = ys_sp .* Float32(spike_r_scale)

    if spike_z_offset != 0.0 || spike_r_scale != 1.0
        @printf("spike_z_offset = +%.1fmm  spike_r_scale = %.4f\n", spike_z_offset, spike_r_scale)
    end

    x_min = min(first(xs_sp), first(xs_ch));  x_max = max(last(xs_sp), last(xs_ch))
    y_min = min(first(ys_sp), first(ys_ch));  y_max = max(last(ys_sp), last(ys_ch))
    z_min = min(first(zs_sp), first(zs_ch));  z_max = max(last(zs_sp), last(zs_ch))

    dx = min(xs_ch[2] - xs_ch[1], abs(xs_sp[2] - xs_sp[1]) / Float32(spike_r_scale))
    xs = range(x_min, x_max; step=dx) |> collect
    ys = range(y_min, y_max; step=dx) |> collect
    zs = range(z_min, z_max; step=dx) |> collect
    nx, ny, nz = length(xs), length(ys), length(zs)

    @printf("Assemblage — grid %d×%d×%d = %d voxels  dx=%.2fmm\n",
            nx, ny, nz, nx*ny*nz, dx)

    function resample(g_src, xs_src, ys_src, zs_src, xs_dst, ys_dst, zs_dst)
        g_dst = fill(1.0f0, length(xs_dst), length(ys_dst), length(zs_dst))
        xi_lo = searchsortedfirst(xs_dst, first(xs_src)); xi_hi = searchsortedlast(xs_dst, last(xs_src))
        yi_lo = searchsortedfirst(ys_dst, first(ys_src)); yi_hi = searchsortedlast(ys_dst, last(ys_src))
        zi_lo = searchsortedfirst(zs_dst, first(zs_src)); zi_hi = searchsortedlast(zs_dst, last(zs_src))
        for k in zi_lo:zi_hi, j in yi_lo:yi_hi, i in xi_lo:xi_hi
            ii = clamp(round(Int, (xs_dst[i] - first(xs_src)) / (xs_src[2]-xs_src[1])) + 1, 1, size(g_src,1))
            jj = clamp(round(Int, (ys_dst[j] - first(ys_src)) / (ys_src[2]-ys_src[1])) + 1, 1, size(g_src,2))
            kk = clamp(round(Int, (zs_dst[k] - first(zs_src)) / (zs_src[2]-zs_src[1])) + 1, 1, size(g_src,3))
            g_dst[i,j,k] = g_src[ii,jj,kk]
        end
        g_dst
    end

    g_ch_r         = resample(g_ch,         xs_ch, ys_ch, zs_ch, xs, ys, zs)
    g_ch_ch_r      = resample(g_ch_ch,      xs_ch, ys_ch, zs_ch, xs, ys, zs)
    g_sp_r         = resample(g_sp,         xs_sp, ys_sp, zs_sp, xs, ys, zs)
    g_ch_sp_r      = resample(g_ch_sp,      xs_sp, ys_sp, zs_sp, xs, ys, zs)
    g_ch_sp_only_r = resample(g_ch_sp_only, xs_sp, ys_sp, zs_sp, xs, ys, zs)

    solid_grid = min.(g_sp_r, g_ch_r)
    ch_grid    = min.(g_ch_sp_r, g_ch_ch_r)
    solid_grid[g_ch_sp_only_r .< 0] .= 1.0f0

    if post_radius_mm > 0
        z_post_lo = last(zs_sp); z_post_hi = last(zs_ch)
        iz_lo = searchsortedfirst(zs, Float32(z_post_lo))
        iz_hi = searchsortedlast(zs,  Float32(z_post_hi))
        r2_max = Float32(post_radius_mm)^2
        @printf("Fût central : r=%.1fmm  z=[%.1f, %.1f]mm\n", post_radius_mm, z_post_lo, z_post_hi)
        Threads.@threads for ix in 1:nx
            for iy in 1:ny
                r2 = xs[ix]^2 + ys[iy]^2
                r2 <= r2_max || continue
                for iz in iz_lo:iz_hi
                    solid_grid[ix, iy, iz] = -1.0f0
                end
            end
        end
    end

    solid_path = joinpath(OUTPUT_DIR, "$(output_prefix)_solid.stl")
    ch_path    = joinpath(OUTPUT_DIR, "$(output_prefix)_channels.stl")

    println("\nExport STL assemblé...")
    export_stl(solid_grid, xs, ys, zs, solid_path)
    println("STL : $solid_path")
    export_stl(ch_grid, xs, ys, zs, ch_path)
    println("STL : $ch_path")
end

# ─────────────────────────────────────────────────────────────
if abspath(PROGRAM_FILE) == @__FILE__
    demo_spike_raw()
end
