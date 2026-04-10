# ============================================================
#  demo_junction.jl — Assemblage spike + chambre de combustion
#
#  Workflow en 3 étapes indépendantes :
#    demo_junction_spike()     # 1. voxelise le spike → grid sauvegardée
#    demo_junction_chamber()   # 2. voxelise la chambre → grid sauvegardée
#    demo_junction_assemble()  # 3. combine les 2 grilles → STL final
# ============================================================

@isdefined(GaSdf) || eval(:(using GaSdf))
using Printf
using Serialization

const OUTPUT_DIR_J = joinpath(@__DIR__, "..", "output")

# ─────────────────────────────────────────────────────────────
# Helpers save/load grilles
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

# ─────────────────────────────────────────────────────────────
# Étape 1 — Spike
# ─────────────────────────────────────────────────────────────

"""
    demo_junction_spike(; kwargs...)

Résout et voxelise le spike (avec canaux + manifolds).
Sauvegarde la grille solide et la grille canaux dans output/.
"""
function demo_junction_spike(;
        F_N            = 10_000.0,
        p_c            = 5e6,
        cowl_factor    = 1.5,
        resolution     = 0.5,
        dp_max_Pa      = 20_000.0,
        with_infill    = true,
        lattice_t      = 0.3f0,
        min_volume_mm3 = 200,
        prefix         = "junction_spike")

    res    = Float32(resolution)
    params = size_aerospike(Float64(F_N), Float64(p_c); cowl_factor=cowl_factor)

    # Allonger le corps du spike jusqu'au fond de chambre
    ch_geo  = chamber_setup(params)
    h_base  = ch_geo.z_fond          # corps monte jusqu'à la calotte
    geo     = spike_setup(params; h_base=h_base)
    L_spike = geo.L_spike

    cap_h_entry = 8f0; cap_h_exit = 3f0
    entry_fn = p -> -(p[3] - (h_base - cap_h_entry))
    exit_fn  = p ->   p[3] + (L_spike - cap_h_exit)

    cool_sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, geo.spike_hot;
        solid            = geo.spike_sdf,
        channel_depth_mm = 2.0,
        fluid            = LOX,
        n_channels       = 12,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = geo.bbox_min,
        bbox_max         = geo.bbox_max,
        resolution       = res,
        path_method      = :field,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - cap_h_entry),
        z_tip            = Float64(-L_spike + cap_h_exit)))

    trunk_out = Vec3(0f0, 0f0, Float32(h_base + 2f0))
    mani_out  = solve(ManifoldProblem(:collect, 2e-5, trunk_out, cool_sol;
                      topology=:dome, dp_max_Pa=dp_max_Pa, upstream=cool_sol))
    trunk_in  = Vec3(0f0, 2f0, Float32(h_base + 4f0))
    mani_in   = solve(ManifoldProblem(:distribute, 2e-5, trunk_in, cool_sol;
                      topology=:annular, dp_max_Pa=dp_max_Pa, upstream=mani_out))

    bmin, bmax = bbox(cool_sol)
    cr = cool_sol.channel_radius_mm
    wt = Float32(cool_sol.problem.channel_depth_mm)

    println("\n=== voxelise spike solid ===")
    # Étape 1 : solide de base (rapide — SDF sans canaux)
    grid, xs, ys, zs = voxelize(cool_sol._solid_sdf, bmin, bmax, res)

    # Étape 2 : creuser les canaux (spike — 12 canaux espacés, pas besoin de CPS)
    ch_grid       = fill(1.0f0, size(grid))
    carve_channels!(grid, ch_grid, xs, ys, zs, cool_sol.paths, cr)
    ch_grid_only  = copy(ch_grid)   # canaux seuls, sans manifolds — pour l'assemblage

    # Étape 3 : manifolds (trunk solide + cavité/anneau CPS creusés)
    for m in [mani_in, mani_out]
        (mbmin, mbmax) = bbox(m)
        paint_sdf!(grid,    xs, ys, zs, trunk_outer_sdf(m), mbmin, mbmax)
        carve_sdf!(grid,    xs, ys, zs, geometry_sdf(m),    mbmin, mbmax)
        paint_sdf!(ch_grid, xs, ys, zs, geometry_sdf(m),    mbmin, mbmax)
    end

    # Étape 4 (optionnelle) : infill gyroid dans le cœur du spike
    if with_infill
        println("\n=== infill spike ===")
        infill_sol = solve(InfillProblem(mani_in, 2.0;
                           min_volume_mm3 = min_volume_mm3,
                           lattice_fn     = (p, t) -> sdf_gyroid(p, 0.25f0, t),
                           lattice_t      = lattice_t))
        recompute_sdf!(grid, res)
        apply_infill!(grid, xs, ys, zs, infill_sol)
    end

    mkpath(OUTPUT_DIR_J)
    save_voxel_grid(joinpath(OUTPUT_DIR_J, "$(prefix)_solid.jls"), grid, xs, ys, zs)
    save_voxel_grid(joinpath(OUTPUT_DIR_J, "$(prefix)_channels.jls"), ch_grid, xs, ys, zs)
    save_voxel_grid(joinpath(OUTPUT_DIR_J, "$(prefix)_channels_only.jls"), ch_grid_only, xs, ys, zs)

    return cool_sol, mani_in, mani_out
end

# ─────────────────────────────────────────────────────────────
# Étape 2 — Chambre
# ─────────────────────────────────────────────────────────────

"""
    demo_junction_chamber(; kwargs...)

Résout et voxelise la chambre (avec canaux + manifolds).
Sauvegarde la grille solide et la grille canaux dans output/.
"""
function demo_junction_chamber(;
        F_N               = 10_000.0,
        p_c               = 5e6,
        cowl_factor       = 1.5,
        n_channels        = nothing,
        Q_flow_m3s        = 8e-5,
        dp_max_Pa_ch      = 10_000.0,
        wall_t_min_mm     = 2.0,
        z_entry_offset_mm = 15.0,  # mm depuis z_top — réserver place aux injecteurs
        z_exit_offset_mm  = 1.0,
        resolution        = 0.35,
        dp_max_Pa         = 20_000.0,
        prefix            = "junction_chamber")

    res    = Float32(resolution)
    ch_sol = solve(ChamberProblem(Float64(F_N), Float64(p_c);
                                  cowl_factor       = cowl_factor,
                                  n_channels        = n_channels,
                                  Q_flow_m3s        = Q_flow_m3s,
                                  dp_max_Pa_ch      = dp_max_Pa_ch,
                                  wall_t_min_mm     = wall_t_min_mm,
                                  z_entry_offset_mm = z_entry_offset_mm,
                                  z_exit_offset_mm  = z_exit_offset_mm))
    p      = physics(ch_sol)

    R_trunk_distrib = Float32(p.R_cowl_t_mm + p.wall_t_mm + 5f0)
    trunk_distrib   = Vec3(R_trunk_distrib, 0f0, Float32(p.z_exit_mm))
    mani_distrib    = solve(ManifoldProblem(:distribute, Q_flow_m3s, trunk_distrib, ch_sol;
                            topology=:annular, dp_max_Pa=dp_max_Pa, wall_margin=0.0))
    mani_collect    = solve(ManifoldProblem(:collect, Q_flow_m3s, ch_sol;
                            topology=:annular, dp_max_Pa=dp_max_Pa, upstream=mani_distrib))

    bmin, bmax = bbox(ch_sol)
    cr = ch_sol.channel_radius_mm
    wt = physics(ch_sol).wall_t_mm

    println("\n=== voxelise chamber solid ===")
    # Étape 1 : solide de base (rapide — SDF analytique simple)
    grid, xs, ys, zs = voxelize(geometry_sdf(ch_sol), bmin, bmax, res)

    # Étape 2 : creuser les canaux avec CPS
    ch_grid = fill(1.0f0, size(grid))
    ph = physics(ch_sol)
    if ph.channel_aspect_ratio > 1f0
        hw = Float32(ph.channel_width_mm)  / 2f0
        hh = Float32(ph.channel_height_mm) / 2f0
        carve_channels_cps!(grid, ch_grid, xs, ys, zs, ch_sol.cooling_paths, hw, hh; wall_t=Float32(wt))
    else
        carve_channels_cps!(grid, ch_grid, xs, ys, zs, ch_sol.cooling_paths, cr; wall_t=Float32(wt))
    end

    # End-caps aux extrémités pour connexion propre au manifold
    entry_caps = [path[1:min(2,end)] for path in ch_sol.cooling_paths]
    exit_caps  = [path[max(1,end-1):end] for path in ch_sol.cooling_paths]
    carve_channels!(grid, ch_grid, xs, ys, zs, entry_caps, cr)
    carve_channels!(grid, ch_grid, xs, ys, zs, exit_caps,  cr)

    # Étape 3 : manifolds (trunk solide + anneau CPS creusé)
    for m in [mani_distrib, mani_collect]
        (mbmin, mbmax) = bbox(m)
        paint_sdf!(grid,    xs, ys, zs, trunk_outer_sdf(m), mbmin, mbmax)
        carve_sdf!(grid,    xs, ys, zs, geometry_sdf(m),    mbmin, mbmax)
        paint_sdf!(ch_grid, xs, ys, zs, geometry_sdf(m),    mbmin, mbmax)
    end

    mkpath(OUTPUT_DIR_J)
    save_voxel_grid(joinpath(OUTPUT_DIR_J, "$(prefix)_solid.jls"), grid, xs, ys, zs)
    save_voxel_grid(joinpath(OUTPUT_DIR_J, "$(prefix)_channels.jls"), ch_grid, xs, ys, zs)

    return ch_sol, mani_distrib, mani_collect
end

# ─────────────────────────────────────────────────────────────
# Étape 3 — Assemblage
# ─────────────────────────────────────────────────────────────

"""
    demo_junction_assemble(; spike_prefix, chamber_prefix, output_prefix)

Charge les grilles spike et chambre, les combine par union voxel (min.()),
et exporte les STL assemblés.

Les grilles n'ont pas besoin d'être à la même résolution ou bbox —
la chambre est re-échantillonnée dans la bbox du spike si nécessaire.
"""
function demo_junction_assemble(;
        spike_prefix   = "junction_spike",
        chamber_prefix = "junction_chamber",
        output_prefix  = "junction",
        spike_z_offset = 0.0,    # mm — décale le spike vers +z (dans la chambre)
        spike_r_scale  = 1.0,   # — agrandit le spike radialement (compense l'aire de gorge)
        post_radius_mm = 0.0)   # mm — fût central reliant base spike → fond de chambre (0 = désactivé)

    sp_solid_path    = joinpath(OUTPUT_DIR_J, "$(spike_prefix)_solid.jls")
    sp_ch_path       = joinpath(OUTPUT_DIR_J, "$(spike_prefix)_channels.jls")
    sp_chonly_path   = joinpath(OUTPUT_DIR_J, "$(spike_prefix)_channels_only.jls")
    ch_solid_path    = joinpath(OUTPUT_DIR_J, "$(chamber_prefix)_solid.jls")
    ch_ch_path       = joinpath(OUTPUT_DIR_J, "$(chamber_prefix)_channels.jls")

    for f in [sp_solid_path, sp_ch_path, sp_chonly_path, ch_solid_path, ch_ch_path]
        isfile(f) || error("Fichier manquant : $f\nLancer demo_junction_spike() et demo_junction_chamber() d'abord.")
    end

    g_sp, xs_sp, ys_sp, zs_sp = load_voxel_grid(sp_solid_path)
    g_ch_sp, _, _, _           = load_voxel_grid(sp_ch_path)
    g_ch_sp_only, _, _, _      = load_voxel_grid(sp_chonly_path)
    g_ch, xs_ch, ys_ch, zs_ch = load_voxel_grid(ch_solid_path)
    g_ch_ch, _, _, _           = load_voxel_grid(ch_ch_path)

    # Décalage du spike dans la chambre
    zs_sp = zs_sp .+ Float32(spike_z_offset)

    # Mise à l'échelle radiale du spike (pour conserver l'aire de gorge après décalage)
    xs_sp = xs_sp .* Float32(spike_r_scale)
    ys_sp = ys_sp .* Float32(spike_r_scale)

    if spike_z_offset != 0.0 || spike_r_scale != 1.0
        @printf("spike_z_offset = +%.1fmm  spike_r_scale = %.4f\n", spike_z_offset, spike_r_scale)
    end

    # ── Bbox commune ──────────────────────────────────────────────────────────
    x_min = min(first(xs_sp), first(xs_ch));  x_max = max(last(xs_sp), last(xs_ch))
    y_min = min(first(ys_sp), first(ys_ch));  y_max = max(last(ys_sp), last(ys_ch))
    z_min = min(first(zs_sp), first(zs_ch));  z_max = max(last(zs_sp), last(zs_ch))

    # Résolution = la plus fine des deux grilles (avant scaling)
    dx = min(xs_ch[2] - xs_ch[1], abs(xs_sp[2] - xs_sp[1]) / Float32(spike_r_scale))
    xs = range(x_min, x_max; step=dx) |> collect
    ys = range(y_min, y_max; step=dx) |> collect
    zs = range(z_min, z_max; step=dx) |> collect
    nx, ny, nz = length(xs), length(ys), length(zs)

    @printf("Assemblage — grid %d×%d×%d = %d voxels  dx=%.2fmm\n",
            nx, ny, nz, nx*ny*nz, dx)

    # ── Helper : re-échantillonne une grille source dans le repère cible ──────
    function resample(g_src, xs_src, ys_src, zs_src, xs_dst, ys_dst, zs_dst)
        g_dst = fill(1.0f0, length(xs_dst), length(ys_dst), length(zs_dst))
        xi_lo, xi_hi = searchsortedfirst(xs_dst, first(xs_src)), searchsortedlast(xs_dst, last(xs_src))
        yi_lo, yi_hi = searchsortedfirst(ys_dst, first(ys_src)), searchsortedlast(ys_dst, last(ys_src))
        zi_lo, zi_hi = searchsortedfirst(zs_dst, first(zs_src)), searchsortedlast(zs_dst, last(zs_src))
        for k in zi_lo:zi_hi, j in yi_lo:yi_hi, i in xi_lo:xi_hi
            # nearest-neighbor lookup dans g_src
            ii = clamp(round(Int, (xs_dst[i] - first(xs_src)) / (xs_src[2]-xs_src[1])) + 1, 1, size(g_src,1))
            jj = clamp(round(Int, (ys_dst[j] - first(ys_src)) / (ys_src[2]-ys_src[1])) + 1, 1, size(g_src,2))
            kk = clamp(round(Int, (zs_dst[k] - first(zs_src)) / (zs_src[2]-zs_src[1])) + 1, 1, size(g_src,3))
            g_dst[i,j,k] = g_src[ii,jj,kk]
        end
        g_dst
    end

    # Re-échantillonne chambre dans la grille commune
    g_ch_r    = resample(g_ch,    xs_ch, ys_ch, zs_ch, xs, ys, zs)
    g_ch_ch_r = resample(g_ch_ch, xs_ch, ys_ch, zs_ch, xs, ys, zs)

    # Re-échantillonne spike dans la grille commune
    g_sp_r    = resample(g_sp,    xs_sp, ys_sp, zs_sp, xs, ys, zs)
    g_ch_sp_r      = resample(g_ch_sp,      xs_sp, ys_sp, zs_sp, xs, ys, zs)
    g_ch_sp_only_r = resample(g_ch_sp_only, xs_sp, ys_sp, zs_sp, xs, ys, zs)

    # ── Union voxel ───────────────────────────────────────────────────────────
    solid_grid = min.(g_sp_r, g_ch_r)            # union des deux solides
    ch_grid    = min.(g_ch_sp_r, g_ch_ch_r)      # union des canaux des deux pièces

    # Restaurer les cavités spike effacées par le solide chambre :
    # canaux + manifolds (les trunks traversent physiquement le fond de chambre → trous intentionnels)
    solid_grid[g_ch_sp_r .< 0] .= 1.0f0

    # ── Fût central spike → fond de chambre ───────────────────────────────────
    if post_radius_mm > 0
        z_post_lo = last(zs_sp)          # sommet du spike (après offset)
        z_post_hi = last(zs_ch)          # fond de chambre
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

    solid_path = joinpath(OUTPUT_DIR_J, "$(output_prefix)_solid.stl")
    ch_path    = joinpath(OUTPUT_DIR_J, "$(output_prefix)_channels.stl")

    println("\nExport STL assemblé...")
    export_stl(solid_grid, xs, ys, zs, solid_path)
    println("STL : $solid_path")
    export_stl(ch_grid, xs, ys, zs, ch_path)
    println("STL : $ch_path")
end
