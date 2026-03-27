# ============================================================
#  demo_topopt_spike.jl — Optimisation structurale du spike
#
#  Chaîne CEM :
#    spike_setup → CoolingProblem → CoolingSolution
#      → Lamé thin-wall (t_mm)
#        → TopOptProblem (SIMP mécanique)
#          → TopOptSolution → STL
#
#  Contraintes passives :
#    passive_solid : coque de paroi de t_mm (doit rester solide — Lamé)
#    passive_void  : canaux de refroidissement (restent vides)
#    libre         : volume intérieur → topopt décide
#
#  Charge mécanique : poussée axiale F_N répartie sur la face bout du spike
#  Encastrement     : face de montage (z = h_base)
# ============================================================

using GaSdf, Printf
import Ferrite: ConstraintHandler, Dirichlet, add!, close!, update!,
                addnodeset!, getnodeset, getfacetset, ndofs

const OUTPUT_DIR = joinpath(@__DIR__, "..", "output")

"""
    demo_topopt_spike(; kwargs...) → TopOptSolution

Optimise la distribution de matière dans le corps du spike
sous charge de poussée axiale, avec coque de paroi Lamé imposée.

# Arguments
- `F_N`            : poussée [N] (défaut 10 000)
- `p_c`            : pression chambre [Pa] (défaut 5 MPa)
- `n_ch`           : nombre de canaux (défaut 12)
- `resolution_mm`  : résolution topopt [mm] (défaut 4.0)
- `volfrac`        : fraction volumique cible (défaut 0.3)
- `maxiter`        : budget itérations SIMP (défaut 120)
- `material`       : matériau pour Lamé (défaut INCONEL718)
"""
function demo_topopt_spike(;
        F_N           = 10_000.0,
        p_c           = 5e6,
        n_ch          = 12,
        resolution_mm = 4.0,
        volfrac       = 0.3,
        maxiter       = 120,
        material      = INCONEL718)

    mkpath(OUTPUT_DIR)
    F_N = Float64(F_N)
    p_c = Float64(p_c)

    # ── 1. Géométrie + canaux ────────────────────────────────────────────────
    params  = size_aerospike(F_N, p_c)
    geo     = spike_setup(params)
    h_base  = geo.h_base
    L_spike = geo.L_spike

    cap_h_entry = 8f0
    cap_h_exit  = 3f0

    cool_sol = solve(CoolingProblem(
        2e-5, 293.0, 50_000.0, geo.spike_hot;
        solid            = geo.spike_sdf,
        channel_depth_mm = 2.0,
        channel_d_mm     = 1.0,
        fluid            = LOX,
        n_channels       = n_ch,
        entry_zone       = p -> -(p[3] - (h_base - cap_h_entry)),
        exit_zone        = p ->   p[3] + (L_spike - cap_h_exit),
        bbox_min         = geo.bbox_min,
        bbox_max         = geo.bbox_max,
        resolution       = 1.5f0,
        path_method      = :field,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - cap_h_entry),
        z_tip            = Float64(-L_spike + cap_h_exit)))

    # ── 2. Lamé thin-wall : épaisseur minimale de paroi ─────────────────────
    # t = P · R / σ_adm  (paroi mince, pression interne)
    σ_adm = material.σ_y_Pa / material.safety_factor
    t_mm  = Float32(p_c * params.R_c * 1e-3 / σ_adm * 1e3)
    @printf("Lamé wall : t = %.3f mm  (P=%.1f MPa  σ_adm=%.0f MPa  mat=%s)\n",
            t_mm, p_c/1e6, σ_adm/1e6, material.name)

    # ── 3. SDF de la coque de paroi (passive_solid) ──────────────────────────
    # La coque est la zone entre la surface extérieure et t_mm en profondeur.
    # shell_sdf < 0  ⟺  base_sdf ∈ (-t_mm, 0)
    # = max(base_sdf, -base_sdf - t_mm)
    base_sdf = geo.spike_sdf
    wall_sdf = let b = base_sdf, t = t_mm
        p -> max(b(p), -b(p) - t)
    end

    # ── 4. TopOptProblem ─────────────────────────────────────────────────────
    # Domaine : CoolingSolution (spike + canaux creusés)
    # BCs     : encastrement face de montage ("back" en coords locales, z=lz)
    # Charge  : poussée +z répartie sur la face bout du spike ("front", z=0)

    topopt_prob = TopOptProblem(
        cool_sol,
        SIMPParams(volfrac   = volfrac,
                   rmin      = 2.5,
                   maxiter   = maxiter,
                   tol       = 1e-3,
                   verbose   = true),
        (m, grid, dh) -> begin
            # Encastrement à la base de montage (z=lz → face "back")
            ch = ConstraintHandler(dh)
            add!(ch, Dirichlet(:u, getfacetset(grid, "back"),
                               (x, t) -> zeros(3), [1, 2, 3]))
            close!(ch); update!(ch, 0.0)

            # Poussée axiale +z répartie sur la face avant (z=0 → "front")
            addnodeset!(grid, "thrust_face",
                        x -> abs(x[3]) < m.hz / 2)
            ns    = getnodeset(grid, "thrust_face")
            fz    = F_N / length(ns)
            f     = zeros(ndofs(dh))
            for nid in ns
                f[3 * nid] += fz   # composante z : DOF = 3·nid
            end
            ch, f
        end;
        resolution_mm     = resolution_mm,
        passive_solid_sdf = wall_sdf)                 # paroi Lamé → solide imposé

    topopt_sol = solve(topopt_prob)

    # ── 5. Export STL ────────────────────────────────────────────────────────
    sdf_fn     = geometry_sdf(topopt_sol)
    bmin, bmax = bbox(topopt_sol)
    res_stl    = Float32(resolution_mm * 0.5)

    grid_out, xs, ys, zs = voxelize(sdf_fn, bmin, bmax, res_stl; use_gpu=false)
    out_path = joinpath(OUTPUT_DIR, "topopt_spike.stl")
    export_stl(grid_out, xs, ys, zs, out_path)
    println("STL : $out_path")

    @printf("Compliance finale : %.4e  (converged=%s  iter=%d)\n",
            topopt_sol.result.compliance[end],
            topopt_sol.result.converged,
            topopt_sol.result.iter)

    return topopt_sol
end

if abspath(PROGRAM_FILE) == @__FILE__
    demo_topopt_spike()
end
