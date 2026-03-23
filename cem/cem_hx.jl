# ============================================================
#  cem_hx.jl — Figure-8 two-fluid heat exchanger
#
#  Geometry: one bilobal (figure-8) tube swept along a single
#  serpentine path through an arbitrary solid volume.
#  Hot fluid in the upper lobe, cold in the lower lobe (counterflow).
#  Separated by a thin flat septum (k_wall, w_wall).
#
#  Path planning: harmonic field + tangential spiral twist,
#  giving a space-filling serpentine tube (maximum path length).
#
#  Sizing: ε-NTU counterflow, dp_max drives flow velocity per lobe.
#
#  Usage:
#    include("cem_hx.jl")
#    sol = solve(HeatExchangerProblem(
#        5000.0,
#        fluid(:rp1), 350.0, 50_000.0,
#        fluid(:lox),  90.0, 30_000.0,
#        16.0;
#        solid     = p -> sdf_cylinder(p, 30f0, 40f0),
#        entry_sdf = p -> abs(p[3] - 39f0) - 1.5f0,
#        exit_sdf  = p -> abs(p[3] + 39f0) - 1.5f0,
#        bbox_min  = Vec3(-32f0,-32f0,-42f0),
#        bbox_max  = Vec3( 32f0, 32f0, 42f0),
#        r_lobe    = 2.5,
#        w_wall    = 0.4,
#        wall_t    = 0.5))
#    render_hx(sol; prefix="my_hx")
# ============================================================

isdefined(Main, :CEMProblem) ||
    include(joinpath(@__DIR__, "cem_framework.jl"))

# ─────────────────────────────────────────────────────────────
# PROBLEM
# ─────────────────────────────────────────────────────────────

"""
    HeatExchangerProblem(Q_W,
                         fluid_hot,  T_hot_in,  dp_max_hot,
                         fluid_cold, T_cold_in, dp_max_cold,
                         k_wall;
                         solid, entry_sdf, exit_sdf,
                         bbox_min, bbox_max, ...)

Two-fluid figure-8 heat exchanger — one serpentine tube.

**Positional:**
- `Q_W`         : target heat load [W]
- `fluid_hot`   : hot-side `FluidProps`
- `T_hot_in`    : hot inlet temperature [K]
- `dp_max_hot`  : hot-side ΔP budget [Pa]  → sets flow velocity
- `fluid_cold`  : cold-side `FluidProps`
- `T_cold_in`   : cold inlet temperature [K]
- `dp_max_cold` : cold-side ΔP budget [Pa]
- `k_wall`      : septum thermal conductivity [W/(m·K)]

**Keywords (geometry):**
- `solid`       : SDF of the host body (< 0 inside)
- `entry_sdf`   : SDF of the hot-fluid entry zone (thin slab)
- `exit_sdf`    : SDF of the hot-fluid exit zone (opposite face)
- `bbox_min/max`: bounding box [mm]
- `r_lobe`      : lobe radius [mm]          (default 3.0)
- `w_wall`      : septum half-thickness [mm] (default 0.4)  → total = 2w
- `wall_t`      : outer tube wall [mm]       (default 0.5)
- `resolution`  : voxel step [mm]            (default 0.5)
- `spiral_strength` : tangential twist (0 = straight, 0.3 = gentle serpentine)
- `spiral_dir`  : +1 or -1
"""
struct HeatExchangerProblem <: CEMProblem
    Q_W             :: Float64
    fluid_hot       :: FluidProps
    T_hot_in        :: Float64
    dp_max_hot      :: Float64
    fluid_cold      :: FluidProps
    T_cold_in       :: Float64
    dp_max_cold     :: Float64
    k_wall          :: Float64
    solid           :: Any
    entry_sdf       :: Any
    exit_sdf        :: Any
    bbox_min        :: Vec3
    bbox_max        :: Vec3
    r_lobe          :: Float64
    w_wall          :: Float64
    wall_t          :: Float64
    resolution      :: Float32
    progress_weight :: Float32  # drift toward exit per step (0.05 = lots of winding, 0.3 = faster)
    spiral_dir      :: Float32  # +1 or -1, alternated between layers
    n_layers        :: Int      # number of depth shells
end

function HeatExchangerProblem(
        Q_W        :: Float64,
        fluid_hot  :: FluidProps, T_hot_in  :: Float64, dp_max_hot  :: Float64,
        fluid_cold :: FluidProps, T_cold_in :: Float64, dp_max_cold :: Float64,
        k_wall     :: Float64;
        solid,
        entry_sdf,
        exit_sdf,
        bbox_min        :: Vec3,
        bbox_max        :: Vec3,
        r_lobe          :: Float64 = 3.0,
        w_wall          :: Float64 = 0.4,
        wall_t          :: Float64 = 0.5,
        resolution      :: Float32 = 0.5f0,
        progress_weight :: Float32 = 0.1f0,
        spiral_dir      :: Float32 = 1.0f0,
        n_layers        :: Int     = 3)
    HeatExchangerProblem(Q_W,
        fluid_hot, T_hot_in, dp_max_hot,
        fluid_cold, T_cold_in, dp_max_cold,
        k_wall, solid, entry_sdf, exit_sdf,
        bbox_min, bbox_max,
        r_lobe, w_wall, wall_t, resolution,
        progress_weight, spiral_dir, n_layers)
end

# ─────────────────────────────────────────────────────────────
# SOLUTION
# ─────────────────────────────────────────────────────────────

struct HeatExchangerSolution <: CEMSolution
    problem      :: HeatExchangerProblem
    paths        :: Vector{Vector{Vec3}}   # one Vec3[] per depth layer, same tube in series
    # Thermal
    Q_W          :: Float64   # achieved [W]
    Q_target     :: Float64   # requested [W]
    T_hot_out    :: Float64
    T_cold_out   :: Float64
    LMTD         :: Float64
    NTU          :: Float64
    ε            :: Float64
    U            :: Float64   # overall HTC [W/(m²·K)]
    A_septum_m2  :: Float64   # heat transfer area (septum) [m²]
    h_hot        :: Float64
    h_cold       :: Float64
    # Flow
    Re_hot       :: Float64
    Re_cold      :: Float64
    v_hot        :: Float64   # [m/s]
    v_cold       :: Float64
    flow_hot     :: Float64   # [m³/s]
    flow_cold    :: Float64
    dp_hot       :: Float64   # [Pa]
    dp_cold      :: Float64
    # Geometry
    L_mm         :: Float64   # tube path length [mm]
    D_outer_mm   :: Float64
    # SDFs
    sdf_carved   :: Any       # solid with tube hole (wall material)
    sdf_hot      :: Any
    sdf_cold     :: Any
    bbox_min     :: Vec3
    bbox_max     :: Vec3
    resolution   :: Float32
end

function Base.show(io::IO, sol::HeatExchangerSolution)
    p = sol.problem
    println(io, "HeatExchangerSolution (figure-8, L=$(round(Int,sol.L_mm)) mm)")
    @printf(io, "  Q  target / actual   : %8.0f / %8.0f W   (ε = %.3f)\n",
            sol.Q_target, sol.Q_W, sol.ε)
    @printf(io, "  T_hot  in → out      : %6.1f → %6.1f K\n",
            p.T_hot_in, sol.T_hot_out)
    @printf(io, "  T_cold in → out      : %6.1f → %6.1f K\n",
            p.T_cold_in, sol.T_cold_out)
    @printf(io, "  LMTD  /  NTU         : %6.1f K  /  %.2f\n", sol.LMTD, sol.NTU)
    @printf(io, "  U                    : %8.0f W/(m²·K)\n",    sol.U)
    @printf(io, "  A_septum             : %8.4f m²\n",          sol.A_septum_m2)
    @printf(io, "  h_hot  / h_cold      : %8.0f / %8.0f W/(m²·K)\n",
            sol.h_hot, sol.h_cold)
    @printf(io, "  Re_hot / Re_cold     : %8.0f / %8.0f\n",
            sol.Re_hot, sol.Re_cold)
    @printf(io, "  v_hot  / v_cold      : %8.3f / %8.3f m/s\n",
            sol.v_hot, sol.v_cold)
    @printf(io, "  Q̇_hot  / Q̇_cold      : %8.2e / %8.2e m³/s\n",
            sol.flow_hot, sol.flow_cold)
    @printf(io, "  ΔP_hot / ΔP_cold     : %8.0f / %8.0f Pa\n",
            sol.dp_hot, sol.dp_cold)
    @printf(io, "  L_tube : %.0f mm   D_outer : %.1f mm\n",
            sol.L_mm, sol.D_outer_mm)
    @printf(io, "  r_lobe / w_wall / wall_t : %.1f / %.2f / %.2f mm\n",
            p.r_lobe, p.w_wall, p.wall_t)
end

# ─────────────────────────────────────────────────────────────
# INTERNAL HELPERS
# ─────────────────────────────────────────────────────────────

# Velocity from dp budget (turbulent Blasius, Darcy-Weisbach):
#   ΔP = 0.316 Re^(−0.25) · (L/D) · ρv²/2
#   → v^1.75 = ΔP · D^1.25 / (0.158 · ρ^0.75 · μ^0.25 · L)
function _hx_v_from_dp(dp_Pa::Float64, D_m::Float64,
                        ρ::Float64, μ::Float64, L_m::Float64)
    dp_Pa ≤ 0.0 && return 0.0
    max((dp_Pa * D_m^1.25 / (0.158 * ρ^0.75 * μ^0.25 * L_m))^(1/1.75), 1e-9)
end

function _hx_htc(Re::Float64, f::FluidProps, D_m::Float64)
    Re > 3000 ? gnielinski(Re, f.Pr, f.k, D_m) : 3.66 * f.k / D_m
end

function _path_length_mm(path::Vector{Vec3})
    L = 0.0f0
    for i in 1:length(path)-1
        d = path[i+1] - path[i]
        L += sqrt(d[1]^2 + d[2]^2 + d[3]^2)
    end
    Float64(L)
end

# ─────────────────────────────────────────────────────────────
# SOLVE
# ─────────────────────────────────────────────────────────────

function solve(prob::HeatExchangerProblem; verbose::Bool=true)

    r = Float32(prob.r_lobe)
    w = Float32(prob.w_wall)
    t = Float32(prob.wall_t)
    D_outer_mm = 2.0 * (prob.r_lobe + prob.wall_t)

    # ── Multi-depth serpentine paths ──────────────────────────
    # Strategy: solve the harmonic field once on the ORIGINAL solid (which
    # correctly intersects the entry/exit zones).  For each depth layer i,
    # pick a seed from the entry frontier at radial distance ≈ R - d_i from
    # the body centroid, then integrate with spiral_sdf = offset-shell at
    # depth d_i.  The cross-product winding  cross(∇shell, ∇φ)  orbits the
    # path around the iso-shell at depth d_i while φ drives slow exit-ward
    # progress.  No intersection between the shell and the entry zone is needed.
    verbose && @printf("  progress_weight=%.2f  n_layers requested: %d\n",
                       prob.progress_weight, prob.n_layers)

    # ── 1. Harmonic field on the original solid ───────────────
    verbose && println("  Solving harmonic field...")
    φ_vol, xs_v, ys_v, zs_v, mask_v, em_v, xm_v = _solve_harmonic_field(
        prob.solid, prob.entry_sdf, prob.exit_sdf;
        bbox_min     = prob.bbox_min,
        bbox_max     = prob.bbox_max,
        resolution   = prob.resolution)

    # ── 2. Entry frontier: first non-entry voxels inside the solid ───────────
    frontier = _entry_frontier_points(em_v, mask_v, xs_v, ys_v, zs_v)
    isempty(frontier) && error("Entry frontier is empty — check entry/exit SDFs")

    # Centroid of the frontier (approx. body axis projection on entry face)
    cx = sum(p[1] for p in frontier) / length(frontier)
    cy = sum(p[2] for p in frontier) / length(frontier)
    # Radial distances from centroid (gives depth from side wall for a cylinder)
    r_vals   = [Float32(sqrt((p[1]-cx)^2 + (p[2]-cy)^2)) for p in frontier]
    r_max    = maximum(r_vals)  # approximate outer radius

    # ── 3. One path per depth layer ───────────────────────────
    # Auto-clamp n_layers: keep layers spaced ≥ 2×D_outer apart so adjacent
    # tubes don't overlap.  n_layers_max = floor(r_max / (2*D_outer)).
    n_layers_max = max(1, floor(Int, r_max / (2.0 * D_outer_mm)))
    n_layers = min(prob.n_layers, n_layers_max)
    if n_layers < prob.n_layers
        @info "n_layers clamped $(prob.n_layers) → $n_layers (r_max=$(round(r_max,digits=1)) mm, D_outer=$(round(D_outer_mm,digits=1)) mm)"
    end

    verbose && @printf("  n_layers effective: %d  (r_max=%.1f mm, D_outer=%.1f mm)\n",
                       n_layers, r_max, D_outer_mm)

    layer_paths = Vector{Vec3}[]
    # spiral_strength: lateral-to-forward mixing in _integrate_path
    # progress_weight ≈ 0.1 → mostly lateral  →  ss ≈ 4
    ss = Float32(clamp((1.0 - prob.progress_weight) / prob.progress_weight, 1.0, 6.0))

    for i in 1:n_layers
        d    = Float64(D_outer_mm) * i        # target depth for layer i [mm]
        sd   = isodd(i) ? prob.spiral_dir : -prob.spiral_dir

        # Pick frontier seed closest to target radial depth r_max - d
        r_target = Float32(r_max - d)
        idx      = argmin(abs(r - r_target) for r in r_vals)
        seed     = frontier[idx]
        verbose && @printf("  Layer %d/%d  d=%.1f mm  r_seed=%.1f mm  spiral_dir=%s\n",
                           i, n_layers, d, r_vals[idx], sd > 0 ? "+" : "-")

        # Offset shell iso-surface for spiral guidance at depth d
        spiral_surf = let sol=prob.solid, depth=Float32(d)
            p -> Float32(sol(p)) + depth
        end

        result = _integrate_paths_from_seeds(φ_vol, xs_v, ys_v, zs_v, [seed];
            resolution      = prob.resolution,
            spiral_sdf      = spiral_surf,
            spiral_strength = ss,
            spiral_dir      = sd,
            max_steps       = 30_000)

        (isempty(result) || length(result[1]) < 2) &&
            (@warn "Layer $i: no valid path, skipping"; continue)
        push!(layer_paths, result[1])
    end
    isempty(layer_paths) && error("No valid paths — check geometry or increase n_layers")
    paths = layer_paths

    # ── Path length ────────────────────────────────────────────
    L_mm = sum(_path_length_mm(p) for p in paths)
    L_m  = L_mm * 1e-3

    # ── SDFs — one Frames per layer, unioned ───────────────────
    frames_list = [Frames(p) for p in paths]

    sdf_hot   = let fl=frames_list, hp=profile_figure8_hot(r, w)
        p::Vec3 -> mapreduce(F -> sdf_sweep(p, F, hp), sdf_union, fl)
    end
    sdf_cold  = let fl=frames_list, cp=profile_figure8_cold(r, w)
        p::Vec3 -> mapreduce(F -> sdf_sweep(p, F, cp), sdf_union, fl)
    end
    sdf_outer = let fl=frames_list, op=profile_figure8_outer(r, w, t)
        p::Vec3 -> mapreduce(F -> sdf_sweep(p, F, op), sdf_union, fl)
    end
    sdf_carved = let solid=prob.solid, so=sdf_outer
        p::Vec3 -> sdf_subtract(solid(p), so(p))
    end

    # ── Thermal sizing ─────────────────────────────────────────
    A_septum_m2 = 2.0 * prob.r_lobe * 1e-3 * L_m   # septum width × length
    D_h_m       = 2.0 * prob.r_lobe * 1e-3
    A_lobe_m2   = π * (prob.r_lobe * 1e-3)^2

    fh, fc = prob.fluid_hot, prob.fluid_cold
    v_hot  = _hx_v_from_dp(prob.dp_max_hot,  D_h_m, fh.ρ, fh.μ, L_m)
    v_cold = _hx_v_from_dp(prob.dp_max_cold, D_h_m, fc.ρ, fc.μ, L_m)

    flow_hot  = v_hot  * A_lobe_m2
    flow_cold = v_cold * A_lobe_m2

    Re_hot  = reynolds(fh.ρ, v_hot,  D_h_m, fh.μ)
    Re_cold = reynolds(fc.ρ, v_cold, D_h_m, fc.μ)
    h_hot   = _hx_htc(Re_hot,  fh, D_h_m)
    h_cold  = _hx_htc(Re_cold, fc, D_h_m)

    t_sep_m = 2.0 * prob.w_wall * 1e-3
    U       = 1.0 / (1.0/h_hot + t_sep_m/prob.k_wall + 1.0/h_cold)

    C_hot  = flow_hot  * fh.ρ * fh.cp
    C_cold = flow_cold * fc.ρ * fc.cp
    C_min  = min(C_hot, C_cold)
    C_max  = max(C_hot, C_cold)
    C_R    = C_min / C_max
    NTU    = U * A_septum_m2 / C_min
    ε      = C_R < 1.0 - 1e-6 ?
                 (1 - exp(-NTU*(1-C_R))) / (1 - C_R*exp(-NTU*(1-C_R))) :
                 NTU / (1 + NTU)
    Q_actual   = ε * C_min * (prob.T_hot_in - prob.T_cold_in)
    T_hot_out  = prob.T_hot_in  - Q_actual / C_hot
    T_cold_out = prob.T_cold_in + Q_actual / C_cold

    ΔT1  = prob.T_hot_in  - T_cold_out
    ΔT2  = T_hot_out - prob.T_cold_in
    LMTD = abs(ΔT1 - ΔT2) < 1e-6 * abs(ΔT1) ? ΔT1 :
               (ΔT1 - ΔT2) / log(abs(ΔT1 / max(ΔT2, 1e-9)))

    dp_hot  = darcy_pressure_drop(blasius_friction(max(Re_hot,  100.0)),
                                  L_m, D_h_m, fh.ρ, v_hot)
    dp_cold = darcy_pressure_drop(blasius_friction(max(Re_cold, 100.0)),
                                  L_m, D_h_m, fc.ρ, v_cold)

    if verbose
        @printf("HeatExchangerProblem: L=%.0f mm  A_sep=%.4f m²\n",
                L_mm, A_septum_m2)
        @printf("  Re_hot=%.0f  Re_cold=%.0f  U=%.0f W/(m²·K)\n",
                Re_hot, Re_cold, U)
        @printf("  NTU=%.2f  ε=%.3f  Q_actual=%.0f / %.0f W\n",
                NTU, ε, Q_actual, prob.Q_W)
        Q_actual < 0.9 * prob.Q_W &&
            @warn "Q_actual < 90% of target — try larger body or higher dp_max"
        dp_hot  > 1.05 * prob.dp_max_hot  && @warn "ΔP_hot  exceeds budget"
        dp_cold > 1.05 * prob.dp_max_cold && @warn "ΔP_cold exceeds budget"
    end

    HeatExchangerSolution(prob, paths,
        Q_actual, prob.Q_W, T_hot_out, T_cold_out, LMTD, NTU, ε, U, A_septum_m2,
        h_hot, h_cold, Re_hot, Re_cold, v_hot, v_cold, flow_hot, flow_cold,
        dp_hot, dp_cold,
        L_mm, D_outer_mm,
        sdf_carved, sdf_hot, sdf_cold,
        prob.bbox_min, prob.bbox_max, prob.resolution)
end

# ─────────────────────────────────────────────────────────────
# RENDER
# ─────────────────────────────────────────────────────────────

"""
    render_hx(sol; prefix, resolution, output_dir)

Export `{prefix}.stl` — the physical part (solid body with the channel carved out).
"""
function render_hx(sol::HeatExchangerSolution;
                   prefix     :: String  = "hx",
                   resolution :: Float32 = sol.resolution,
                   output_dir :: String  = "output")
    mkpath(output_dir)
    outfile = joinpath(output_dir, "$(prefix).stl")
    println("\n=== render HeatExchangerSolution → $outfile ===")
    @printf("  Volume     : %s → %s mm\n", sol.bbox_min, sol.bbox_max)
    @printf("  Resolution : %.2f mm\n", resolution)

    t0 = time()
    grid, xs, ys, zs = voxelize(sol.sdf_carved, sol.bbox_min, sol.bbox_max, resolution;
                                use_gpu=false)
    t_vox = round(time()-t0, digits=2)
    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = GeometryBasics.Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris])
    save(outfile, mesh)
    @printf("  → %s  (vox %.1fs, %d faces)\n", outfile, t_vox, length(faces(mesh)))
end
