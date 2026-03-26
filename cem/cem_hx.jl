# ============================================================
#  cem_hx.jl — Figure-8 two-fluid heat exchanger
# ============================================================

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
- `n_channels`      : number of parallel paths (default 1)
- `wall_margin_mm`  : clearance between tube outer edge and solid surface [mm] (default 1.0)
- `progress_weight` : drift toward exit (0=pure iso-contour, 1=straight; default 0.15)
- `spiral_dir`      : +1 or -1 (default 1)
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
    n_channels      :: Int
    wall_margin_mm  :: Float64
    progress_weight :: Float32
    spiral_dir      :: Float32
    # Pitch multiplier: actual pitch = pitch_factor × D_outer per revolution.
    # 1.0 = one tube diameter per turn (minimum, may cause crossings due to numerical drift).
    # 1.5 = safe default. Increase if tubes still cross.
    pitch_factor    :: Float64
    # Optional: SDF of the lateral heat-exchange surface only (positive inside,
    # zero on surface, negative outside).  When provided, path planning uses this
    # instead of `solid` so that flat cap regions are excluded from the shell —
    # same approach as spike_hot = -spike_sdf in the aerospike CEM.
    # Example for a cylinder of radius R: p -> R - sqrt(p[1]^2 + p[2]^2)
    lateral_sdf     :: Any
    # Concentric layers: n_layers=1 is a single spiral shell, n_layers=2 adds a
    # second spiral nested inside at depth D_outer + layer_gap_mm, etc.
    n_layers        :: Int
    layer_gap_mm    :: Float64   # wall thickness between consecutive layers [mm]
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
        n_channels      :: Int     = 1,
        wall_margin_mm  :: Float64 = 1.0,
        progress_weight :: Float32 = 0.15f0,
        spiral_dir      :: Float32 = 1.0f0,
        pitch_factor    :: Float64 = 2.3,
        lateral_sdf            = nothing,
        n_layers        :: Int     = 1,
        layer_gap_mm    :: Float64 = 0.5)
    HeatExchangerProblem(Q_W,
        fluid_hot, T_hot_in, dp_max_hot,
        fluid_cold, T_cold_in, dp_max_cold,
        k_wall, solid, entry_sdf, exit_sdf,
        bbox_min, bbox_max,
        r_lobe, w_wall, wall_t, resolution,
        n_channels, wall_margin_mm, progress_weight, spiral_dir,
        pitch_factor, lateral_sdf,
        Int(n_layers), Float64(layer_gap_mm))
end

# ─────────────────────────────────────────────────────────────
# SOLUTION
# ─────────────────────────────────────────────────────────────

struct HeatExchangerSolution <: CEMSolution
    problem      :: HeatExchangerProblem
    paths        :: Vector{Vector{Vec3}}   # full path through all layers (for thermal sizing)
    paths_layer  :: Vector{Vector{Vec3}}   # layer sections only — bridge removed (for figure-8 carving)
    bridge_paths :: Vector{Vector{Vec3}}   # 2 circular Hermite splines per bridge (hot + cold lobe)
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
    sdf_tube     :: Any       # figure-8 inner channel
    bbox_min     :: Vec3
    bbox_max     :: Vec3
    resolution   :: Float32
end

# ── Protocole CEM ────────────────────────────────────────────────────────────
# sdf_carved = solid body minus channel envelope (wall material restant)
# sdf_tube   = inner channel (figure-8, lobe interne seulement)
geometry_sdf(s::HeatExchangerSolution)    = s.sdf_carved
remaining_solid(s::HeatExchangerSolution) = s.sdf_carved
base_solid(s::HeatExchangerSolution)      = s.problem.solid
bbox(s::HeatExchangerSolution)            = (s.bbox_min, s.bbox_max)
physics(s::HeatExchangerSolution)         = (
    Q_W    = s.Q_W,    Q_target = s.Q_target, ε    = s.ε,
    LMTD   = s.LMTD,  NTU      = s.NTU,
    h_hot  = s.h_hot,  h_cold  = s.h_cold,
    dp_hot = s.dp_hot, dp_cold = s.dp_cold,
    L_mm   = s.L_mm,   D_outer_mm = s.D_outer_mm)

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
# BRIDGE SPLINES
# ─────────────────────────────────────────────────────────────

"""
    _hx_bridge_tubes(path, hot_sdf, cd, ls, n_layers, r_lobe, w_wall)

For each layer-to-layer transition in `path`, generate 2 straight tubes —
one per lobe.  Each tube is just a 2-point path [A0, A1] where A0/A1 are
the lobe centres at the transition endpoints.  Simple, always inside the solid.

Returns `bridge_paths::Vector{Vector{Vec3}}` (2 × (n_layers-1) tubes).
"""
function _hx_bridge_tubes(path::Vector{Vec3}, hot_sdf,
                           cd::Float32, ls::Float32, n_layers::Int,
                           r_lobe::Float32, w_wall::Float32)
    n        = length(path)
    lobe_off = r_lobe + w_wall * 0.5f0
    n < 4 && return Vector{Vec3}[]

    depths = [Float32(hot_sdf(p)) for p in path]

    bridge_paths = Vector{Vec3}[]
    for bridge_i in 0:(n_layers-2)
        # True crossing: find where depth passes the midpoint between the two layers.
        # This avoids false positives from label rounding near noisy path points.
        mid = cd + (Float32(bridge_i) + 0.5f0) * ls   # midpoint depth between layers
        i0 = nothing; i1 = nothing
        for i in 2:n
            if depths[i-1] < mid && depths[i] >= mid
                # First upward crossing of the midpoint → actual bridge traversal
                i0 = i - 1   # last point in layer bridge_i
                i1 = i        # first point in layer bridge_i+1
                break
            end
        end
        (isnothing(i0) || isnothing(i1)) && continue

        P0 = path[i0]; P1 = path[i1]
        # Lobe direction: Z projected perpendicular to the bridge chord
        chord_dir = let v = P1 - P0; norm(v) > 1f-6 ? normalize(v) : Vec3(0f0,0f0,1f0) end
        ex = let v = Vec3(0f0,0f0,1f0) - dot(Vec3(0f0,0f0,1f0), chord_dir)*chord_dir
                 norm(v) > 1f-6 ? normalize(v) : Vec3(1f0,0f0,0f0)
             end

        @printf("  bridge %d→%d: dist=%.1f mm  Δangle=%.1f°\n",
                bridge_i, bridge_i+1, norm(P1-P0),
                (atan(P1[2],P1[1]) - atan(P0[2],P0[1])) * 180f0/Float32(π))

        for sign in (1f0, -1f0)
            push!(bridge_paths, [P0 + sign*lobe_off*ex, P1 + sign*lobe_off*ex])
        end
    end
    bridge_paths
end

# ─────────────────────────────────────────────────────────────
# SOLVE
# ─────────────────────────────────────────────────────────────

function solve(prob::HeatExchangerProblem; verbose::Bool=true)

    r = Float32(prob.r_lobe)
    w = Float32(prob.w_wall)
    t = Float32(prob.wall_t)
    D_outer_mm = 2.0 * (prob.r_lobe + prob.wall_t)

    # ── Field coverage paths ───────────────────────────────────
    # channel_depth: distance from the hot surface to the channel centre-line.
    # Accounts for the full figure-8 lobe extent + user margin.
    _channel_depth = Float32(2 * prob.r_lobe + prob.w_wall + prob.wall_t + prob.wall_margin_mm)

    # hot_sdf convention (same as spike_hot = -spike_sdf):
    #   hot_sdf(p) > 0  inside the wall material (channel side)
    #   hot_sdf(p) = 0  on the hot surface
    #   hot_sdf(p) < 0  outside (gas / ambient)
    # Using lateral_sdf when provided excludes flat cap regions from the shell,
    # matching the spike approach and giving a much smaller Laplace system.
    hot_sdf = if prob.lateral_sdf !== nothing
        let l=prob.lateral_sdf; p -> Float32(l(p)) end
    else
        let s=prob.solid; p -> -Float32(s(p)) end
    end

    # Expand entry/exit zones inward so they intersect the lateral shell.
    _expand = _channel_depth + Float32(D_outer_mm) * 0.6f0
    _entry_adj = let e=prob.entry_sdf, d=_expand; p -> Float32(e(p)) - d end
    _exit_adj  = let e=prob.exit_sdf,  d=_expand; p -> Float32(e(p)) - d end

    # Estimate n_steps: one spiral covers L_cyl / D_outer turns, each 2π·r long.
    # Add 30% margin and divide by n_channels (parallel paths share the load).
    _r_path  = Float32(min(prob.bbox_max[1], prob.bbox_max[2])) - 2f0 - _channel_depth
    _L_cyl   = Float32(prob.bbox_max[3] - prob.bbox_min[3]) - 2f0 * _channel_depth
    _n_steps = max(10_000,
                   ceil(Int, 1.5f0 * (_L_cyl / Float32(D_outer_mm)) *
                             (2f0 * π * _r_path) /
                             (prob.resolution * 0.4f0)))

    _pw = let D=Float32(D_outer_mm), f=Float32(prob.pitch_factor)
        p -> f * D / (2f0 * π * max(sqrt(p[1]^2 + p[2]^2), D))
    end

    # ── Labyrinth shell: all layers connected only at alternating ends ──
    # Layer 0 goes entry→exit, layer 1 goes exit→entry, etc.
    # Adjacent layers are bridged only near the alternating end, forcing the
    # path to spiral fully before transitioning — one single Laplace solve.
    layer_step = Float32(D_outer_mm + prob.layer_gap_mm)

    # Odd layers travel in the opposite Φ-gradient direction (exit→entry), so
    # cross(n, ∇φ) reverses automatically.  Flipping spiral_dir for odd layers
    # restores the same angular sense → smooth bridge connection, no T-junction.
    _sd_fn = if prob.n_layers > 1
        let h=hot_sdf, cd=_channel_depth, ls=layer_step, nl=prob.n_layers,
            sd=prob.spiral_dir
            p -> begin
                d = Float32(h(p))
                layer_i = clamp(round(Int, (d - cd) / ls), 0, nl - 1)
                isodd(layer_i) ? -sd : sd
            end
        end
    else
        prob.spiral_dir
    end
    # shell_half: half-width of each layer shell in the depth direction.
    # Must be < layer_step/2 so adjacent shells don't merge.  Leave at least
    # one voxel of separation between layers.
    shell_half = if prob.n_layers > 1
        min(max(Float32(D_outer_mm) * 0.6f0, prob.resolution * 1.1f0),
            (layer_step - prob.resolution * 2f0) * 0.5f0)
    else
        max(Float32(D_outer_mm) * 0.6f0, prob.resolution * 1.1f0)
    end

    layer_shells = map(0:(prob.n_layers - 1)) do i
        depth_i = _channel_depth + Float32(i) * layer_step
        if prob.solid !== nothing
            let h=hot_sdf, d=depth_i, r=shell_half, s=prob.solid
                p -> Float32(s(p)) >= 0f0 ? 1f0 : abs(h(p) - d) - r
            end
        else
            let h=hot_sdf, d=depth_i, r=shell_half
                p -> abs(h(p) - d) - r
            end
        end
    end

    # Bridge between adjacent layer shells, open only near the junction end.
    # gate(p) > 0 BLOCKS the bridge; gate(p) <= 0 OPENS it.
    # "Open near exit face" means exit_sdf(p) < bridge_open  →  gate = exit_sdf - bridge_open.
    bridge_open = Float32(D_outer_mm) * 1.5f0
    bridges = map(0:(prob.n_layers - 2)) do i
        depth_mid = _channel_depth + (Float32(i) + 0.5f0) * layer_step
        gate = if iseven(i)   # junction at exit end (top)
            let e=prob.exit_sdf,  w=bridge_open; p -> Float32(e(p)) - w end
        else                  # junction at entry end (bottom)
            let e=prob.entry_sdf, w=bridge_open; p -> Float32(e(p)) - w end
        end
        bh = layer_step / 2f0
        if prob.solid !== nothing
            let h=hot_sdf, d=depth_mid, bh=bh, g=gate, s=prob.solid
                p -> (Float32(s(p)) >= 0f0 || g(p) > 0f0) ? 1f0 : abs(h(p) - d) - bh
            end
        else
            let h=hot_sdf, d=depth_mid, bh=bh, g=gate
                p -> g(p) > 0f0 ? 1f0 : abs(h(p) - d) - bh
            end
        end
    end

    labyrinth_shell = let ls=layer_shells, bs=bridges
        p -> begin
            v = minimum(s(p) for s in ls)
            isempty(bs) && return v
            min(v, minimum(b(p) for b in bs))
        end
    end

    # Entry: end of layer 0.  Exit: far end of last layer.
    # When the path starts and ends on the same face (odd last_i), the entry and
    # exit zones overlap geometrically — we disambiguate by depth: entry is
    # restricted to layer 0 (h < cd + 0.5*ls) and exit to layer last_i
    # (h > cd + (last_i - 0.5)*ls).
    last_i    = prob.n_layers - 1
    last_doff = Float32(last_i) * layer_step
    _entry_lab = if prob.n_layers > 1
        let e=prob.entry_sdf, d=_expand, h=hot_sdf, th=_channel_depth + 0.5f0*layer_step
            p -> max(Float32(e(p)) - d, Float32(h(p)) - th)
        end
    else
        let e=prob.entry_sdf, d=_expand; p -> Float32(e(p)) - d end
    end
    _exit_lab = if prob.n_layers > 1
        end_sdf_raw = iseven(last_i) ? prob.exit_sdf : prob.entry_sdf
        depth_lo    = _channel_depth + (Float32(last_i) - 0.5f0) * layer_step
        let e=end_sdf_raw, d=_expand + last_doff, h=hot_sdf, dlo=depth_lo
            p -> max(Float32(e(p)) - d, -(Float32(h(p)) - dlo))
        end
    elseif iseven(last_i)
        let e=prob.exit_sdf,  d=_expand + last_doff; p -> Float32(e(p)) - d end
    else
        let e=prob.entry_sdf, d=_expand + last_doff; p -> Float32(e(p)) - d end
    end

    # Layer-aware projection: project each point to the nearest layer or bridge
    # centre, avoiding the mod-discontinuity that pulled paths back to layer 0.
    # Steps between centroids: layer_step/2 (layers sit at 0, ls, 2ls, …;
    # bridges sit at ls/2, 3ls/2, …).  We round to the nearest half-step index.
    _sdf_eps   = max(prob.resolution * 0.5f0, 0.2f0)
    _tgt_off   = shell_half * 0.3f0
    project_fn = if prob.n_layers > 1
        let h=hot_sdf, cd=_channel_depth, ls=layer_step, nl=prob.n_layers,
            eps=_sdf_eps, off=_tgt_off, ent=prob.entry_sdf, exi=prob.exit_sdf,
            bo=bridge_open
            p -> begin
                d      = Float32(h(p))
                i_half = clamp(round(Int, 2f0 * (d - cd) / ls), 0, 2*(nl-1))
                if i_half < 2*(nl-1)
                    bridge_i = i_half ÷ 2
                    gate = iseven(bridge_i) ? (Float32(exi(p)) - bo) : (Float32(ent(p)) - bo)
                    if gate <= 0f0
                        i_half = min(i_half + 1, 2*(nl-1))
                    elseif isodd(i_half)
                        i_half = max(i_half - 1, 0)
                    end
                elseif isodd(i_half)
                    i_half = max(i_half - 1, 0)
                end
                target = cd + Float32(i_half) * ls * 0.5f0 + off
                _project_to_level!(h, p, target, eps)
            end
        end
    else
        nothing   # default behaviour in field_coverage_paths
    end

    paths = field_coverage_paths(
        hot_sdf, _entry_lab, _exit_lab, prob.n_channels;
        channel_depth      = _channel_depth,
        channel_d          = Float32(D_outer_mm),
        bbox_min           = prob.bbox_min,
        bbox_max           = prob.bbox_max,
        resolution         = prob.resolution,
        solid_sdf          = prob.solid,
        progress_weight    = _pw,
        spiral_dir         = _sd_fn,
        n_steps            = prob.n_layers * _n_steps,
        shell_sdf_override = labyrinth_shell,
        project_fn         = project_fn)

    # ── Path length ────────────────────────────────────────────
    isempty(paths) && error("HeatExchangerProblem: no paths generated — check shell / entry / exit zones")
    L_mm = sum(_path_length_mm(p) for p in paths)
    L_m  = L_mm * 1e-3

    # ── SDFs — one Frames per layer, unioned ───────────────────
    _r, _w, _t = Float32(r), Float32(w), Float32(t)
    sdf_tube   = channels_sdf(paths, profile_figure8(_r, 2f0*_w);   fixed_up=true)
    sdf_carved = let solid=prob.solid, ch=channels_sdf(paths, profile_figure8(_r + _t, 2f0*_w); fixed_up=true)
        p::Vec3 -> sdf_subtract(solid(p), ch(p))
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

    # ── Bridge arcs: 2 Hermite arcs per layer transition ──────────
    bridge_paths = Vector{Vec3}[]
    if prob.n_layers > 1
        for path in paths
            bpaths = Base.invokelatest(_hx_bridge_tubes, path, hot_sdf,
                         _channel_depth, layer_step, prob.n_layers,
                         Float32(prob.r_lobe), Float32(prob.w_wall))
            append!(bridge_paths, bpaths)
        end
        @printf("  bridge arcs generated: %d\n", length(bridge_paths))
    end
    paths_layer = paths   # full path kept for now; bridge section still figure-8

    HeatExchangerSolution(prob, paths, paths_layer, bridge_paths,
        Q_actual, prob.Q_W, T_hot_out, T_cold_out, LMTD, NTU, ε, U, A_septum_m2,
        h_hot, h_cold, Re_hot, Re_cold, v_hot, v_cold, flow_hot, flow_cold,
        dp_hot, dp_cold,
        L_mm, D_outer_mm,
        sdf_carved, sdf_tube,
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
    # Step 1 — voxelize the solid body (simple SDF → GPU-compatible)
    grid, xs, ys, zs = voxelize(sol.problem.solid, sol.bbox_min, sol.bbox_max, resolution)

    # Step 2 — carve figure-8 tube envelope in voxel space (CPU, local iteration)
    p = sol.problem
    _r = Float32(p.r_lobe)
    _w = Float32(p.w_wall)
    _t = Float32(p.wall_t)
    _profile  = profile_figure8(_r + _t, 2f0*_w)
    _r_bound  = 2f0*(_r + _t) + Float32(p.w_wall)   # bounding radius of figure-8
    carve_path!(grid, xs, ys, zs, sol.paths, _profile, _r_bound; fixed_up=true)
    if !isempty(sol.bridge_paths)
        _bp = profile_circle(_r + _t)
        carve_path!(grid, xs, ys, zs, sol.bridge_paths, _bp, _r + _t; fixed_up=false)
    end


    t_vox = round(time()-t0, digits=2)
    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = GeometryBasics.Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris])
    save(outfile, mesh)
    @printf("  → %s  (vox %.1fs, %d faces)\n", outfile, t_vox, length(faces(mesh)))
end

"""
    render_hx_channels(sol; prefix, resolution, output_dir)

Export `{prefix}.stl` — the channel volume only (what gets carved out).
"""
function render_hx_channels(sol::HeatExchangerSolution;
                           prefix     :: String  = "hx_channels",
                           resolution :: Float32 = sol.resolution,
                           output_dir :: String  = "output",
                           tight_bbox :: Bool    = true)
    mkpath(output_dir)
    outfile = joinpath(output_dir, "$(prefix).stl")
    println("\n=== render HeatExchanger channels → $outfile ===")
    @printf("  Resolution : %.2f mm\n", resolution)

    p = sol.problem
    _r = Float32(p.r_lobe)
    _w = Float32(p.w_wall)
    _t = Float32(p.wall_t)
    _profile = profile_figure8(_r + _t, 2f0*Float32(p.w_wall))
    _r_bound = 2f0*(_r + _t) + Float32(p.w_wall)

    bbox_min = sol.bbox_min
    bbox_max = sol.bbox_max
    if tight_bbox
        first_p = sol.paths[1][1]
        minx = first_p[1]; maxx = first_p[1]
        miny = first_p[2]; maxy = first_p[2]
        minz = first_p[3]; maxz = first_p[3]
        for path in Iterators.flatten((sol.paths, sol.bridge_paths))
            for q in path
                minx = min(minx, q[1]); maxx = max(maxx, q[1])
                miny = min(miny, q[2]); maxy = max(maxy, q[2])
                minz = min(minz, q[3]); maxz = max(maxz, q[3])
            end
        end
        pad = _r_bound + resolution * 2f0
        bbox_min = Vec3(minx - pad, miny - pad, minz - pad)
        bbox_max = Vec3(maxx + pad, maxy + pad, maxz + pad)
    end
    @printf("  Volume     : %s → %s mm\n", bbox_min, bbox_max)

    # Build grid manually and use paint_path! (frame-first, O(n_frames × r³))
    # instead of voxelize(sdf_tube) which is O(n_voxels × n_frames).
    t0   = time()
    dx   = resolution
    xs   = range(bbox_min[1], bbox_max[1]; step=dx) |> collect
    ys   = range(bbox_min[2], bbox_max[2]; step=dx) |> collect
    zs   = range(bbox_min[3], bbox_max[3]; step=dx) |> collect
    grid = fill(_r_bound * 2f0, length(xs), length(ys), length(zs))
    paint_path!(grid, xs, ys, zs, sol.paths, _profile, _r_bound; fixed_up=true)
    if !isempty(sol.bridge_paths)
        _bp = profile_circle(_r + _t)
        paint_path!(grid, xs, ys, zs, sol.bridge_paths, _bp, _r + _t; fixed_up=false)
    end
    t_vox = round(time()-t0, digits=2)

    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = GeometryBasics.Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris])
    save(outfile, mesh)
    @printf("  → %s  (vox %.1fs, %d faces)\n", outfile, t_vox, length(faces(mesh)))
end
