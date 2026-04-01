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
                         solid, bbox_min, bbox_max, ...)

Two-fluid figure-8 heat exchanger — single continuous boustrophedon helix.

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
- `solid`          : SDF of the host body (< 0 inside)
- `bbox_min/max`   : bounding box [mm]
- `r_lobe`         : lobe radius [mm]          (default 3.0)
- `w_wall`         : septum half-thickness [mm] (default 0.4)
- `wall_t`         : outer tube wall [mm]       (default 0.5)
- `resolution`     : path + render step [mm]    (default 0.5)
- `wall_margin_mm` : clearance from surface to channel centre [mm] (default 1.0)
- `spiral_dir`     : +1 or -1                   (default 1)
- `pitch_factor`   : vertical advance / D_outer per turn (default 2.3)
- `lateral_sdf`    : optional — distance from the lateral heat-exchange surface
                     (positive inside wall). When provided, caps are excluded.
                     Example for cylinder of radius R: `p -> R - sqrt(p[1]²+p[2]²)`
- `n_layers`       : concentric helical layers   (default 1)
- `layer_gap_mm`   : radial gap between layers [mm] (default 0.5)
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
    bbox_min        :: Vec3
    bbox_max        :: Vec3
    r_lobe          :: Float64
    w_wall          :: Float64
    wall_t          :: Float64
    resolution      :: Float32
    wall_margin_mm  :: Float64
    spiral_dir      :: Float32
    pitch_factor    :: Float64
    lateral_sdf     :: Any
    n_layers        :: Int
    layer_gap_mm    :: Float64
end

function HeatExchangerProblem(
        Q_W        :: Float64,
        fluid_hot  :: FluidProps, T_hot_in  :: Float64, dp_max_hot  :: Float64,
        fluid_cold :: FluidProps, T_cold_in :: Float64, dp_max_cold :: Float64,
        k_wall     :: Float64;
        solid,
        bbox_min        :: Vec3,
        bbox_max        :: Vec3,
        r_lobe          :: Float64 = 3.0,
        w_wall          :: Float64 = 0.4,
        wall_t          :: Float64 = 0.5,
        resolution      :: Float32 = 0.5f0,
        wall_margin_mm  :: Float64 = 3.0,
        spiral_dir      :: Float32 = 1.0f0,
        pitch_factor    :: Float64 = 2.3,
        lateral_sdf            = nothing,
        n_layers        :: Int     = 1,
        layer_gap_mm    :: Float64 = 1.5)
    HeatExchangerProblem(Q_W,
        fluid_hot, T_hot_in, dp_max_hot,
        fluid_cold, T_cold_in, dp_max_cold,
        k_wall, solid, bbox_min, bbox_max,
        r_lobe, w_wall, wall_t, resolution,
        wall_margin_mm, spiral_dir, pitch_factor, lateral_sdf,
        Int(n_layers), Float64(layer_gap_mm))
end

# ─────────────────────────────────────────────────────────────
# SOLUTION
# ─────────────────────────────────────────────────────────────

struct HeatExchangerSolution <: CEMSolution
    problem      :: HeatExchangerProblem
    paths        :: Vector{Vector{Vec3}}   # helix path(s) incl. radial exit extensions
    # Thermal
    Q_W          :: Float64
    Q_target     :: Float64
    T_hot_out    :: Float64
    T_cold_out   :: Float64
    LMTD         :: Float64
    NTU          :: Float64
    ε            :: Float64
    U            :: Float64
    A_septum_m2  :: Float64
    h_hot        :: Float64
    h_cold       :: Float64
    # Flow
    Re_hot       :: Float64
    Re_cold      :: Float64
    v_hot        :: Float64
    v_cold       :: Float64
    flow_hot     :: Float64
    flow_cold    :: Float64
    dp_hot       :: Float64
    dp_cold      :: Float64
    # Geometry
    L_mm         :: Float64
    D_outer_mm   :: Float64
    # SDFs
    sdf_carved   :: Any
    sdf_tube     :: Any
    bbox_min     :: Vec3
    bbox_max     :: Vec3
    resolution   :: Float32
    # Spiral endpoints (before tangential extension) + outward tangents
    entry_point   :: Vec3
    entry_tangent :: Vec3
    exit_point    :: Vec3
    exit_tangent  :: Vec3
end

# ── Protocole CEM ────────────────────────────────────────────────────────────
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

# Génère une tige qui sort du solide depuis p_start dans la direction dir.
function _port_stem(solid, p_start::Vec3, dir::Vec3, r_tube::Float32, step::Float32)
    d2 = dir[1]^2 + dir[2]^2 + dir[3]^2
    dir = d2 > 1f-10 ? dir / sqrt(d2) : Vec3(0f0, 0f0, -1f0)
    pts = Vec3[p_start]
    p   = p_start
    for _ in 1:500
        Float32(solid(p)) > r_tube * 1.5f0 && break
        p = p + step * dir
        push!(pts, p)
    end
    push!(pts, p + dir * r_tube * 2f0)   # léger overshoot
    pts
end

# ─────────────────────────────────────────────────────────────
# SOLVE
# ─────────────────────────────────────────────────────────────

function solve(prob::HeatExchangerProblem; verbose::Bool=true)

    r = Float32(prob.r_lobe)
    w = Float32(prob.w_wall)
    t = Float32(prob.wall_t)
    D_outer_mm = 2.0 * (prob.r_lobe + prob.wall_t)

    _channel_depth = Float32(2 * prob.r_lobe + prob.w_wall + prob.wall_t + prob.wall_margin_mm)

    hot_sdf = if prob.lateral_sdf !== nothing
        let l=prob.lateral_sdf; p -> Float32(l(p)) end
    else
        let s=prob.solid; p -> -Float32(s(p)) end
    end

    # ── Profils paramétriques z(t) et d(t) ───────────────────────────────────
    layer_step = Float32(D_outer_mm + prob.layer_gap_mm)
    _sdf_eps   = max(prob.resolution * 0.5f0, 0.2f0)

    pitch             = Float32(prob.pitch_factor * D_outer_mm)
    z_min             = Float32(prob.bbox_min[3]) + _channel_depth
    z_max             = Float32(prob.bbox_max[3]) - _channel_depth
    L_cyl             = z_max - z_min
    n_turns_per_layer = max(1.0f0, L_cyl / pitch)
    total_turns       = n_turns_per_layer * Float32(prob.n_layers)
    r_est             = min(Float32(prob.bbox_max[1]), Float32(prob.bbox_max[2])) - _channel_depth
    # transition en moins d'un tour : trans_frac exprimé en fraction de couche
    trans_frac        = min(0.6f0, 0.3f0 / max(n_turns_per_layer, 1f0))

    n_total      = max(100, ceil(Int, total_turns * 2f0 * π * r_est / Float32(prob.resolution)))
    angular_step = total_turns * 2f0 * π / Float32(n_total)

    # z(t) : triangle pur boustrophedon
    function z_profile(t_glob::Float32)
        layer_t = t_glob * Float32(prob.n_layers)
        l       = clamp(floor(Int, layer_t), 0, prob.n_layers - 1)
        t_l     = layer_t - Float32(l)
        iseven(l) ? z_min + t_l * L_cyl : z_max - t_l * L_cyl
    end

    # d(t) : constante par couche, transition smooth < 1 tour au changement de couche
    function d_profile(t_glob::Float32)
        layer_t  = t_glob * Float32(prob.n_layers)
        l        = clamp(floor(Int, layer_t), 0, prob.n_layers - 1)
        t_l      = layer_t - Float32(l)
        d_l      = _channel_depth + Float32(l) * layer_step
        if t_l > 1f0 - trans_frac && l < prob.n_layers - 1
            s = (t_l - (1f0 - trans_frac)) / trans_frac
            s = s * s * (3f0 - 2f0 * s)
            d_l + layer_step * s
        else
            d_l
        end
    end

    # Ramp angulaire : ~0.25 tour de montée/descente en régime de chaque côté
    n_ramp = max(4, min(n_total ÷ 4,
                        round(Int, 0.25f0 * 2f0*π*r_est / Float32(prob.resolution))))

    path = Vec3[]
    p_seed = _project_to_level!(hot_sdf,
                 Vec3(r_est, 0f0, z_min), _channel_depth, _sdf_eps)
    push!(path, p_seed)

    for i in 1:n_total
        t_glob = Float32(i) / Float32(n_total)

        p_cur = path[end]
        g  = _sdf_grad(hot_sdf, p_cur, _sdf_eps)
        g2 = g[1]^2 + g[2]^2 + g[3]^2
        gn = g2 > 1f-12 ? g / sqrt(g2) : Vec3(0f0, 0f0, 1f0)
        lat = Vec3(-gn[2], gn[1], 0f0)
        l2  = lat[1]^2 + lat[2]^2
        lat = l2 > 1f-12 ? lat / sqrt(l2) : Vec3(1f0, 0f0, 0f0)

        # Multiplicateur angulaire : ramp doux en début et fin de spirale
        ang_mult = if i <= n_ramp
            s = Float32(i-1) / Float32(n_ramp)
            s * s * (3f0 - 2f0 * s)                # smoothstep 0→1
        elseif i >= n_total - n_ramp + 1
            s = Float32(n_total - i) / Float32(n_ramp)
            s * s * (3f0 - 2f0 * s)                # smoothstep 1→0
        else
            1f0
        end

        r_cur  = sqrt(p_cur[1]^2 + p_cur[2]^2)
        p_lat  = p_cur + prob.spiral_dir * lat * (angular_step * r_cur * ang_mult)
        p_raw  = Vec3(p_lat[1], p_lat[2], z_profile(t_glob))
        p_proj = _project_to_level!(hot_sdf, p_raw, d_profile(t_glob), _sdf_eps)
        push!(path, p_proj)
    end

    # ── Ports verticaux : face → z_min (intro) et z_end → face (outro) ───
    # La dernière couche (l = n_layers-1) va vers z_max si son index est pair
    entry_face_z = Float32(prob.bbox_min[3])
    exit_face_z  = iseven(prob.n_layers - 1) ? Float32(prob.bbox_max[3]) : Float32(prob.bbox_min[3])

    p_spir0 = path[1]
    p_spir1 = path[end]

    n_intro = max(2, ceil(Int, abs(p_spir0[3] - entry_face_z) / Float32(prob.resolution)))
    intro_pts = [Vec3(p_spir0[1], p_spir0[2],
                      entry_face_z + (p_spir0[3] - entry_face_z) * Float32(k) / Float32(n_intro))
                 for k in 0:n_intro-1]

    n_outro = max(2, ceil(Int, abs(exit_face_z - p_spir1[3]) / Float32(prob.resolution)))
    outro_pts = [Vec3(p_spir1[1], p_spir1[2],
                      p_spir1[3] + (exit_face_z - p_spir1[3]) * Float32(k) / Float32(n_outro))
                 for k in 1:n_outro]

    full_path = vcat(intro_pts, path, outro_pts)
    paths = [full_path]

    # ── Endpoints (port d'entrée et port de sortie sur les faces) ─────────
    spiral_entry   = full_path[1]
    spiral_entry_t = Vec3(0f0, 0f0, sign(p_spir0[3] - entry_face_z))
    spiral_exit    = full_path[end]
    spiral_exit_t  = Vec3(0f0, 0f0, sign(exit_face_z - p_spir1[3]))

    # ── Path length ────────────────────────────────────────────
    L_mm = sum(_path_length_mm(p) for p in paths)
    L_m  = L_mm * 1e-3

    # ── SDFs ───────────────────────────────────────────────────
    _r, _w, _t = r, w, t
    sdf_tube   = channels_sdf(paths, profile_figure8(_r, 2f0*_w); fixed_up=true)
    sdf_carved = let s=prob.solid,
                     ch=channels_sdf(paths, profile_figure8(_r+_t, 2f0*_w); fixed_up=true)
        p::Vec3 -> sdf_subtract(Float32(s(p)), ch(p))
    end

    # ── Bbox étendue aux extensions radiales ───────────────────
    pad  = Float32(D_outer_mm) + Float32(prob.wall_t) + 2f0
    bmin = prob.bbox_min
    bmax = prob.bbox_max
    for q in full_path
        bmin = Vec3(min(bmin[1], q[1]-pad), min(bmin[2], q[2]-pad), min(bmin[3], q[3]-pad))
        bmax = Vec3(max(bmax[1], q[1]+pad), max(bmax[2], q[2]+pad), max(bmax[3], q[3]+pad))
    end

    # ── Thermal sizing ─────────────────────────────────────────
    A_septum_m2 = 2.0 * prob.r_lobe * 1e-3 * L_m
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

    dp_hot  = darcy_pressure_drop(blasius_friction(max(Re_hot,  100.0)), L_m, D_h_m, fh.ρ, v_hot)
    dp_cold = darcy_pressure_drop(blasius_friction(max(Re_cold, 100.0)), L_m, D_h_m, fc.ρ, v_cold)

    if verbose
        @printf("HeatExchangerProblem: L=%.0f mm  A_sep=%.4f m²\n", L_mm, A_septum_m2)
        @printf("  Re_hot=%.0f  Re_cold=%.0f  U=%.0f W/(m²·K)\n", Re_hot, Re_cold, U)
        @printf("  NTU=%.2f  ε=%.3f  Q_actual=%.0f / %.0f W\n", NTU, ε, Q_actual, prob.Q_W)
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
        sdf_carved, sdf_tube,
        bmin, bmax, prob.resolution,
        spiral_entry, spiral_entry_t, spiral_exit, spiral_exit_t)
end

# ─────────────────────────────────────────────────────────────
# CLOSEST-POINT SWEEP  (carve_path_cps! / paint_path_cps!)
# ─────────────────────────────────────────────────────────────
#
# Au lieu du min-union sur tous les points du chemin, chaque voxel
# est évalué uniquement au point du chemin le plus proche.
# → septum et parois extérieurs toujours solides, sans post-process.

function _cps_tangents(path::Vector{Vec3})
    n = length(path)
    tangs = Vector{Vec3}(undef, n)
    for i in 1:n
        v = i < n ? path[i+1] - path[i] : path[n] - path[n-1]
        nv = sqrt(v[1]^2 + v[2]^2 + v[3]^2)
        tangs[i] = nv > 1f-10 ? v / nv : Vec3(0f0, 0f0, 1f0)
    end
    tangs
end

# Direction "droite" dans le plan XY (perpendiculaire au tangent projeté)
@inline function _cps_right(tang::Vec3)
    txy = sqrt(tang[1]^2 + tang[2]^2)
    txy > 1f-6 ? (-tang[2]/txy, tang[1]/txy) : (1f0, 0f0)
end

# Passe 1 : construit la grille des distances carrées minimales aux chemin(s)
function _cps_build_dist2!(dist2, xs, ys, zs, paths, r_bound)
    nx, ny, nz = length(xs), length(ys), length(zs)
    dxg = xs[2]-xs[1]; dyg = ys[2]-ys[1]; dzg = zs[2]-zs[1]
    r2  = r_bound^2
    n_ix = ceil(Int, r_bound/dxg) + 1
    n_iy = ceil(Int, r_bound/dyg) + 1
    n_iz = ceil(Int, r_bound/dzg) + 1

    for path in paths, p in path
        ix0 = clamp(searchsortedfirst(xs, p[1]), 1, nx)
        iy0 = clamp(searchsortedfirst(ys, p[2]), 1, ny)
        iz0 = clamp(searchsortedfirst(zs, p[3]), 1, nz)
        for iz in max(1,iz0-n_iz):min(nz,iz0+n_iz)
            dz2 = (zs[iz]-p[3])^2; dz2 > r2 && continue
            for iy in max(1,iy0-n_iy):min(ny,iy0+n_iy)
                dy2 = dz2+(ys[iy]-p[2])^2; dy2 > r2 && continue
                for ix in max(1,ix0-n_ix):min(nx,ix0+n_ix)
                    d2 = dy2+(xs[ix]-p[1])^2
                    if d2 < dist2[ix,iy,iz]
                        dist2[ix,iy,iz] = d2
                    end
                end
            end
        end
    end
end

# Passe 2 : applique le profil uniquement au point le plus proche
function _cps_apply!(grid, dist2, xs, ys, zs, paths, profile, r_bound;
                     fixed_up::Bool=true, mode::Symbol=:min)
    nx, ny, nz = length(xs), length(ys), length(zs)
    dxg = xs[2]-xs[1]; dyg = ys[2]-ys[1]; dzg = zs[2]-zs[1]
    r2  = r_bound^2
    tol = (max(dxg, dyg, dzg))^2  # tolérance pour égalité de distance
    n_ix = ceil(Int, r_bound/dxg) + 1
    n_iy = ceil(Int, r_bound/dyg) + 1
    n_iz = ceil(Int, r_bound/dzg) + 1

    for path in paths
        tangs = _cps_tangents(path)
        # Propagate right vectors: vertical segments (txy≈0) borrow from nearest
        # non-vertical neighbor.  Backward pass first so intro gets spiral-start
        # orientation, forward pass so outro gets spiral-end orientation.
        rights  = [_cps_right(t) for t in tangs]
        is_vert = [sqrt(tangs[i][1]^2 + tangs[i][2]^2) <= 1f-6 for i in eachindex(tangs)]
        # Propagate right vectors: vertical segments borrow from nearest non-vertical
        # neighbor.  Backward pass first so intro gets spiral-start orientation.
        for i in length(rights)-1:-1:1
            is_vert[i] && (rights[i] = rights[i+1])
        end
        for i in 2:length(rights)
            is_vert[i] && (rights[i] = rights[i-1])
        end
        for (pj, p) in enumerate(path)
            rx, ry = rights[pj]
            vert   = is_vert[pj]
            ix0 = clamp(searchsortedfirst(xs, p[1]), 1, nx)
            iy0 = clamp(searchsortedfirst(ys, p[2]), 1, ny)
            iz0 = clamp(searchsortedfirst(zs, p[3]), 1, nz)
            for iz in max(1,iz0-n_iz):min(nz,iz0+n_iz)
                dz = zs[iz]-p[3]; dz2 = dz*dz; dz2 > r2 && continue
                for iy in max(1,iy0-n_iy):min(ny,iy0+n_iy)
                    dy = ys[iy]-p[2]; dy2 = dz2+dy*dy; dy2 > r2 && continue
                    for ix in max(1,ix0-n_ix):min(nx,ix0+n_ix)
                        dx = xs[ix]-p[1]
                        d2 = dy2+dx*dx
                        # Appliquer seulement si ce point est le plus proche (±tol)
                        d2 > dist2[ix,iy,iz] + tol && continue
                        u = dx*rx + dy*ry
                        # Vertical segment: v = XY-perp to right (gives round face opening)
                        # Horizontal segment: v = dz (fixed-up, correct for spiral)
                        v = if !fixed_up
                            dy
                        elseif vert
                            -dx*ry + dy*rx   # perpendicular to right in XY
                        else
                            dz
                        end
                        sv = profile(u, v)
                        if mode === :carve
                            # sdf_subtract(solid, channel) = max(solid, -channel)
                            grid[ix,iy,iz] = max(grid[ix,iy,iz], -sv)
                        elseif mode === :min
                            grid[ix,iy,iz] = min(grid[ix,iy,iz], sv)
                        else  # :set
                            if sv < grid[ix,iy,iz]
                                grid[ix,iy,iz] = sv
                            end
                        end
                    end
                end
            end
        end
    end
end

"""
    carve_path_cps!(grid, xs, ys, zs, paths, profile, r_bound; fixed_up=true)

Creuse les lobes du profil dans `grid` (solid SDF) en évaluant le profil
au point du chemin le plus proche seulement → septum et parois toujours solides.
"""
function carve_path_cps!(grid, xs, ys, zs, paths, profile, r_bound; fixed_up::Bool=true)
    dist2 = fill(Inf32, length(xs), length(ys), length(zs))
    _cps_build_dist2!(dist2, xs, ys, zs, paths, Float32(r_bound))
    _cps_apply!(grid, dist2, xs, ys, zs, paths, profile, Float32(r_bound);
                fixed_up, mode=:carve)
end

"""
    paint_path_cps!(grid, xs, ys, zs, paths, profile, r_bound; fixed_up=true)

Peint les canaux (lobes négatifs) dans `grid` initialisé à grande valeur positive.
Septum et parois restent positifs (invisibles à l'isosurface).
"""
function paint_path_cps!(grid, xs, ys, zs, paths, profile, r_bound; fixed_up::Bool=true)
    dist2 = fill(Inf32, length(xs), length(ys), length(zs))
    _cps_build_dist2!(dist2, xs, ys, zs, paths, Float32(r_bound))
    _cps_apply!(grid, dist2, xs, ys, zs, paths, profile, Float32(r_bound);
                fixed_up, mode=:set)
end

"""
    render_hx(sol; prefix, resolution, output_dir)

Export `{prefix}.stl` — solid body with channel carved out + port stems.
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

    p  = sol.problem
    _r = Float32(p.r_lobe)
    _w = Float32(p.w_wall)
    _t = Float32(p.wall_t)
    _r_bound = 2f0*(_r + _t) + _w
    _profile = profile_figure8(_r + _t, 2f0*_w)

    t0 = time()

    grid, xs, ys, zs = voxelize(p.solid, sol.bbox_min, sol.bbox_max, resolution)
    carve_path_cps!(grid, xs, ys, zs, sol.paths, _profile, _r_bound; fixed_up=true)

    t_vox = round(time()-t0, digits=2)
    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris])
    save(outfile, mesh)
    @printf("  → %s  (vox %.1fs, %d faces)\n", outfile, t_vox, length(faces(mesh)))
end

"""
    render_hx_channels(sol; prefix, resolution, output_dir)

Export `{prefix}.stl` — channel volume only (figure-8 + port bores).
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

    p        = sol.problem
    _r       = Float32(p.r_lobe)
    _w       = Float32(p.w_wall)
    _t       = Float32(p.wall_t)
    _r_bound = 2f0*(_r + _t) + _w
    _profile = profile_figure8(_r + _t, 2f0*_w)

    bbox_min = sol.bbox_min
    bbox_max = sol.bbox_max
    if tight_bbox
        all_pts = Iterators.flatten(sol.paths)
        first_p = first(all_pts)
        minx = first_p[1]; maxx = first_p[1]
        miny = first_p[2]; maxy = first_p[2]
        minz = first_p[3]; maxz = first_p[3]
        for q in all_pts
            minx = min(minx, q[1]); maxx = max(maxx, q[1])
            miny = min(miny, q[2]); maxy = max(maxy, q[2])
            minz = min(minz, q[3]); maxz = max(maxz, q[3])
        end
        pad = _r_bound + resolution * 2f0
        bbox_min = Vec3(minx - pad, miny - pad, minz - pad)
        bbox_max = Vec3(maxx + pad, maxy + pad, maxz + pad)
    end
    @printf("  Volume     : %s → %s mm\n", bbox_min, bbox_max)

    t0   = time()
    dx   = resolution
    xs   = range(bbox_min[1], bbox_max[1]; step=dx) |> collect
    ys   = range(bbox_min[2], bbox_max[2]; step=dx) |> collect
    zs   = range(bbox_min[3], bbox_max[3]; step=dx) |> collect
    grid = fill(_r_bound * 2f0, length(xs), length(ys), length(zs))
    paint_path_cps!(grid, xs, ys, zs, sol.paths, _profile, _r_bound; fixed_up=true)
    t_vox = round(time()-t0, digits=2)

    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris])
    save(outfile, mesh)
    @printf("  → %s  (vox %.1fs, %d faces)\n", outfile, t_vox, length(faces(mesh)))
end
