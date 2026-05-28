# ============================================================
#  cem_helix_chamber.jl — Helical wall cooling for combustion chamber
# ============================================================
#
#  Mirror of cem_helix.jl (spike) but for the chamber shell:
#  - Two concentric skins offset OUTWARD from the hot inner profile
#  - Helical walls between the skins
#  - U-turn torus at the dome top (instead of spike tip)
#
#  Reuses _helix_physics_kernels from cem_helix.jl.

struct ChamberHelixCoolingProblem <: CEMProblem
    # Engine
    F_N::Float64
    p_c_Pa::Float64
    cowl_factor::Float64
    dome_shape::Symbol
    L_star::Float64
    # Combustion gas
    gamma_c::Float64
    T_c_K::Float64
    mu_g::Float64
    cp_g_gas::Float64
    Pr_g::Float64
    c_star::Float64
    # Coolant
    fluid::Any
    Q_flow_m3s::Float64
    T_cool_in_K::Float64
    # Constraints
    dp_max_Pa::Float64
    T_wall_max_K::Float64
    λ_wall_W_mK::Float64
    # Skin thicknesses [mm]
    t_outer::Float32   # hot-side skin (adjacent to combustion gas)
    t_mid::Float32     # mid skin between channel layers
    t_inner::Float32   # cold-side structural skin
    # Helix walls
    wall_mm::Float32
    uturn_k::Float32
    # NLP bounds
    n_min::Int
    n_max::Int
    turns_min::Float64
    turns_max::Float64
    t_ch_min::Float64
    t_ch_max::Float64
    gap_max_mm::Float64
    # Dome truncation: end the helix where r_wall(z) reaches this radius
    # (the U-turn torus sits there). Below this z, hemispherical dome stays solid.
    dome_uturn_r_min_mm::Float64
    # Manual overrides
    n_channels::Int
    turns::Float64
    t_channel::Float32
    t_channel2::Float32
    resolution::Float32
end

function ChamberHelixCoolingProblem(F_N, p_c_Pa;
        combustion       = LOX_RP1,
        cowl_factor      = 1.5,
        dome_shape       = :hemisphere,
        L_star           = 1.2,
        gamma_c          = combustion.gamma,
        T_c_K            = combustion.T_c_K,
        mu_g             = combustion.mu_g,
        cp_g_gas         = combustion.cp_g,
        Pr_g             = combustion.Pr_g,
        c_star           = combustion.c_star,
        fluid            = LOX,
        Q_flow_m3s       = 2e-5,
        T_cool_in_K      = 90.0,
        dp_max_Pa        = 50_000.0,
        T_wall_max_K     = 1150.0,
        λ_wall_W_mK      = 11.0,
        t_outer          = 0.5f0,
        t_mid            = 0.3f0,
        t_inner          = 0.5f0,
        wall_mm          = 0.2f0,
        uturn_k          = 2.0f0,
        n_min            = 0,
        n_max            = 0,
        turns_min        = 1.0,
        turns_max        = 30.0,
        t_ch_min         = 0.3,
        t_ch_max         = 5.0,
        gap_max_mm       = 3.0,
        dome_uturn_r_min_mm = 0.0,   # 0 = auto from sandwich thickness
        n_channels       = 0,
        turns            = 0.0,
        t_channel        = 0.0f0,
        t_channel2       = 0.0f0,
        resolution       = 0.3f0)

    ChamberHelixCoolingProblem(
        Float64(F_N), Float64(p_c_Pa), Float64(cowl_factor),
        Symbol(dome_shape), Float64(L_star),
        Float64(gamma_c), Float64(T_c_K), Float64(mu_g),
        Float64(cp_g_gas), Float64(Pr_g), Float64(c_star),
        fluid, Float64(Q_flow_m3s), Float64(T_cool_in_K),
        Float64(dp_max_Pa), Float64(T_wall_max_K), Float64(λ_wall_W_mK),
        Float32(t_outer), Float32(t_mid), Float32(t_inner),
        Float32(wall_mm), Float32(uturn_k),
        Int(n_min), Int(n_max),
        Float64(turns_min), Float64(turns_max),
        Float64(t_ch_min), Float64(t_ch_max), Float64(gap_max_mm),
        Float64(dome_uturn_r_min_mm),
        Int(n_channels), Float64(turns),
        Float32(t_channel), Float32(t_channel2),
        Float32(resolution))
end

# ─────────────────────────────────────────────────────────────
# Solution
# ─────────────────────────────────────────────────────────────

struct ChamberHelixCoolingSolution <: CEMSolution
    problem::ChamberHelixCoolingProblem
    n_channels::Int
    turns::Float64
    t_channel::Float32
    t_channel2::Float32
    dp_Pa::Float64
    h_cool_W_m2K::Float64
    T_wall_K::Float64
    motors::Vector{Vector{Motor}}
    prof_wall::Function
    _chamber_sdf::Function
    _profile_fn::Function    # r_wall_inner(z) — hot face radius
    _bbox_min::Vec3
    _bbox_max::Vec3
    _geometry_sdf::Function
    _channel_sdf::Function
    params::NamedTuple
end

geometry_sdf(s::ChamberHelixCoolingSolution)    = s._geometry_sdf
remaining_solid(s::ChamberHelixCoolingSolution) = s._geometry_sdf
base_solid(s::ChamberHelixCoolingSolution)      = s._chamber_sdf
bbox(s::ChamberHelixCoolingSolution)            = (s._bbox_min, s._bbox_max)
physics(s::ChamberHelixCoolingSolution)         = s.params
channel_radius(s::ChamberHelixCoolingSolution)  = s.params.D_h_mm / 2f0

function port_positions(s::ChamberHelixCoolingSolution)
    # Entry ports at throat (cowl/bec end) — inner channel layer (closest to hot face)
    z = Float32(s.params.z_port_mm)
    rw = s._profile_fn(z)
    r  = rw + s.params.t_outer + s.t_channel / 2f0
    n  = s.n_channels
    [Vec3(r * cos(Float32(2π * k / n)), r * sin(Float32(2π * k / n)), z) for k in 0:n-1]
end

function port_exits(s::ChamberHelixCoolingSolution)
    # Exit ports at throat — outer channel layer
    z = Float32(s.params.z_port_mm)
    rw = s._profile_fn(z)
    r  = rw + s.params.t_outer + s.t_channel + s.params.t_mid + s.t_channel2 / 2f0
    n  = s.n_channels
    [Vec3(r * cos(Float32(2π * k / n)), r * sin(Float32(2π * k / n)), z) for k in 0:n-1]
end

_fluid_from_sinks(s::ChamberHelixCoolingSolution) = s.problem.fluid

function Base.show(io::IO, s::ChamberHelixCoolingSolution)
    @printf(io, "ChamberHelixCoolingSolution  n=%d  turns=%.1f  t_ch=%.2f/%.2fmm  T_wall=%.0fK  dp=%.0fPa",
        s.n_channels, s.turns, s.t_channel, s.t_channel2, s.T_wall_K, s.dp_Pa)
end

# ─────────────────────────────────────────────────────────────
# Solver
# ─────────────────────────────────────────────────────────────

function solve(prob::ChamberHelixCoolingProblem; verbose::Bool=true)
    # ── 1. Engine sizing + clamp thicknesses to resolution ─────
    params_engine = size_aerospike(prob.F_N, prob.p_c_Pa; cowl_factor=prob.cowl_factor)

    res = Float64(prob.resolution)
    min_feature = 3.0 * res
    t_outer_eff = max(Float64(prob.t_outer), min_feature)
    t_mid_eff   = max(Float64(prob.t_mid),   min_feature)
    t_inner_eff = max(Float64(prob.t_inner), min_feature)
    wall_mm_eff = max(Float64(prob.wall_mm), res)
    t_ch_min_eff = max(prob.t_ch_min, min_feature)
    gap_min_eff  = min_feature

    if verbose
        t_outer_eff > Float64(prob.t_outer) &&
            @printf("  ↑ t_outer clamped %.2f → %.2fmm (3×res)\n", prob.t_outer, t_outer_eff)
        t_mid_eff > Float64(prob.t_mid) &&
            @printf("  ↑ t_mid clamped %.2f → %.2fmm (3×res)\n", prob.t_mid, t_mid_eff)
        t_inner_eff > Float64(prob.t_inner) &&
            @printf("  ↑ t_inner clamped %.2f → %.2fmm (3×res)\n", prob.t_inner, t_inner_eff)
        wall_mm_eff > Float64(prob.wall_mm) &&
            @printf("  ↑ wall_mm clamped %.2f → %.2fmm (1×res)\n", prob.wall_mm, wall_mm_eff)
    end

    # Initial chamber wall thickness estimate (will be refined after NLP)
    wall_t_estimate = t_outer_eff + 2.0 * t_ch_min_eff + t_mid_eff + t_inner_eff

    geo = chamber_setup(params_engine; wall_t_mm=wall_t_estimate,
                        dome_shape=prob.dome_shape, L_star=prob.L_star)
    z_throat   = Float32(geo.z_throat)
    z_top_full = Float32(geo.z_pts[end])

    # Inner profile function r(z): hot-gas side
    z_pts_inner = collect(Float32, geo.z_pts)
    r_pts_inner = collect(Float32, geo.r_inner)
    r_wall_inner(z::Float32) = _interp_linear(clamp(z, z_throat, z_top_full), z_pts_inner, r_pts_inner)

    R_throat = Float64(geo.R_cowl_t)   # narrowest hot-face radius — tightest packing

    # Truncate helix at dome: end where r_wall drops below dome_uturn_r_min.
    # Above that z, dome stays solid (no cooling channels in the apex).
    r_uturn_min = prob.dome_uturn_r_min_mm > 0 ?
                  prob.dome_uturn_r_min_mm :
                  3.0 * (t_outer_eff + 2.0 * t_ch_min_eff + t_mid_eff + t_inner_eff) / 2.0
    z_helix_top = let
        z = z_top_full
        # Walk down profile until r_wall ≥ r_uturn_min
        for i in length(z_pts_inner):-1:1
            if Float64(r_pts_inner[i]) >= r_uturn_min
                z = z_pts_inner[i]; break
            end
        end
        max(z_throat + 1f0, z)
    end
    h_sol = z_helix_top - z_throat

    # ── 2. Bartz HTC at throat (worst case) ─────────────────────
    D_t_m = 2.0 * Float64(params_engine.R_t_eq) / 1000.0
    h_g, T_aw = bartz_htc(prob.p_c_Pa, D_t_m, prob.c_star,
        prob.mu_g, prob.cp_g_gas, prob.Pr_g,
        prob.T_c_K, prob.gamma_c)

    fl = prob.fluid
    Q  = max(prob.Q_flow_m3s, 1e-8)

    h_sol_m   = Float64(h_sol) * 1e-3
    R_mean_m  = R_throat * 1e-3
    t_outer_m = t_outer_eff * 1e-3
    λ_w       = prob.λ_wall_W_mK

    kern = _helix_physics_kernels(Q, fl, h_sol_m, R_mean_m, wall_mm_eff,
                                   h_g, T_aw, t_outer_m, λ_w, prob.T_cool_in_K, R_throat)

    # ── 3. NLP bounds ────────────────────────────────────────────
    # Two packing constraints:
    #   - throat (z=z_throat, r=R_cowl_t)         → tightest along the cylindrical part
    #   - U-turn (z=z_helix_top, r=r_uturn_min)   → tightest at the dome truncation
    # Sample inner-layer radius along the helix path and take the minimum.
    n_samples   = 24
    inner_r_at  = z -> Float64(r_wall_inner(Float32(z))) + t_outer_eff + t_ch_min_eff / 2.0
    z_grid      = range(Float64(z_throat), Float64(z_helix_top); length=n_samples)
    R_inner_min = max(minimum(inner_r_at(z) for z in z_grid), 0.5)

    n_max_pack = floor(Int, 2π * R_throat   / (min_feature + wall_mm_eff))
    n_max_dome = floor(Int, 2π * R_inner_min / (min_feature + wall_mm_eff))
    n_gap_min  = ceil(Int,  2π * R_throat   / (prob.gap_max_mm + wall_mm_eff))
    n_gap_max  = floor(Int, 2π * R_throat   / (gap_min_eff    + wall_mm_eff))
    n_hi_auto  = min(n_max_pack, n_max_dome, n_gap_max)
    n_lo = prob.n_min > 0 ? prob.n_min : max(2, min(n_gap_min, n_hi_auto))
    n_hi = prob.n_max > 0 ? prob.n_max : n_hi_auto

    verbose && @printf("  R_throat=%.2fmm  R_inner_min=%.2fmm  n_max_dome=%d  n∈[%d,%d]\n",
        R_throat, R_inner_min, n_max_dome, n_lo, n_hi)

    # ── 4. NLP solve ─────────────────────────────────────────────
    if prob.n_channels > 0 && prob.turns > 0.0 && prob.t_channel > 0.0f0
        n_ch      = prob.n_channels
        turns_opt = prob.turns
        t_ch1     = Float64(prob.t_channel)
    else
        model = Model(Ipopt.Optimizer)
        verbose || set_silent(model)
        set_silent(model)

        n_start     = Float64(clamp(div(n_lo + n_hi, 2), n_lo, n_hi))
        turns_start = (prob.turns_min + prob.turns_max) / 2.0
        t_ch_start  = (t_ch_min_eff + prob.t_ch_max) / 2.0

        @variable(model, Float64(n_lo) <= n <= Float64(n_hi), start = n_start)
        @variable(model, prob.turns_min <= turns <= prob.turns_max, start = turns_start)
        @variable(model, t_ch_min_eff  <= t_ch  <= prob.t_ch_max, start = t_ch_start)

        _Tw_op = (n, t_ch) -> kern.T_wall(n, t_ch)
        _dp_op = (n, turns, t_ch) -> kern.dp(n, turns, t_ch)

        @operator(model, op_Tw, 2, _Tw_op)
        @operator(model, op_dp, 3, _dp_op)

        @constraint(model, op_dp(n, turns, t_ch) <= prob.dp_max_Pa)
        @constraint(model, n * wall_mm_eff <= 2π * R_throat * 0.9)

        @objective(model, Min, op_Tw(n, t_ch))

        optimize!(model)
        stat_nlp = termination_status(model)
        conv_nlp = stat_nlp ∈ (JuMP.MOI.LOCALLY_SOLVED, JuMP.MOI.OPTIMAL,
            JuMP.MOI.ALMOST_LOCALLY_SOLVED) && has_values(model)

        if conv_nlp
            n_ch      = clamp(round(Int, value(n)), n_lo, n_hi)
            turns_opt = clamp(value(turns), prob.turns_min, prob.turns_max)
            t_ch1     = clamp(value(t_ch), prob.t_ch_min, prob.t_ch_max)
        else
            @warn "ChamberHelixCoolingProblem NLP: $(stat_nlp) — fallback max cooling"
            n_ch      = n_hi
            turns_opt = prob.turns_max
            t_ch1     = prob.t_ch_min
        end

        verbose && @printf("  NLP status: %s\n", string(stat_nlp))
    end

    # Manual overrides
    n_ch      = prob.n_channels > 0 ? prob.n_channels : n_ch
    turns_opt = prob.turns > 0.0 ? prob.turns : turns_opt
    t_ch1     = prob.t_channel > 0.0f0 ? Float64(prob.t_channel) : t_ch1
    t_ch2     = prob.t_channel2 > 0.0f0 ? Float64(prob.t_channel2) : t_ch1

    # ── 5. Final physics ────────────────────────────────────────
    T_wall_final = kern.T_wall(Float64(n_ch), t_ch1)
    dp_final     = kern.dp(Float64(n_ch), turns_opt, t_ch1)
    Re_final     = kern.Re(Float64(n_ch), t_ch1)
    h_cool_final = kern.h_cool(Float64(n_ch), t_ch1)
    v_final      = kern.v(Float64(n_ch), t_ch1)
    gap_mm       = kern.gap_m(Float64(n_ch)) * 1e3
    D_h_mm       = kern.D_h(Float64(n_ch), t_ch1) * 1e3
    L_helix_mm   = kern.L_helix(turns_opt) * 1e3

    if verbose
        @printf("ChamberHelixCoolingProblem:\n")
        @printf("  n_ch=%d  turns=%.1f  t_ch=%.2f/%.2fmm  wall=%.2fmm\n",
            n_ch, turns_opt, t_ch1, t_ch2, wall_mm_eff)
        @printf("  gap=%.2fmm  D_h=%.3fmm  L_helix=%.1fmm\n", gap_mm, D_h_mm, L_helix_mm)
        @printf("  v=%.2fm/s  Re=%.0f  dp=%.0fPa (max=%.0fPa)  %s\n",
            v_final, Re_final, dp_final, prob.dp_max_Pa,
            dp_final ≤ prob.dp_max_Pa ? "✓" : "⚠ OVER")
        @printf("  h_cool=%.0f W/m²K  h_gas=%.0f W/m²K  T_aw=%.0fK\n",
            h_cool_final, h_g, T_aw)
        @printf("  T_wall=%.0fK (max=%.0fK)  %s\n",
            T_wall_final, prob.T_wall_max_K,
            T_wall_final ≤ prob.T_wall_max_K ? "✓" : "⚠ HOT")
    end

    # ── 6. Rebuild chamber geometry with final wall_t ──────────
    t_ch1_f   = Float32(t_ch1)
    t_ch2_f   = Float32(t_ch2)
    t_outer_f = Float32(t_outer_eff)
    t_mid_f   = Float32(t_mid_eff)
    t_inner_f = Float32(t_inner_eff)
    wall_mm_f32 = Float32(wall_mm_eff)
    wall_height = t_ch1_f + t_mid_f + t_ch2_f
    wall_t_final = t_outer_f + wall_height + t_inner_f

    geo_final = chamber_setup(params_engine; wall_t_mm=Float64(wall_t_final),
                              dome_shape=prob.dome_shape, L_star=prob.L_star)
    z_throat   = Float32(geo_final.z_throat)
    z_top_full = Float32(geo_final.z_pts[end])
    z_fond     = Float32(geo_final.z_fond)
    z_pts_f    = collect(Float32, geo_final.z_pts)
    r_pts_f    = collect(Float32, geo_final.r_inner)
    r_wall(z::Float32) = _interp_linear(clamp(z, z_throat, z_top_full), z_pts_f, r_pts_f)

    # ── 7. Helix motors — outward direction (chamber) ───────────
    # End the helix at z_helix_top (dome truncation), then U-turn torus extends above.
    offset_center = t_outer_f + wall_height / 2f0
    r_minor_torus = wall_height / 2f0
    z_hi_motors   = z_helix_top + r_minor_torus
    motors = helix_wall_motors(z_throat, z_hi_motors, n_ch, turns_opt,
                                r_wall, offset_center; direction=+1)

    prof = profile_rect(wall_height, wall_mm_f32)

    # Port z: a bit above throat
    z_port_mm = Float64(z_throat) + 2.0   # 2mm above throat plane

    result_params = (
        n_channels  = n_ch,
        turns       = turns_opt,
        t_channel   = t_ch1_f,
        t_channel2  = t_ch2_f,
        t_outer     = t_outer_f,
        t_mid       = t_mid_f,
        t_inner     = t_inner_f,
        wall_mm     = wall_mm_f32,
        uturn_k     = prob.uturn_k,
        gap_mm      = Float32(gap_mm),
        dp_Pa       = dp_final,
        h_cool      = h_cool_final,
        h_gas       = h_g,
        T_aw_K      = T_aw,
        T_wall_K    = T_wall_final,
        R_throat_mm    = R_throat,
        D_h_mm         = Float32(D_h_mm),
        wall_t_mm      = Float64(wall_t_final),
        z_throat_mm    = Float64(z_throat),
        z_top_mm       = Float64(z_top_full),
        z_helix_top_mm = Float64(z_helix_top),
        z_fond_mm      = Float64(z_fond),
        z_port_mm      = z_port_mm,
    )

    chamber_sdf_fn = geo_final.chamber_sdf

    ChamberHelixCoolingSolution(
        prob, n_ch, turns_opt, t_ch1_f, t_ch2_f,
        dp_final, h_cool_final, T_wall_final,
        motors, prof,
        chamber_sdf_fn, r_wall,
        geo_final.bbox_min, geo_final.bbox_max,
        chamber_sdf_fn, chamber_sdf_fn,
        result_params)
end

# ─────────────────────────────────────────────────────────────
# Render — wall-building voxelization for chamber
# ─────────────────────────────────────────────────────────────

function render_all(sol::ChamberHelixCoolingSolution;
    prefix="chamber_helix",
    resolution::Float32=sol.problem.resolution,
    output_dir="output",
    carved_manifolds::Vector{ManifoldSolution}=ManifoldSolution[],
    bbox_override::Union{Nothing,Tuple{Vec3,Vec3}}=nothing,
    formats=(:vtk,))

    mkpath(output_dir)
    solid_path = joinpath(output_dir, "$(prefix)_solid")
    ch_path    = joinpath(output_dir, "$(prefix)_channels")

    if bbox_override !== nothing
        bmin, bmax = bbox_override
    else
        bmin, bmax = bbox(sol)
        for m in carved_manifolds
            mb1, mb2 = bbox(m)
            bmin = Vec3(min(bmin[1], mb1[1]), min(bmin[2], mb1[2]), min(bmin[3], mb1[3]))
            bmax = Vec3(max(bmax[1], mb2[1]), max(bmax[2], mb2[2]), max(bmax[3], mb2[3]))
        end
    end

    println("\n=== render ChamberHelixCoolingSolution → $output_dir/$prefix ===")

    # ── Voxelize full chamber envelope (sparse, narrow-band block storage) ──
    outer_grid, xs, ys, zs = voxelize(sol._chamber_sdf, bmin, bmax, resolution; sparse=true)
    nx, ny, nz = outer_grid.dims
    B = outer_grid.block_size

    t_outer = sol.params.t_outer
    t_mid   = sol.params.t_mid
    t_inner = sol.params.t_inner
    t_ch1   = sol.t_channel
    t_ch2   = sol.t_channel2
    n_ch    = sol.n_channels

    wall_height = t_ch1 + t_mid + t_ch2
    rb = wall_height / 2f0 + 1f0
    wall_grids = paint_helix_walls_sparse(xs, ys, zs, sol.motors, sol.prof_wall, rb)

    # Offset δ from hot face to each layer boundary (outward)
    d_layer1 = t_outer + t_ch1
    d_mid    = d_layer1 + t_mid
    d_layer2 = d_mid + t_ch2
    d_void   = d_layer2 + t_inner

    z_throat    = Float32(sol.params.z_throat_mm)
    z_helix_top = Float32(sol.params.z_helix_top_mm)
    r_wall      = sol._profile_fn

    z_torus = z_helix_top
    R_top_at_torus = r_wall(z_torus)
    r_minor_outer  = (t_outer + t_ch1 + t_mid + t_ch2 + t_inner) / 2f0
    R_major_outer  = R_top_at_torus + r_minor_outer
    r_center       = R_major_outer
    r_minor_inner  = (t_ch1 + t_mid + t_ch2) / 2f0

    solid_grid = SparseGrid((nx, ny, nz), xs, ys, zs; bg_value=1f0, block_size=B)
    ch_grid    = SparseGrid((nx, ny, nz), xs, ys, zs; bg_value=1f0, block_size=B)

    # Union of active blocks across outer + all wall_grids
    active_keys = Set{NTuple{3,Int}}()
    union!(active_keys, keys(outer_grid.blocks))
    for wg in wall_grids
        union!(active_keys, keys(wg.blocks))
    end
    println("Sparse render  : $(length(active_keys)) active blocks (chamber helix)")

    # Pre-allocate scratch arrays reused across blocks
    bg = outer_grid.bg_value

    for key in active_keys
        bi, bj, bk = key
        i_lo = bi * B + 1; i_hi = min(i_lo + B - 1, nx)
        j_lo = bj * B + 1; j_hi = min(j_lo + B - 1, ny)
        k_lo = bk * B + 1; k_hi = min(k_lo + B - 1, nz)
        di = i_hi - i_lo + 1
        dj = j_hi - j_lo + 1
        dk = k_hi - k_lo + 1

        # Fetch outer block (bg if not allocated)
        outer_blk = get(outer_grid.blocks, key, nothing)
        # Fetch wall blocks for each channel (nothing if not allocated)
        wall_blks = [get(wg.blocks, key, nothing) for wg in wall_grids]

        # Local 16³ output buffers
        solid_blk = fill(1f0, B, B, B)
        ch_blk    = fill(1f0, B, B, B)
        any_solid = false
        any_ch    = false

        @inbounds for lk in 1:dk, lj in 1:dj, li in 1:di
            i = i_lo + li - 1
            j = j_lo + lj - 1
            k = k_lo + lk - 1
            s_out = outer_blk === nothing ? bg : outer_blk[li, lj, lk]
            r_xy  = sqrt(xs[i]^2 + ys[j]^2)
            z     = clamp(zs[k], z_throat, z_helix_top)
            rw    = r_wall(z)
            z_cap_lo = z_throat - zs[k]
            z_cap_hi = zs[k] - z_helix_top

            s_above_0        = max((rw + 0f0)      - r_xy, z_cap_lo, z_cap_hi)
            s_above_d_layer1 = max((rw + d_layer1) - r_xy, z_cap_lo, z_cap_hi)
            s_above_d_layer2 = max((rw + d_layer2) - r_xy, z_cap_lo, z_cap_hi)
            s_above_t_outer  = max((rw + t_outer)  - r_xy, z_cap_lo, z_cap_hi)
            s_below_t_outer  = max(r_xy - (rw + t_outer),  z_cap_lo, z_cap_hi)
            s_below_d_mid    = max(r_xy - (rw + d_mid),    z_cap_lo, z_cap_hi)
            s_below_d_layer2 = max(r_xy - (rw + d_layer2), z_cap_lo, z_cap_hi)
            s_below_d_void   = max(r_xy - (rw + d_void),   z_cap_lo, z_cap_hi)

            skin_outer = max(s_above_0,        s_below_t_outer)
            skin_mid   = max(s_above_d_layer1, s_below_d_mid)
            skin_inner = max(s_above_d_layer2, s_below_d_void)

            # Union of wall fins (bg=1 if block absent)
            w = 1f0
            for c in 1:n_ch
                wblk = wall_blks[c]
                wv = wblk === nothing ? 1f0 : wblk[li, lj, lk]
                if wv < w
                    w = wv
                end
            end

            w_clipped = max(w, s_above_t_outer, s_below_d_layer2)

            z_cut = z_torus - zs[k]
            s_torus_outer = max(sqrt((r_xy - R_major_outer)^2 + (zs[k] - z_torus)^2) - r_minor_outer, z_cut)
            s_torus_inner = max(sqrt((r_xy - r_center)^2      + (zs[k] - z_torus)^2) - r_minor_inner, z_cut)

            sv = min(skin_outer, skin_mid, skin_inner, w_clipped)
            if s_torus_outer < 0f0
                sv = min(sv, s_torus_outer)
            end
            sv = max(sv, min(-s_torus_inner, w))
            if zs[k] > z_helix_top
                sv = min(sv, s_out)
            end

            if sv < 1f0
                solid_blk[li, lj, lk] = sv
                any_solid = true
            end
            if w < 1f0
                ch_blk[li, lj, lk] = w
                any_ch = true
            end
        end

        any_solid && (solid_grid.blocks[key] = solid_blk)
        any_ch    && (ch_grid.blocks[key]    = ch_blk)
    end

    println("After helix    : solid $(n_active(solid_grid)) blocks  ch $(n_active(ch_grid)) blocks")

    # ── Carve manifolds (sparse-aware: paint_sdf!/carve_sdf! dispatch on SparseGrid) ──
    if !isempty(carved_manifolds)
        _apply_manifolds!(solid_grid, ch_grid, xs, ys, zs, carved_manifolds)
    end

    println("Final          : solid $(round(memory_bytes(solid_grid)/1024^2, digits=1)) MB  ch $(round(memory_bytes(ch_grid)/1024^2, digits=1)) MB  (dense=$(round(nx*ny*nz*4/1024^2, digits=1)) MB each)")

    export_mesh(solid_grid, xs, ys, zs, solid_path; formats=formats)
    export_mesh(ch_grid,    xs, ys, zs, ch_path;    formats=formats)

    return (sol=sol, solid_grid=solid_grid, ch_grid=ch_grid, xs=xs, ys=ys, zs=zs)
end
