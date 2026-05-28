# ============================================================
#  cem_helix.jl — Helical wall cooling for aerospike
# ============================================================
#
#  Counter-rotating dual-layer wall-fin cooling on spike body.
#  Layer 1 (outer): positive turns, Layer 2 (inner): negative turns.
#  Near the tip, a U-turn zone merges both layers for flow continuity.
#
#  This is an *additive* approach (build walls between skins)
#  rather than the *subtractive* approach in CoolingSolution
#  (carve channels from solid).

using JuMP
import Ipopt

# ─────────────────────────────────────────────────────────────
# Problem
# ─────────────────────────────────────────────────────────────

struct HelixCoolingProblem <: CEMProblem
    # Engine
    F_N::Float64
    p_c_Pa::Float64
    chamber_z_fond_mm::Float64
    cowl_factor::Float64
    truncation::Float64
    # Combustion gas (for Bartz HTC)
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
    # Wall material
    λ_wall_W_mK::Float64
    # Skin thicknesses [mm]
    t_outer::Float32
    t_mid::Float32
    t_inner::Float32
    # Wall fin tangential thickness [mm]
    wall_mm::Float32
    # U-turn multiplier: uturn height = uturn_k * gap_mm (default 2.0)
    uturn_k::Float32
    # Variable bounds for NLP
    n_min::Int              # 0 = auto from packing
    n_max::Int              # 0 = auto from packing
    turns_min::Float64
    turns_max::Float64
    t_ch_min::Float64       # channel radial gap [mm]
    t_ch_max::Float64
    gap_max_mm::Float64     # max gap between walls [mm] (drives n_channels up)
    # Manual overrides (0 = NLP decides)
    n_channels::Int
    turns::Float64
    t_channel::Float32
    t_channel2::Float32
    # Rendering
    resolution::Float32
end

function HelixCoolingProblem(F_N, p_c_Pa, chamber_z_fond_mm::Real;
    combustion       = LOX_RP1,
    cowl_factor      = 1.5,
    truncation       = 0.40,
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
    n_channels       = 0,
    turns            = 0.0,
    t_channel        = 0.0f0,
    t_channel2       = 0.0f0,
    resolution       = 0.3f0)

    HelixCoolingProblem(
        Float64(F_N), Float64(p_c_Pa), Float64(chamber_z_fond_mm), Float64(cowl_factor), Float64(truncation),
        Float64(gamma_c), Float64(T_c_K), Float64(mu_g),
        Float64(cp_g_gas), Float64(Pr_g), Float64(c_star),
        fluid, Float64(Q_flow_m3s), Float64(T_cool_in_K),
        Float64(dp_max_Pa), Float64(T_wall_max_K), Float64(λ_wall_W_mK),
        Float32(t_outer), Float32(t_mid), Float32(t_inner),
        Float32(wall_mm), Float32(uturn_k),
        Int(n_min), Int(n_max),
        Float64(turns_min), Float64(turns_max),
        Float64(t_ch_min), Float64(t_ch_max), Float64(gap_max_mm),
        Int(n_channels), Float64(turns),
        Float32(t_channel), Float32(t_channel2),
        Float32(resolution))
end

# Convenience: derive chamber_z_fond_mm from a ChamberSolution
function HelixCoolingProblem(F_N, p_c_Pa, chamber::CEMSolution; kwargs...)
    HelixCoolingProblem(F_N, p_c_Pa, Float64(physics(chamber).z_fond_mm); kwargs...)
end

# ─────────────────────────────────────────────────────────────
# Solution
# ─────────────────────────────────────────────────────────────

struct HelixCoolingSolution <: CEMSolution
    problem::HelixCoolingProblem
    # Sized parameters
    n_channels::Int
    turns::Float64
    t_channel::Float32
    t_channel2::Float32
    # Physics results
    dp_Pa::Float64
    h_cool_W_m2K::Float64
    T_wall_K::Float64
    # Motor chains — single continuous path per channel (layer1 → uturn → layer2)
    motors::Vector{Vector{Motor}}
    # Profile function for wall fin
    prof_wall::Function
    # Spike geometry
    _spike_sdf::Function
    _profile_fn::Function    # r_wall(z)
    _bbox_min::Vec3
    _bbox_max::Vec3
    # CEM protocol
    _geometry_sdf::Function
    _channel_sdf::Function
    params::NamedTuple
end

geometry_sdf(s::HelixCoolingSolution) = s._geometry_sdf
remaining_solid(s::HelixCoolingSolution) = s._geometry_sdf
base_solid(s::HelixCoolingSolution) = s._spike_sdf
bbox(s::HelixCoolingSolution) = (s._bbox_min, s._bbox_max)
physics(s::HelixCoolingSolution) = s.params
channel_radius(s::HelixCoolingSolution) = s.params.D_h_mm / 2f0

function port_positions(s::HelixCoolingSolution)
    # Entry ports: inner channel layer at z_hi (base) — coolant enters inner, U-turns, exits outer
    z = Float32(s.params.h_base_mm)
    r = s._profile_fn(z) - s.params.t_outer - s.t_channel - s.params.t_mid - s.t_channel2 / 2f0
    n = s.n_channels
    [Vec3(r * cos(Float32(2π * k / n)), r * sin(Float32(2π * k / n)), z) for k in 0:n-1]
end

function port_exits(s::HelixCoolingSolution)
    # Exit ports: outer channel layer at z_hi (base)
    z = Float32(s.params.h_base_mm)
    r = s._profile_fn(z) - s.params.t_outer - s.t_channel / 2f0
    n = s.n_channels
    [Vec3(r * cos(Float32(2π * k / n)), r * sin(Float32(2π * k / n)), z) for k in 0:n-1]
end

_fluid_from_sinks(s::HelixCoolingSolution) = s.problem.fluid

function Base.show(io::IO, s::HelixCoolingSolution)
    @printf(io, "HelixCoolingSolution  n=%d  turns=%.1f  t_ch=%.2f/%.2fmm  T_wall=%.0fK  dp=%.0fPa",
        s.n_channels, s.turns, s.t_channel, s.t_channel2, s.T_wall_K, s.dp_Pa)
end

# ─────────────────────────────────────────────────────────────
# Physics kernels (ForwardDiff-compatible, no branches on vars)
# ─────────────────────────────────────────────────────────────

# All inputs in design units: n (count), turns (count), t_ch (mm)
# Constants captured via closures: Q, fl, h_sol_m, R_mean_m, wall_mm, h_g, T_aw, t_outer_m, λ_w, T_cool_in, R_throat_mm

function _helix_physics_kernels(Q, fl, h_sol_m, R_mean_m, wall_mm_f,
                                 h_g, T_aw, t_outer_m, λ_w, T_cool_in, R_throat_mm)
    # Gap between walls at throat [m]
    _gap_m = n -> (2π * R_throat_mm / n - wall_mm_f) * 1e-3

    # Helical path length [m]
    _L_helix = turns -> sqrt(h_sol_m^2 + (2π * R_mean_m * turns)^2)

    # Hydraulic diameter [m] — rectangular: D_h = 2·gap·t_ch / (gap + t_ch)
    _D_h = (n, t_ch) -> 2.0 * _gap_m(n) * (t_ch * 1e-3) / (_gap_m(n) + t_ch * 1e-3)

    # Flow per channel [m³/s] — 2 layers × n channels
    _Q_ch = n -> Q / (2.0 * n)

    # Cross-section area [m²]
    _A_ch = (n, t_ch) -> _gap_m(n) * t_ch * 1e-3

    # Velocity [m/s]
    _v = (n, t_ch) -> _Q_ch(n) / _A_ch(n, t_ch)

    # Reynolds number
    _Re = (n, t_ch) -> fl.ρ * _v(n, t_ch) * _D_h(n, t_ch) / fl.μ

    # Dittus-Boelter HTC [W/m²K] (smooth, no branch — works for Re>~2300)
    _h_cool = (n, t_ch) -> 0.023 * _Re(n, t_ch)^0.8 * fl.Pr^0.4 * fl.k / _D_h(n, t_ch)

    # Overall U [W/m²K]
    _U = (n, t_ch) -> 1.0 / (1.0 / h_g + t_outer_m / λ_w + 1.0 / _h_cool(n, t_ch))

    # Wall temperature [K]
    _T_wall = (n, t_ch) -> T_aw - _U(n, t_ch) * (T_aw - T_cool_in) / h_g

    # Pressure drop [Pa] — Blasius friction
    _f = (n, t_ch) -> 0.316 * _Re(n, t_ch)^(-0.25)
    _dp = (n, turns, t_ch) -> _f(n, t_ch) * (_L_helix(turns) / _D_h(n, t_ch)) *
                               fl.ρ * _v(n, t_ch)^2 / 2.0

    return (T_wall=_T_wall, dp=_dp, Re=_Re, h_cool=_h_cool, v=_v,
            gap_m=_gap_m, D_h=_D_h, L_helix=_L_helix)
end

# ─────────────────────────────────────────────────────────────
# Solver
# ─────────────────────────────────────────────────────────────

function solve(prob::HelixCoolingProblem; verbose::Bool=true)
    # ── 1. Spike geometry ────────────────────────────────────────
    params_engine = size_aerospike(prob.F_N, prob.p_c_Pa; cowl_factor=prob.cowl_factor, truncation=prob.truncation)
    h_base = Float32(prob.chamber_z_fond_mm)
    geo    = spike_setup(params_engine; h_base=h_base)
    z_lo   = -geo.L_spike
    z_hi   = Float32(geo.h_base)
    h_sol  = z_hi - z_lo

    r_wall(z::Float32) = Float32(geo.profile_fn(Float64(z)))
    R_throat = Float64(geo.R_throat)

    # ── 2. Bartz HTC at throat (worst case) ──────────────────────
    D_t_m = 2.0 * Float64(params_engine.R_t_eq) / 1000.0
    h_g, T_aw = bartz_htc(prob.p_c_Pa, D_t_m, prob.c_star,
        prob.mu_g, prob.cp_g_gas, prob.Pr_g,
        prob.T_c_K, prob.gamma_c)

    fl = prob.fluid
    Q = max(prob.Q_flow_m3s, 1e-8)

    # ── 3. Minimum feature size from resolution ──────────────────
    res = Float64(prob.resolution)
    min_feature = 3.0 * res   # ≥ 3 voxels to resolve a feature

    # Clamp geometry to min_feature (2 voxels)
    # wall_mm = traced fin, only needs 1 voxel (res)
    t_outer_eff  = max(Float64(prob.t_outer),  min_feature)
    t_mid_eff    = max(Float64(prob.t_mid),    min_feature)
    t_inner_eff  = max(Float64(prob.t_inner),  min_feature)
    wall_mm_eff  = max(Float64(prob.wall_mm),  res)
    t_ch_min_eff = max(prob.t_ch_min, min_feature)
    gap_min_eff  = min_feature

    if verbose
        t_outer_eff > Float64(prob.t_outer) &&
            @printf("  ↑ t_outer clamped %.2f → %.2fmm (2×res)\n", prob.t_outer, t_outer_eff)
        t_mid_eff > Float64(prob.t_mid) &&
            @printf("  ↑ t_mid clamped %.2f → %.2fmm (2×res)\n", prob.t_mid, t_mid_eff)
        t_inner_eff > Float64(prob.t_inner) &&
            @printf("  ↑ t_inner clamped %.2f → %.2fmm (2×res)\n", prob.t_inner, t_inner_eff)
        wall_mm_eff > Float64(prob.wall_mm) &&
            @printf("  ↑ wall_mm clamped %.2f → %.2fmm (1×res)\n", prob.wall_mm, wall_mm_eff)
    end

    # Derived constants (use effective values)
    h_sol_m  = Float64(h_sol) * 1e-3
    R_mean_m = R_throat * 1e-3
    t_outer_m = t_outer_eff * 1e-3
    λ_w = prob.λ_wall_W_mK
    wall_mm_f = wall_mm_eff

    # Physics kernels
    kern = _helix_physics_kernels(Q, fl, h_sol_m, R_mean_m, wall_mm_f,
                                   h_g, T_aw, t_outer_m, λ_w, prob.T_cool_in_K, R_throat)

    # ── 4. NLP bounds ────────────────────────────────────────────
    # Tip radius — inner layer is the tightest cross-section
    R_tip = Float64(geo.profile_fn(Float64(z_lo)))
    d_to_inner_layer = t_outer_eff + t_ch_min_eff + t_mid_eff + t_ch_min_eff / 2.0
    R_tip_inner = max(R_tip - d_to_inner_layer, 0.5)
    # Gap at tip inner must be ≥ min_feature: 2π·R_tip_inner/n - wall ≥ min_feature
    n_max_tip  = floor(Int, 2π * R_tip_inner / (min_feature + wall_mm_f))
    # Packing at throat: n * wall_mm ≤ 2π * R_throat
    n_max_pack = floor(Int, 2π * R_throat / wall_mm_f)
    # Gap ≤ gap_max → n ≥ ...
    n_gap_min = ceil(Int, 2π * R_throat / (prob.gap_max_mm + wall_mm_f))
    # Gap ≥ min_feature → n ≤ ...
    n_gap_max = floor(Int, 2π * R_throat / (gap_min_eff + wall_mm_f))
    n_hi_auto = min(n_max_pack, n_gap_max, n_max_tip)
    n_lo = prob.n_min > 0 ? prob.n_min : max(2, min(n_gap_min, n_hi_auto))
    n_hi = prob.n_max > 0 ? prob.n_max : n_hi_auto

    verbose && @printf("  R_tip=%.2fmm  n_max_tip=%d  n∈[%d,%d]\n",
        R_tip, n_max_tip, n_lo, n_hi)

    # ── 5. NLP: 3 variables (n, turns, t_ch) ────────────────────
    if prob.n_channels > 0 && prob.turns > 0.0 && prob.t_channel > 0.0f0
        # All manual — skip NLP
        n_ch = prob.n_channels
        turns_opt = prob.turns
        t_ch1 = Float64(prob.t_channel)
        if verbose && t_ch1 < min_feature
            @printf("  ↑ t_channel=%.2fmm < 2×res=%.2fmm — under-resolved\n", t_ch1, min_feature)
        end
    else
        model = Model(Ipopt.Optimizer)
        verbose || set_silent(model)
        set_silent(model)  # Ipopt is noisy

        n_start    = Float64(clamp(div(n_lo + n_hi, 2), n_lo, n_hi))
        turns_start = (prob.turns_min + prob.turns_max) / 2.0
        t_ch_start  = (t_ch_min_eff + prob.t_ch_max) / 2.0

        @variable(model, Float64(n_lo) <= n <= Float64(n_hi), start = n_start)
        @variable(model, prob.turns_min <= turns <= prob.turns_max, start = turns_start)
        @variable(model, t_ch_min_eff   <= t_ch  <= prob.t_ch_max, start = t_ch_start)

        _Tw_op  = (n, t_ch) -> kern.T_wall(n, t_ch)
        _dp_op  = (n, turns, t_ch) -> kern.dp(n, turns, t_ch)

        @operator(model, op_Tw, 2, _Tw_op)
        @operator(model, op_dp, 3, _dp_op)

        # Constraints
        @constraint(model, op_dp(n, turns, t_ch) <= prob.dp_max_Pa)
        # Packing: n * wall_mm < 2π * R_throat
        @constraint(model, n * wall_mm_f <= 2π * R_throat * 0.9)

        # Objective: minimize wall temperature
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
            @warn "HelixCoolingProblem NLP: $(stat_nlp) — fallback max cooling"
            n_ch      = n_hi
            turns_opt = prob.turns_max
            t_ch1     = prob.t_ch_min
        end

        verbose && @printf("  NLP status: %s\n", string(stat_nlp))
    end

    # Apply manual overrides where specified
    n_ch      = prob.n_channels > 0 ? prob.n_channels : n_ch
    turns_opt = prob.turns > 0.0 ? prob.turns : turns_opt
    t_ch1     = prob.t_channel > 0.0f0 ? Float64(prob.t_channel) : t_ch1
    t_ch2     = prob.t_channel2 > 0.0f0 ? Float64(prob.t_channel2) : t_ch1

    # ── 5. Evaluate final physics ────────────────────────────────
    T_wall_final = kern.T_wall(Float64(n_ch), t_ch1)
    dp_final     = kern.dp(Float64(n_ch), turns_opt, t_ch1)
    Re_final     = kern.Re(Float64(n_ch), t_ch1)
    h_cool_final = kern.h_cool(Float64(n_ch), t_ch1)
    v_final      = kern.v(Float64(n_ch), t_ch1)
    gap_mm       = kern.gap_m(Float64(n_ch)) * 1e3
    D_h_mm       = kern.D_h(Float64(n_ch), t_ch1) * 1e3
    L_helix_mm   = kern.L_helix(turns_opt) * 1e3

    if verbose
        @printf("HelixCoolingProblem:\n")
        @printf("  n_ch=%d  turns=%.1f  t_ch=%.2f/%.2fmm  wall=%.2fmm\n",
            n_ch, turns_opt, t_ch1, t_ch2, wall_mm_eff)
        @printf("  gap=%.2fmm  D_h=%.3fmm  L_helix=%.1fmm\n",
            gap_mm, D_h_mm, L_helix_mm)
        @printf("  v=%.2fm/s  Re=%.0f  dp=%.0fPa (max=%.0fPa)  %s\n",
            v_final, Re_final, dp_final, prob.dp_max_Pa,
            dp_final ≤ prob.dp_max_Pa ? "✓" : "⚠ OVER")
        @printf("  h_cool=%.0f W/m²K  h_gas=%.0f W/m²K  T_aw=%.0fK\n",
            h_cool_final, h_g, T_aw)
        @printf("  T_wall=%.0fK (max=%.0fK)  %s\n",
            T_wall_final, prob.T_wall_max_K,
            T_wall_final ≤ prob.T_wall_max_K ? "✓" : "⚠ HOT")
    end

    # ── 7. Build motor chains — single helix per channel ─────────
    t_ch1_f = Float32(t_ch1)
    t_ch2_f = Float32(t_ch2)
    t_outer_f = Float32(t_outer_eff)
    t_mid_f   = Float32(t_mid_eff)
    t_inner_f = Float32(t_inner_eff)
    wall_mm_f32 = Float32(wall_mm_eff)
    # Single offset: center of full span (ch1 + mid + ch2)
    wall_height = t_ch1_f + t_mid_f + t_ch2_f
    offset_center = t_outer_f + wall_height / 2f0

    # Extend motors below z_lo into torus zone so walls are painted there
    r_minor_torus = wall_height / 2f0
    z_lo_motors = z_lo - r_minor_torus
    motors = helix_wall_motors(z_lo_motors, z_hi, n_ch, turns_opt, r_wall, offset_center)

    # Wall profile spans both channels + mid
    prof = profile_rect(wall_height, wall_mm_f32)

    # ── 8. Build solution ────────────────────────────────────────
    solid_outer = geo.spike_sdf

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
        R_throat_mm = R_throat,
        D_h_mm      = Float32(D_h_mm),
        L_spike_mm  = Float64(geo.L_spike),
        h_base_mm   = Float64(h_base),
    )

    HelixCoolingSolution(
        prob, n_ch, turns_opt, t_ch1_f, t_ch2_f,
        dp_final, h_cool_final, T_wall_final,
        motors, prof,
        solid_outer, z -> Float32(geo.profile_fn(Float64(z))),
        geo.bbox_min, geo.bbox_max,
        solid_outer, solid_outer,
        result_params)
end

# ─────────────────────────────────────────────────────────────
# Rendering — wall-building voxelization
# ─────────────────────────────────────────────────────────────

function render_all(sol::HelixCoolingSolution;
    prefix="helix",
    resolution::Float32=sol.problem.resolution,
    output_dir="output",
    carved_manifolds::Vector{ManifoldSolution}=ManifoldSolution[],
    bbox_override::Union{Nothing,Tuple{Vec3,Vec3}}=nothing,
    formats=(:vtk,))

    mkpath(output_dir)
    solid_path = joinpath(output_dir, "$(prefix)_solid")
    ch_path    = joinpath(output_dir, "$(prefix)_channels")

    prob = sol.problem
    if bbox_override !== nothing
        bmin, bmax = bbox_override
    else
        bmin, bmax = bbox(sol)
        # Extend bbox to include manifolds
        for m in carved_manifolds
            mb1, mb2 = bbox(m)
            bmin = Vec3(min(bmin[1], mb1[1]), min(bmin[2], mb1[2]), min(bmin[3], mb1[3]))
            bmax = Vec3(max(bmax[1], mb2[1]), max(bmax[2], mb2[2]), max(bmax[3], mb2[3]))
        end
    end

    println("\n=== render HelixCoolingSolution → $output_dir/$prefix ===")

    # ── Voxelize outer envelope (sparse) ─────────────────────────
    outer_grid, xs, ys, zs = voxelize(sol._spike_sdf, bmin, bmax, resolution; sparse=true)
    nx, ny, nz = outer_grid.dims
    B = outer_grid.block_size

    t_outer  = sol.params.t_outer
    t_mid    = sol.params.t_mid
    t_inner  = sol.params.t_inner
    t_ch1    = sol.t_channel
    t_ch2    = sol.t_channel2

    wall_height = t_ch1 + t_mid + t_ch2
    rb = wall_height / 2f0 + 1f0
    wall_grids = paint_helix_walls_sparse(xs, ys, zs, sol.motors, sol.prof_wall, rb)
    d_layer1 = t_outer + t_ch1
    d_mid    = d_layer1 + t_mid
    d_layer2 = d_mid + t_ch2
    d_void   = d_layer2 + t_inner
    n_ch     = sol.n_channels

    z_lo = Float32(-sol.params.L_spike_mm)
    z_hi = Float32(sol.params.h_base_mm)
    r_wall = sol._profile_fn

    # U-turn torus at spike tip
    z_torus = z_lo
    R_tip_at_torus = r_wall(z_torus)
    r_minor_outer = (t_outer + t_ch1 + t_mid + t_ch2 + t_inner) / 2f0
    R_major_outer = R_tip_at_torus - r_minor_outer
    r_center      = R_major_outer
    r_minor_inner = (t_ch1 + t_mid + t_ch2) / 2f0

    solid_grid = SparseGrid((nx, ny, nz), xs, ys, zs; bg_value=1f0, block_size=B)
    ch_grid    = SparseGrid((nx, ny, nz), xs, ys, zs; bg_value=1f0, block_size=B)

    # Union of active blocks across outer + all wall_grids
    active_keys = Set{NTuple{3,Int}}()
    union!(active_keys, keys(outer_grid.blocks))
    for wg in wall_grids
        union!(active_keys, keys(wg.blocks))
    end
    println("Sparse render  : $(length(active_keys)) active blocks (spike helix)")

    bg = outer_grid.bg_value

    for key in active_keys
        bi, bj, bk = key
        i_lo = bi * B + 1; i_hi = min(i_lo + B - 1, nx)
        j_lo = bj * B + 1; j_hi = min(j_lo + B - 1, ny)
        k_lo = bk * B + 1; k_hi = min(k_lo + B - 1, nz)
        di = i_hi - i_lo + 1
        dj = j_hi - j_lo + 1
        dk = k_hi - k_lo + 1

        outer_blk = get(outer_grid.blocks, key, nothing)
        wall_blks = [get(wg.blocks, key, nothing) for wg in wall_grids]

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
            z     = clamp(zs[k], z_lo, z_hi)
            rw    = r_wall(z)
            z_cap_lo = -(zs[k] - z_lo)
            z_cap_hi = zs[k] - z_hi

            s_skin   = max(r_xy - (rw - t_outer),  z_cap_lo, z_cap_hi)
            s_layer1 = max(r_xy - (rw - d_layer1), z_cap_lo, z_cap_hi)
            s_mid_lo = max(r_xy - (rw - d_mid),    z_cap_lo, z_cap_hi)
            s_layer2 = max(r_xy - (rw - d_layer2), z_cap_lo, z_cap_hi)
            s_voi    = max(r_xy - (rw - d_void),   z_cap_lo, z_cap_hi)

            skin_outer = max(s_out, -s_skin)
            skin_mid   = max(s_layer1, -s_mid_lo)
            skin_inner = max(s_layer2, -s_voi)

            w = 1f0
            for c in 1:n_ch
                wblk = wall_blks[c]
                wv = wblk === nothing ? 1f0 : wblk[li, lj, lk]
                if wv < w
                    w = wv
                end
            end

            z_cut = zs[k] - z_torus
            s_torus_outer = max(sqrt((r_xy - R_major_outer)^2 + (zs[k] - z_torus)^2) - r_minor_outer, z_cut)
            s_torus_inner = max(sqrt((r_xy - r_center)^2      + (zs[k] - z_torus)^2) - r_minor_inner, z_cut)

            w_clipped = max(w, s_skin, -s_layer2)
            sv = min(skin_outer, skin_mid, skin_inner, w_clipped)
            if s_torus_outer < 0f0
                sv = min(sv, s_torus_outer)
            end
            sv = max(sv, min(-s_torus_inner, w))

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

    if !isempty(carved_manifolds)
        _apply_manifolds!(solid_grid, ch_grid, xs, ys, zs, carved_manifolds)
    end

    println("Final          : solid $(round(memory_bytes(solid_grid)/1024^2, digits=1)) MB  ch $(round(memory_bytes(ch_grid)/1024^2, digits=1)) MB  (dense=$(round(nx*ny*nz*4/1024^2, digits=1)) MB each)")

    export_mesh(solid_grid, xs, ys, zs, solid_path; formats=formats)
    export_mesh(ch_grid,    xs, ys, zs, ch_path;    formats=formats)

    return (sol=sol, solid_grid=solid_grid, ch_grid=ch_grid, xs=xs, ys=ys, zs=zs)
end
