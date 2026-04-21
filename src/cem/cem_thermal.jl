# ============================================================
#  cem_thermal.jl — ThermalProblem : optimisation JuMP/Ipopt
#
#  Étant donné une ChamberSolution (géométrie canal fixée),
#  optimise (n_channels, spiral_turns) pour satisfaire
#  T_wall ≤ T_wall_max sous contrainte dp ≤ dp_max,
#  en minimisant T_wall (ou dp selon l'objectif choisi).
#
#  Modèle NLP :
#    Variables    : n ∈ [n_cov, n_geom]  (continu, arrondi après)
#                   st ∈ [st_min, st_max]
#    Contraintes  : T_wall(n,st) ≤ T_wall_max
#                   dp(n,st)     ≤ dp_max_Pa
#    Objectif     : min T_wall(n,st)  ou  min dp(n,st)
#
#  Physique (Dittus-Boelter + Dean/Seban-McLaughlin) :
#    v(n)       = Q / (n × A_ch)
#    Re(n)      = ρ v D_h / μ
#    h0(n)      = 0.023 Re^0.8 Pr^0.4 k / D_h       (Dittus-Boelter)
#    R_hx(st)   = (R_c² + (L/2π·st)²) / R_c          (rayon courbure hélice)
#    κ(st)      = D_h / (2 R_hx)
#    h_cool     = h0 × (1 + 3.5 κ)                   (Seban-McLaughlin)
#    dp         = f·(1+3.5√κ) × L_hx/D_h × ρv²/2    (Darcy + friction coil)
#    T_wall_hot = T_aw − q_flux/h_g
#    q_flux     = (T_aw − T_cool) / (1/h_g + t_w/λ_w + 1/h_cool)
# ============================================================

using JuMP
import Ipopt

# ─────────────────────────────────────────────────────────────
# TYPES
# ─────────────────────────────────────────────────────────────

"""
    ThermalProblem(source; kwargs...)

Optimise (n_channels, spiral_turns) pour une `ChamberSolution` existante
afin de satisfaire T_wall ≤ T_wall_max sous contrainte dp ≤ dp_max.

Paramètres :
- `T_wall_max_K`  : 0 → hérite de source.problem.T_wall_max_K
- `dp_max_Pa`     : budget pression canal [Pa]
- `st_max`        : plafond spiral_turns (défaut 1.0)
- `st_min`        : plancher spiral_turns (défaut 1e-3)
- `λ_wall_W_mK`   : conductivité thermique paroi [W/(m·K)] (défaut Inconel 718 ≈ 11)
- `objective`     : :min_T_wall (défaut) ou :min_dp
"""
struct ThermalProblem <: CEMProblem
    source       :: CoolingSolution
    T_wall_max_K :: Float64
    dp_max_Pa    :: Float64
    st_min       :: Float64
    st_max       :: Float64
    λ_wall_W_mK  :: Float64
    objective    :: Symbol
end

function ThermalProblem(source::CoolingSolution;
                        T_wall_max_K = 0.0,
                        dp_max_Pa    = 50_000.0,
                        st_min       = 1e-3,
                        st_max       = 1.0,
                        λ_wall_W_mK  = 11.0,
                        objective    = :min_T_wall)
    objective ∈ (:min_T_wall, :min_dp) ||
        error("ThermalProblem: objective must be :min_T_wall or :min_dp")
    ThermalProblem(source,
                   Float64(T_wall_max_K), Float64(dp_max_Pa),
                   Float64(st_min), Float64(st_max),
                   Float64(λ_wall_W_mK), objective)
end

struct ThermalSolution <: CEMSolution
    problem      :: ThermalProblem
    n_channels   :: Int
    spiral_turns :: Float64
    T_wall_K     :: Float64
    h_cool_W_m2K :: Float64
    dp_Pa        :: Float64
    converged    :: Bool
    status       :: String
end

geometry_sdf(s::ThermalSolution) = geometry_sdf(s.problem.source)
bbox(s::ThermalSolution)         = bbox(s.problem.source)
physics(s::ThermalSolution)      = (n_channels   = s.n_channels,
                                    spiral_turns  = s.spiral_turns,
                                    T_wall_K      = s.T_wall_K,
                                    h_cool_W_m2K  = s.h_cool_W_m2K,
                                    dp_Pa         = s.dp_Pa,
                                    converged     = s.converged)

# ─────────────────────────────────────────────────────────────
# SOLVE
# ─────────────────────────────────────────────────────────────

"""
    solve(::ThermalProblem; verbose=true) → ThermalSolution

NLP JuMP/Ipopt sur (n, spiral_turns) pour minimiser T_wall
sous contraintes dp ≤ dp_max et T_wall ≤ T_wall_max.
"""
function solve(prob::ThermalProblem; verbose=true)
    src  = prob.source
    p    = src.problem   # ChamberCoolingProblem
    p    isa ChamberCoolingProblem ||
        error("ThermalProblem: source must be a CoolingSolution from ChamberCoolingProblem")
    ch_prob = p.chamber.problem   # ChamberProblem

    # ── Paramètres fixes ──────────────────────────────────────────────────────
    comb    = p.combustion
    params  = size_aerospike(ch_prob.F_N, ch_prob.p_c_Pa; cowl_factor=ch_prob.cowl_factor)
    D_t_m   = 2.0 * Float64(params.R_t_eq) / 1000.0
    h_g, T_aw = bartz_htc(ch_prob.p_c_Pa, D_t_m, comb.c_star,
        comb.mu_g, comb.cp_g, comb.Pr_g, comb.T_c_K, comb.gamma)

    T_cool  = p.T_cool_in_K
    T_w_max = prob.T_wall_max_K > 0.0 ? prob.T_wall_max_K : p.T_wall_max_K
    dp_max  = prob.dp_max_Pa

    R_c_m = Float64(params.R_c) / 1000.0
    L_m   = (Float64(params.L_c) + Float64(params.L_conv)) * 1e-3

    fl       = p.fluid
    ρ, μ, kf, Pr = fl.ρ, fl.μ, fl.k, fl.Pr

    wall_t_mm = Float64(physics(p.chamber).wall_t_mm)
    AR   = p.channel_aspect_ratio
    b_ch = wall_t_mm / 2.0e3       # radial depth [m]
    a_ch = AR > 1.0 ? AR * b_ch : 2.0 * b_ch
    A_ch = AR > 1.0 ? a_ch * b_ch : π * b_ch^2
    D_h  = AR > 1.0 ? 2.0 * a_ch * b_ch / (a_ch + b_ch) : 2.0 * b_ch
    t_w  = wall_t_mm / 1000.0
    λ_w  = prob.λ_wall_W_mK
    Q    = max(p.Q_flow_m3s, 1e-8)

    # n fixé depuis le CoolingSolution — ThermalProblem optimise uniquement st
    n_fixed  = Float64(src.n_channels)
    st_start = prob.st_min

    # Vitesse et Re fixés (n constant)
    v_ch = Q / (n_fixed * A_ch)
    Re   = ρ * v_ch * D_h / μ
    f_bl = 0.316 * Re^(-0.25)
    h0   = 0.023 * Re^0.8 * Pr^0.4 * kf / D_h   # Dittus-Boelter (pas de singuarité Re=1000)

    # ── Kernels physiques en st seul (ForwardDiff-compatibles) ───────────────
    _h_cool = st -> begin
        b_hx = L_m / (2π * st)
        R_hx = (R_c_m^2 + b_hx^2) / R_c_m
        κ    = D_h / (2 * R_hx)
        h0 * (1.0 + 3.5 * κ)
    end

    _T_wall = st -> begin
        h_c = _h_cool(st)
        U   = 1.0 / (1.0/h_g + t_w/λ_w + 1.0/h_c)
        q   = U * (T_aw - T_cool)
        T_aw - q / h_g
    end

    _dp = st -> begin
        b_hx  = L_m / (2π * st)
        R_hx  = (R_c_m^2 + b_hx^2) / R_c_m
        κ     = D_h / (2 * R_hx)
        f_c   = f_bl * (1.0 + 3.5 * sqrt(κ))
        L_hx  = sqrt(L_m^2 + (st * 2π * R_c_m)^2)
        f_c * (L_hx / D_h) * ρ * v_ch^2 / 2.0
    end

    # ── Évaluation au point initial ───────────────────────────────────────────
    Tw0 = _T_wall(st_start)
    dp0 = _dp(st_start)

    # ── Modèle JuMP (NLP 1D sur st) ──────────────────────────────────────────
    model = Model(Ipopt.Optimizer)
    verbose || set_silent(model)

    @variable(model, prob.st_min <= st <= prob.st_max, start = st_start)

    @operator(model, op_T_wall, 1, _T_wall)
    @operator(model, op_dp,     1, _dp)

    # Contrainte thermique toujours présente (détecte l'infaisabilité)
    @constraint(model, op_T_wall(st) <= T_w_max)
    @constraint(model, op_dp(st) <= dp_max)

    if prob.objective === :min_T_wall
        @objective(model, Min, op_T_wall(st))
    else  # :min_dp
        @objective(model, Min, op_dp(st))
    end

    optimize!(model)

    # ── Extraction résultat ───────────────────────────────────────────────────
    stat  = termination_status(model)
    conv  = stat ∈ (JuMP.MOI.LOCALLY_SOLVED, JuMP.MOI.OPTIMAL, JuMP.MOI.ALMOST_LOCALLY_SOLVED) &&
            has_values(model)

    st_opt = conv ? clamp(value(st), prob.st_min, prob.st_max) : st_start
    Tw     = _T_wall(st_opt)
    hc     = _h_cool(st_opt)
    dp_val = _dp(st_opt)

    if verbose
        @printf("ThermalProblem — n=%d (fixé)  %s\n", phys.n_channels, stat)
        @printf("  st=%.4f → %.4f  T_wall=%.0fK → %.0fK (max=%.0fK)\n",
                st_start, st_opt, Tw0, Tw, T_w_max)
        @printf("  dp=%.0fPa (max=%.0fPa)  h_cool=%.0f W/m²K\n", dp_val, dp_max, hc)
        conv || @warn "ThermalProblem: infaisable avec st ∈ [$(prob.st_min), $(prob.st_max)]"
    end

    ThermalSolution(prob, phys.n_channels, st_opt, Tw, hc, dp_val, conv, string(stat))
end

function Base.show(io::IO, s::ThermalSolution)
    @printf(io, "ThermalSolution  n=%d  st=%.3f  T_wall=%.0fK  dp=%.0fPa  %s",
            s.n_channels, s.spiral_turns, s.T_wall_K, s.dp_Pa,
            s.converged ? "✓" : "⚠ non-convergé")
end
