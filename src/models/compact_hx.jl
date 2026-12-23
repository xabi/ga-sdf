# ============================================================
#  models/compact_hx.jl — Coupled TPMS Compact Heat Exchanger
# ============================================================
#
#  LEAP 71 / Noyron-inspired single-component computational model:
#    CompactHXSpec → size_compact_hx(spec) → build_compact_hx(sizing; resolution)
#
#  Architecture:
#    1. Coupled 1D thermo-hydraulic sizing (ε-NTU counter-flow + TPMS
#       Nusselt/friction correlations + nozzle velocity sizing + DFM bounds)
#       selects the minimum-volume feasible (L_cell, R_core, L_core).
#    2. Purely implicit + SparseGrid + Lattice geometry construction:
#       - Bicontinuous TPMS minimal surface (Schwartz-D or Gyroid) splitting
#         the cylindrical core into two disjoint domains:
#           ψ(p) > +τ  : Hot fluid  (axial +Z inlet → -Z outlet via conical plenums)
#           ψ(p) < -τ  : Cold fluid (radial -Z inlet → +Z outlet via annular manifolds)
#       - Smooth level-set biasing ψ(p) = s(p) + b_hot(p) - b_cold(p) seals
#         each fluid domain cleanly at the opposite manifold with guaranteed
#         minimum wall thickness ≥ wall_t_mm (zero leakage by construction).
#       - Outer pressure vessel formed by `sparse_offset` + `sparse_subtract`
#         (uniform wall thickness around core, diffusers, and ring manifolds).
#       - Structural mounting feet built with first-class `Lattice` beams.
#    3. Built-in voxel topological integrity verifier (`verify_hx_separation`):
#       runs 3D flood-fill on the actual SparseGrid to prove Hot inlet reaches
#       Hot outlet, Cold inlet reaches Cold outlet, and Hot NEVER leaks to Cold.

# ─────────────────────────────────────────────────────────────
# 1. SPECIFICATION & SIZING TYPES
# ─────────────────────────────────────────────────────────────

"""
    CompactHXSpec(; kwargs...)

Engineering specification for a two-fluid counter-flow TPMS compact heat exchanger.
"""
struct CompactHXSpec
    Q_target_W       :: Float64
    fluid_hot        :: FluidProps
    T_hot_in_K       :: Float64
    m_dot_hot_kg_s   :: Float64
    dp_max_hot_Pa    :: Float64
    fluid_cold       :: FluidProps
    T_cold_in_K      :: Float64
    m_dot_cold_kg_s  :: Float64
    dp_max_cold_Pa   :: Float64
    k_wall_W_mK      :: Float64
    tpms             :: Symbol      # :schwartz_d or :gyroid
    wall_t_mm        :: Float64     # TPMS separating wall thickness [mm]
    shell_t_mm       :: Float64     # outer pressure shell thickness [mm]
    cell_min_mm      :: Float64     # min TPMS unit cell size [mm] (DFM / powder removal)
    cell_max_mm      :: Float64     # max TPMS unit cell size [mm]
    Dh_min_mm        :: Float64     # min hydraulic diameter [mm]
    aspect_ratio     :: Float64     # L_core / (2 * R_core) target aspect ratio
    R_min_mm         :: Float64
    R_max_mm         :: Float64
    v_port_m_s       :: Float64     # target port nozzle velocity [m/s]
end

function CompactHXSpec(;
        Q_target_W       = 5_000.0,
        fluid_hot        = fluid(:water_80C),
        T_hot_in_K       = 353.15,          # 80 °C
        m_dot_hot_kg_s   = 0.12,            # ~7.2 L/min water
        dp_max_hot_Pa    = 25_000.0,        # 0.25 bar
        fluid_cold       = fluid(:water_20C),
        T_cold_in_K      = 293.15,          # 20 °C
        m_dot_cold_kg_s  = 0.12,
        dp_max_cold_Pa   = 25_000.0,
        k_wall_W_mK      = 167.0,           # AlSi10Mg / Al6061
        tpms             = :schwartz_d,
        wall_t_mm        = 1.0,
        shell_t_mm       = 2.5,
        cell_min_mm      = 8.0,
        cell_max_mm      = 20.0,
        Dh_min_mm        = 2.0,
        aspect_ratio     = 1.6,
        R_min_mm         = 14.0,
        R_max_mm         = 60.0,
        v_port_m_s       = 1.8)
    tpms ∈ (:schwartz_d, :gyroid) ||
        error("CompactHXSpec: tpms must be :schwartz_d or :gyroid (got :$tpms)")
    T_hot_in_K > T_cold_in_K ||
        error("CompactHXSpec: T_hot_in_K must exceed T_cold_in_K")
    CompactHXSpec(
        Float64(Q_target_W),
        fluid_hot,  Float64(T_hot_in_K),  Float64(m_dot_hot_kg_s),  Float64(dp_max_hot_Pa),
        fluid_cold, Float64(T_cold_in_K), Float64(m_dot_cold_kg_s), Float64(dp_max_cold_Pa),
        Float64(k_wall_W_mK), tpms,
        Float64(wall_t_mm), Float64(shell_t_mm),
        Float64(cell_min_mm), Float64(cell_max_mm), Float64(Dh_min_mm),
        Float64(aspect_ratio), Float64(R_min_mm), Float64(R_max_mm),
        Float64(v_port_m_s))
end

"""
    CompactHXSizing

Coupled thermo-hydraulic & geometric sizing produced by `size_compact_hx(spec)`.
Every geometric dimension is derived from the physics + DFM constraints.
"""
struct CompactHXSizing
    spec             :: CompactHXSpec
    feasible         :: Bool
    # Core geometry [mm]
    L_cell_mm        :: Float64
    R_core_mm        :: Float64
    L_core_mm        :: Float64     # total TPMS core length (incl. seal transitions)
    L_active_mm      :: Float64     # active counter-flow length between cold ports
    L_trans_mm       :: Float64     # axial hot seal transition length at each end
    z_cold_mm        :: Float64     # axial center of cold annular manifolds (±z_cold_mm)
    h_cold_band_mm   :: Float64     # height of each radial cold manifold window
    r_annulus_mm     :: Float64     # radial depth of cold annular collector channel
    # Ports [mm]
    r_hot_port_mm    :: Float64
    r_cold_port_mm   :: Float64
    H_cone_mm        :: Float64     # axial diffuser cone height
    L_nozzle_mm      :: Float64     # straight port nozzle extension
    # TPMS micro-geometry
    porosity_fluid   :: Float64     # volume fraction per fluid side
    a_surf_m2_m3     :: Float64     # specific heat transfer area [m²/m³]
    Dh_mm            :: Float64     # hydraulic diameter [mm]
    A_heat_m2        :: Float64     # total effective heat transfer area [m²]
    # Thermal performance
    Q_W              :: Float64
    T_hot_out_K      :: Float64
    T_cold_out_K     :: Float64
    effectiveness    :: Float64
    NTU              :: Float64
    U_W_m2K          :: Float64
    h_hot_W_m2K      :: Float64
    h_cold_W_m2K     :: Float64
    # Hydraulics
    Re_hot           :: Float64
    Re_cold          :: Float64
    v_hot_m_s        :: Float64
    v_cold_m_s       :: Float64
    dp_hot_Pa        :: Float64
    dp_cold_Pa       :: Float64
    core_vol_cm3     :: Float64
end

function Base.show(io::IO, s::CompactHXSizing)
    p = s.spec
    println(io, "CompactHXSizing ($(p.tpms), feasible=$(s.feasible))")
    @printf(io, "  Core       : R=%.1f mm  L=%.1f mm (active=%.1f mm)  cell=%.1f mm  vol=%.1f cm³\n",
            s.R_core_mm, s.L_core_mm, s.L_active_mm, s.L_cell_mm, s.core_vol_cm3)
    @printf(io, "  TPMS       : t_w=%.2f mm  Dh=%.2f mm  ε_f=%.2f  A_hx=%.4f m² (a_s=%.0f m²/m³)\n",
            p.wall_t_mm, s.Dh_mm, s.porosity_fluid, s.A_heat_m2, s.a_surf_m2_m3)
    @printf(io, "  Ports      : r_hot=%.1f mm (axial ±Z)   r_cold=%.1f mm (radial ±X @ z=±%.1f mm)\n",
            s.r_hot_port_mm, s.r_cold_port_mm, s.z_cold_mm)
    @printf(io, "  Duty       : Q=%.0f W (target=%.0f W)  ε=%.3f  NTU=%.2f  U=%.0f W/(m²·K)\n",
            s.Q_W, p.Q_target_W, s.effectiveness, s.NTU, s.U_W_m2K)
    @printf(io, "  Hot  side  : %.1f → %.1f °C  Re=%.0f  v=%.2f m/s  h=%.0f W/m²K  ΔP=%.0f / %.0f Pa\n",
            p.T_hot_in_K - 273.15, s.T_hot_out_K - 273.15, s.Re_hot, s.v_hot_m_s,
            s.h_hot_W_m2K, s.dp_hot_Pa, p.dp_max_hot_Pa)
    @printf(io, "  Cold side  : %.1f → %.1f °C  Re=%.0f  v=%.2f m/s  h=%.0f W/m²K  ΔP=%.0f / %.0f Pa\n",
            p.T_cold_in_K - 273.15, s.T_cold_out_K - 273.15, s.Re_cold, s.v_cold_m_s,
            s.h_cold_W_m2K, s.dp_cold_Pa, p.dp_max_cold_Pa)
end

# ─────────────────────────────────────────────────────────────
# 2. COUPLED 1D THERMO-HYDRAULIC SIZING
# ─────────────────────────────────────────────────────────────

# TPMS geometric constants (specific area factor C_a = a_s * L_cell,
# Nusselt enhancement factor C_nu, friction factor C_f).
function _tpms_constants(tpms::Symbol)
    if tpms === :schwartz_d
        return (C_a = 3.84, C_nu = 0.31, C_f = 1.90, grad_norm = 1.08)
    else # :gyroid
        return (C_a = 3.09, C_nu = 0.27, C_f = 1.65, grad_norm = 1.27 / 1.5)
    end
end

# The two periodic passages are symmetric. Areas are per total cell volume [m²/m³].
# `k_hot`/`k_cold` multiply the 1D core friction factor (1 = correlation; set from
# the periodic LBM by `solve_compact_hx(...; friction=:lbm)`).
struct _HXCell
    porosity::Float64
    mid::Float64
    wet::Float64
    k_hot::Float64
    k_cold::Float64
    # Local ratios of periodic to correlated heat transfer coefficients.
    h_ratio_hot::Float64
    h_ratio_cold::Float64
end
_HXCell(porosity, mid, wet) = _HXCell(porosity, mid, wet, 1.0, 1.0, 1.0, 1.0)
_with_transport(c::_HXCell, kh, kc, hh, hc) =
    _HXCell(c.porosity, c.mid, c.wet, kh, kc, hh, hc)

function _analytical_hx_cell(spec, L_cell_mm)
    a = _tpms_constants(spec.tpms).C_a / (L_cell_mm * 1e-3)
    _HXCell(0.5 * (1.0 - a * (spec.wall_t_mm * 1e-3)), a, a)
end

function _hx_htc(tc, fl, Re, Dh_m)
    Nu = max(4.5, tc.C_nu * Re^0.62 * fl.Pr^0.36)
    Nu * fl.k / Dh_m
end

function _hx_overall_U(spec, cell, h_hot, h_cold)
    # Reference U to the mid-surface. Each convective resistance uses its
    # wetted area, while conduction uses the mid-surface once.
    area_ratio = cell.mid / cell.wet
    1.0 / (area_ratio / h_hot + spec.wall_t_mm * 1e-3 / spec.k_wall_W_mK + area_ratio / h_cold)
end

# Common physics for the cylindrical design search and fixed-core comparisons.
_hx_diameter_m(cell::_HXCell) = 4.0 * cell.porosity / cell.wet

_hx_friction_1d(tc, Re) = 48.0 / Re + tc.C_f * Re^(-0.18)

function _hx_pressure_losses(tc, Re, L_path, Dh_m, ρ, v; v_header=v, k=1.0)
    f = k * _hx_friction_1d(tc, Re)
    core = darcy_pressure_drop(f, L_path, Dh_m, ρ, v)
    header = 2.5 * 0.5 * ρ * v_header^2
    (; core, header)
end

# ── Validity of the 1D core friction law against the periodic LBM study ──
# (validation/lbm/friction.md, docs/validation_hx.md). The sizer keeps its 1D law;
# this audit only reports how far that law can be trusted for a given design.
const _HX_LBM_RE_RANGE    = (35.0, 105.0)
const _HX_LBM_RATIO_RANGE = (0.025, 0.15)

function _hx_friction_check(tpms::Symbol, Re::Real, wall_ratio::Real)
    f_1d = _hx_friction_1d(_tpms_constants(tpms), Re)
    tpms === :gyroid || return (; status=:no_data, covered=false, Re, f_1d, f_lbm=missing)
    if _HX_LBM_RE_RANGE[1] <= Re <= _HX_LBM_RE_RANGE[2] &&
       _HX_LBM_RATIO_RANGE[1] <= wall_ratio <= _HX_LBM_RATIO_RANGE[2]
        return (; status=:lbm_fit, covered=true, Re, f_1d, f_lbm=gyroid_lbm_friction(Re, wall_ratio))
    end
    (; status=:out_of_range, covered=false, Re, f_1d, f_lbm=missing)
end

"""
    audit_hx_friction(s::CompactHXSizing) → NamedTuple

Compare the 1D core friction law used by the sizer with the periodic LBM study.
For each circuit (`hot`, `cold`): `status` is `:lbm_fit` (gyroid inside the fit,
`35 ≤ Re ≤ 105`, `0.025 ≤ wall_t/L_cell ≤ 0.15`), `:out_of_range` or `:no_data`
(Schwartz-D). When covered, `dp_lbm_Pa` rescales the core part of the 1D drop by
`f_lbm / f_1d` (the header loss `1.25 ρ v²` is kept) and `within_budget` compares
it to `dp_max`. Fittings, ends and print roughness remain outside both estimates.
The sizing itself is not modified.
"""
function audit_hx_friction(s::CompactHXSizing)
    p = s.spec
    ratio = p.wall_t_mm / s.L_cell_mm
    function side(fl, Re, v, dp, dp_max)
        c = _hx_friction_check(p.tpms, Re, ratio)
        header = 1.25 * fl.ρ * v^2
        dp_lbm = c.covered ? header + (dp - header) * c.f_lbm / c.f_1d : missing
        (; c..., dp_1d_Pa=dp, dp_lbm_Pa=dp_lbm, dp_max_Pa=dp_max,
           within_budget = c.covered ? dp_lbm <= dp_max : missing)
    end
    hot  = side(p.fluid_hot,  s.Re_hot,  s.v_hot_m_s,  s.dp_hot_Pa,  p.dp_max_hot_Pa)
    cold = side(p.fluid_cold, s.Re_cold, s.v_cold_m_s, s.dp_cold_Pa, p.dp_max_cold_Pa)
    (; hot, cold, wall_ratio=ratio, covered=hot.covered && cold.covered)
end

function _warn_hx_friction(s::CompactHXSizing, audit=audit_hx_friction(s))
    lines = String[]
    for (name, a) in (("hot", audit.hot), ("cold", audit.cold))
        if a.status === :lbm_fit
            push!(lines, @sprintf("%s: the 1D law underestimates the LBM core friction ×%.2f at Re=%.0f → ΔP ≈ %.0f Pa instead of %.0f Pa (budget %.0f Pa%s)",
                                  name, a.f_lbm / a.f_1d, a.Re, a.dp_lbm_Pa, a.dp_1d_Pa, a.dp_max_Pa,
                                  a.within_budget ? "" : ", EXCEEDED"))
        elseif a.status === :out_of_range
            push!(lines, @sprintf("%s: ΔP = %.0f Pa is not validated at Re=%.0f, t/L=%.3f (LBM fit covers Re %.0f–%.0f, t/L %.3f–%.2f). The periodic LBM of the 5 kW gyroid found a core ΔP about 8× the 1D value (docs/validation_hx.md)",
                                  name, a.dp_1d_Pa, a.Re, audit.wall_ratio, _HX_LBM_RE_RANGE...,
                                  _HX_LBM_RATIO_RANGE...))
        else
            push!(lines, @sprintf("%s: ΔP = %.0f Pa is not validated: no LBM friction data for %s",
                                  name, a.dp_1d_Pa, s.spec.tpms))
        end
    end
    @warn "Compact HX pressure drop from the 1D friction law\n  " * join(lines, "\n  ") *
          "\n  Size with solve_compact_hx(spec; friction=:lbm) to use the periodic LBM friction."
    audit
end

function _hx_performance(spec::CompactHXSpec, cell::_HXCell, area_m2, active_m,
                         hot_length_m, cold_length_m)
    tc = _tpms_constants(spec.tpms)
    eps_f = cell.porosity
    Dh_m = _hx_diameter_m(cell)
    A_heat_m2 = cell.mid * area_m2 * active_m

    # Fluid-side convection + pressure drop (TPMS Nu & Ergun/Darcy friction)
    function side_perf(fl::FluidProps, m_dot::Float64, L_path::Float64, k::Float64, h_ratio::Float64)
        v  = m_dot / (fl.ρ * eps_f * area_m2)
        Re = max(reynolds(fl.ρ, v, Dh_m, fl.μ), 1.0)
        h = h_ratio * _hx_htc(tc, fl, Re, Dh_m)
        losses = _hx_pressure_losses(tc, Re, L_path, Dh_m, fl.ρ, v; k)
        (v=v, Re=Re, h=h, dp=losses.core + losses.header)
    end

    hot  = side_perf(spec.fluid_hot,  spec.m_dot_hot_kg_s,  hot_length_m,  cell.k_hot, cell.h_ratio_hot)
    cold = side_perf(spec.fluid_cold, spec.m_dot_cold_kg_s, cold_length_m, cell.k_cold, cell.h_ratio_cold)

    U = _hx_overall_U(spec, cell, hot.h, cold.h)
    duty = _hx_thermal_duty(spec, U, A_heat_m2)
    (; hot, cold, A_heat_m2, U, duty...)
end

function _hx_thermal_duty(spec, U, A_heat_m2)
    C_hot  = spec.m_dot_hot_kg_s  * spec.fluid_hot.cp
    C_cold = spec.m_dot_cold_kg_s * spec.fluid_cold.cp
    C_min  = min(C_hot, C_cold)
    C_max  = max(C_hot, C_cold)
    C_r    = C_min / C_max
    NTU    = U * A_heat_m2 / C_min
    eff    = abs(1.0 - C_r) < 1e-6 ?
             NTU / (1.0 + NTU) :
             (1.0 - exp(-NTU * (1.0 - C_r))) / (1.0 - C_r * exp(-NTU * (1.0 - C_r)))

    dT_in = spec.T_hot_in_K - spec.T_cold_in_K
    Q_W   = eff * C_min * dT_in
    T_hot_out  = spec.T_hot_in_K  - Q_W / C_hot
    T_cold_out = spec.T_cold_in_K + Q_W / C_cold

    (; eff, NTU, Q_W, T_hot_out, T_cold_out)
end

# Evaluate coupled thermo-hydraulic performance for candidate (L_cell, R_core, L_core).
function _eval_hx_candidate(spec::CompactHXSpec, L_cell_mm::Float64,
                            R_core_mm::Float64, L_core_mm::Float64,
                            cell::_HXCell = _analytical_hx_cell(spec, L_cell_mm))
    R_m      = R_core_mm * 1e-3

    # Seal transition and cold manifold allocation along Z:
    #   [ -L/2 ... -L/2+L_trans ]  : bottom hot seal (Domain B pinched shut)
    #   [ -z_cold ± h_band/2 ]     : bottom cold manifold window
    #   [ -L_active/2 ... +L_active/2 ] : counter-flow core
    #   [ +z_cold ± h_band/2 ]     : top cold manifold window
    #   [ +L/2-L_trans ... +L/2 ]  : top hot seal
    L_trans_mm = max(0.75 * L_cell_mm, 5.0)
    # Port sizes from flow rates
    Q_vol_hot  = spec.m_dot_hot_kg_s  / spec.fluid_hot.ρ
    Q_vol_cold = spec.m_dot_cold_kg_s / spec.fluid_cold.ρ
    r_hot_mm   = clamp(nozzle_radius(Q_vol_hot;  v_target=spec.v_port_m_s) * 1e3, 3.0, 0.55 * R_core_mm)
    r_cold_mm  = clamp(nozzle_radius(Q_vol_cold; v_target=spec.v_port_m_s) * 1e3, 3.0, 0.45 * R_core_mm)

    h_cold_band_mm = max(2.2 * r_cold_mm, 0.75 * L_cell_mm)
    seal_gap_mm    = max(0.25 * L_cell_mm, 2.0)
    z_cold_mm      = L_core_mm / 2.0 - L_trans_mm - seal_gap_mm - h_cold_band_mm / 2.0
    L_active_mm    = max(2.0 * z_cold_mm, 0.0)
    L_active_mm < 1.5 * L_cell_mm && return nothing

    # TPMS micro-geometry
    a_s    = cell.mid
    eps_f  = cell.porosity
    (eps_f >= 0.22 && cell.wet > 0) || return nothing
    Dh_mm  = _hx_diameter_m(cell) * 1e3
    Dh_mm < spec.Dh_min_mm && return nothing

    area_m2 = π * R_m^2
    active_m = L_active_mm * 1e-3
    (; hot, cold, A_heat_m2, U, eff, NTU, Q_W, T_hot_out, T_cold_out) =
        _hx_performance(spec, cell, area_m2, active_m, L_core_mm * 1e-3, active_m + 0.5 * R_m)

    # Collector and nozzle sizing
    r_annulus_mm = max(r_cold_mm * 0.85, 3.0)
    H_cone_mm    = max(0.55 * (R_core_mm - r_hot_mm), 6.0)
    L_nozzle_mm  = max(1.6 * max(r_hot_mm, r_cold_mm), 8.0)
    vol_cm3      = (π * R_core_mm^2 * L_core_mm) * 1e-3

    feasible = (Q_W >= spec.Q_target_W) &&
               (hot.dp  <= spec.dp_max_hot_Pa) &&
               (cold.dp <= spec.dp_max_cold_Pa)

    CompactHXSizing(
        spec, feasible,
        L_cell_mm, R_core_mm, L_core_mm, L_active_mm, L_trans_mm,
        z_cold_mm, h_cold_band_mm, r_annulus_mm,
        r_hot_mm, r_cold_mm, H_cone_mm, L_nozzle_mm,
        eps_f, a_s, Dh_mm, A_heat_m2,
        Q_W, T_hot_out, T_cold_out, eff, NTU, U, hot.h, cold.h,
        hot.Re, cold.Re, hot.v, cold.v, hot.dp, cold.dp, vol_cm3)
end

"""
    size_compact_hx(spec::CompactHXSpec; verbose=true) → CompactHXSizing

Coupled thermo-hydraulic sizing solver: searches `(L_cell, R_core, L_core)` to
find the minimum-volume manufacturable TPMS core meeting `Q ≥ Q_target_W` and
both pressure-drop budgets `ΔP ≤ dp_max`. Warns how far the 1D pressure drops can
be trusted against the periodic LBM study (see `audit_hx_friction`).
"""
function size_compact_hx(spec::CompactHXSpec; verbose::Bool = true)
    sol = _search_compact_hx(spec, (L, R) -> _analytical_hx_cell(spec, L))
    sol === nothing && error("size_compact_hx: no valid geometry within [R_min, R_max] / [cell_min, cell_max]")
    verbose && println(sol)
    _warn_hx_friction(sol)
    sol
end

function _search_compact_hx(spec::CompactHXSpec, cell_at)
    best_feas = nothing
    best_any  = nothing
    best_pen  = Inf

    # Coarse-to-fine coupled search (deterministic, ~2ms in pure Julia)
    cells = range(spec.cell_min_mm, spec.cell_max_mm; length=25)
    radii = range(spec.R_min_mm, spec.R_max_mm; length=36)
    ar_mults = (0.85, 1.0, 1.2, 1.45)

    for L_cell in cells, R in radii, arm in ar_mults
        # Require at least 2.5 TPMS unit cells across diameter for good flow distribution
        2.0 * R < 2.5 * L_cell && continue
        L_core = 2.0 * R * spec.aspect_ratio * arm
        cand = _eval_hx_candidate(spec, L_cell, R, L_core, cell_at(L_cell, R))
        cand === nothing && continue

        if cand.feasible
            if best_feas === nothing || cand.core_vol_cm3 < best_feas.core_vol_cm3
                best_feas = cand
            end
        else
            # Relative constraint violation score (fallback if no feasible point exists)
            q_viol  = max(0.0, (spec.Q_target_W - cand.Q_W) / spec.Q_target_W)
            dh_viol = max(0.0, (cand.dp_hot_Pa  - spec.dp_max_hot_Pa)  / spec.dp_max_hot_Pa)
            dc_viol = max(0.0, (cand.dp_cold_Pa - spec.dp_max_cold_Pa) / spec.dp_max_cold_Pa)
            pen = 4.0 * q_viol + dh_viol + dc_viol + 1e-4 * cand.core_vol_cm3
            if pen < best_pen
                best_pen = pen
                best_any = cand
            end
        end
    end

    # Local refinement around best feasible design
    if best_feas !== nothing
        c0, r0, l0 = best_feas.L_cell_mm, best_feas.R_core_mm, best_feas.L_core_mm
        for dc in range(-1.0, 1.0; length=9),
            dr in range(-2.0, 2.0; length=9),
            dl in range(-4.0, 4.0; length=9)
            Lc = clamp(c0 + dc, spec.cell_min_mm, spec.cell_max_mm)
            Rc = clamp(r0 + dr, spec.R_min_mm, spec.R_max_mm)
            Ll = max(l0 + dl, 3.0 * Lc)
            2.0 * Rc < 2.5 * Lc && continue
            cand = _eval_hx_candidate(spec, Lc, Rc, Ll, cell_at(Lc, Rc))
            cand === nothing && continue
            if cand.feasible && cand.core_vol_cm3 < best_feas.core_vol_cm3
                best_feas = cand
            end
        end
    end

    best_feas !== nothing ? best_feas : best_any
end

# ─────────────────────────────────────────────────────────────
# 3. IMPLICIT FIELDS & SPARSEGRID GEOMETRY BUILDER
# ─────────────────────────────────────────────────────────────

@inline _smoothstep(t::Float32) = t * t * (3f0 - 2f0 * t)
@inline _dsmoothstep(t::Float32) = 6f0 * t * (1f0 - t)

"""
    CompactHXModel

Complete voxelized compact heat exchanger model returned by `build_compact_hx`.
"""
struct CompactHXModel
    sizing         :: CompactHXSizing
    resolution_mm  :: Float32
    solid          :: SparseGrid     # complete watertight printable part
    shell          :: SparseGrid     # outer pressure vessel + flanges
    tpms_core      :: SparseGrid     # internal TPMS separating sheet
    mounting       :: SparseGrid     # Lattice mounting cradle
    # Port probe points (inside each open nozzle bore, for verification / CFD BCs)
    hot_inlet_pt   :: Vec3
    hot_outlet_pt  :: Vec3
    cold_inlet_pt  :: Vec3
    cold_outlet_pt :: Vec3
end

# Helper: evaluate normalized TPMS scalar field s(p) ∈ [-1, 1]
@inline function _tpms_scalar(p::Vec3, k::Float32, is_schwartz_d::Bool)
    gx = p[1] * k; gy = p[2] * k; gz = p[3] * k
    if is_schwartz_d
        return cos(gx) * cos(gy) * cos(gz) - sin(gx) * sin(gy) * sin(gz)
    else
        return (sin(gx) * cos(gy) + sin(gy) * cos(gz) + sin(gz) * cos(gx)) / 1.5f0
    end
end

# Shared by the HX builder and the periodic cell measurements, before sealing.
function _tpms_cell_parameters(tpms::Symbol, L_cell_mm::Real, wall_t_mm::Real)
    k = Float32(2π) / Float32(L_cell_mm)
    g_base = Float32(_tpms_constants(tpms).grad_norm) * k
    tau = 0.5f0 * Float32(wall_t_mm) * g_base
    (; k, g_base, tau, is_sd = tpms === :schwartz_d)
end

# Build the biased TPMS SDF and signed field for a given sizing.
function _make_tpms_field(s::CompactHXSizing)
    p  = s.spec
    (; k, g_base, tau, is_sd) = _tpms_cell_parameters(p.tpms, s.L_cell_mm, p.wall_t_mm)
    t_w    = Float32(p.wall_t_mm)
    A_seal = 1.0f0 + 2.5f0 * tau           # guarantees |s ± A_seal| > tau everywhere

    R_core  = Float32(s.R_core_mm)
    half_L  = Float32(s.L_core_mm * 0.5)
    L_trans = Float32(s.L_trans_mm)
    z_cold  = Float32(s.z_cold_mm)
    h_band  = Float32(s.h_cold_band_mm)

    # Cold radial seal: smoothly ramps over radial strip [R_core - L_rad, R_core]
    # and axially across each cold manifold window centered at ±z_cold.
    L_rad   = Float32(max(0.55 * s.L_cell_mm, 4.5))
    h_flat  = 0.35f0 * h_band
    h_ramp  = max(0.35f0 * h_band, 2.5f0)

    # Signed biased field ψ(p) + conservative gradient bound |∇ψ|
    function psi_and_grad(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r  = sqrt(x * x + y * y)
        az = abs(z)

        # 1. Axial hot seal (ramps 0 -> +A_seal as |z| approaches half_L)
        u_ax = clamp((az - (half_L - L_trans)) / L_trans, 0f0, 1f0)
        b_hot  = A_seal * _smoothstep(u_ax)
        db_hot = (u_ax > 0f0 && u_ax < 1f0) ? A_seal * _dsmoothstep(u_ax) / L_trans : 0f0

        # 2. Radial cold seal at ±z_cold (ramps 0 -> +A_seal as r -> R_core inside window)
        u_r  = clamp((r - (R_core - L_rad)) / L_rad, 0f0, 1f0)
        sr   = _smoothstep(u_r)
        dsr  = (u_r > 0f0 && u_r < 1f0) ? _dsmoothstep(u_r) / L_rad : 0f0

        dz_c = min(abs(z - z_cold), abs(z + z_cold))
        u_zc = 1f0 - clamp((dz_c - h_flat) / h_ramp, 0f0, 1f0)
        sz   = _smoothstep(u_zc)
        dsz  = (u_zc > 0f0 && u_zc < 1f0) ? _dsmoothstep(u_zc) / h_ramp : 0f0

        b_cold  = A_seal * sr * sz
        db_cold = A_seal * sqrt((dsr * sz)^2 + (sr * dsz)^2)

        psi = _tpms_scalar(pt, k, is_sd) + b_hot - b_cold
        g_bound = g_base + db_hot + db_cold
        (psi, g_bound)
    end

    # TPMS solid sheet SDF (< 0 inside solid wall)
    function tpms_wall_sdf(pt::Vec3)
        psi, g_bound = psi_and_grad(pt)
        abs(psi) / g_bound - 0.5f0 * t_w
    end

    (tpms_wall_sdf, psi_and_grad)
end

# Smooth union helper for analytic SDF assembly
@inline function _smin(a::Float32, b::Float32, k::Float32)
    h = clamp(0.5f0 + 0.5f0 * (b - a) / k, 0f0, 1f0)
    b * (1f0 - h) + a * h - k * h * (1f0 - h)
end

"""
    build_compact_hx(sizing::CompactHXSizing; resolution=0.6f0, add_mounting=true, verbose=true)
        → CompactHXModel

Construct the complete 3D compact TPMS heat exchanger on a `SparseGrid`:
1. Evaluates the outer fluid envelope (core + conical hot diffusers + annular
   cold manifolds + 4 sized nozzles).
2. Creates a uniform-thickness outer pressure shell via `sparse_offset` + `sparse_subtract`.
3. Builds the internal biased TPMS sheet (`Schwartz-D` or `Gyroid`) fused into the shell.
4. Adds 4 pipe flanges and a `Lattice` mounting cradle.
5. Opens the 4 port bores cleanly to the exterior.
"""
function build_compact_hx(s::CompactHXSizing;
                          resolution::Real = 0.6f0,
                          add_mounting::Bool = true,
                          verbose::Bool = true)
    res     = Float32(resolution)
    p       = s.spec
    t_shell = Float32(p.shell_t_mm)
    t_wall  = Float32(p.wall_t_mm)

    if t_wall < 1.5f0 * res
        @warn "wall_t_mm=$(p.wall_t_mm) < 1.5×resolution ($res mm); TPMS sheet may alias. Consider resolution ≤ $(round(p.wall_t_mm / 2, digits=2)) mm."
    end

    R_core  = Float32(s.R_core_mm)
    half_L  = Float32(s.L_core_mm * 0.5)
    z_cold  = Float32(s.z_cold_mm)
    h_band  = Float32(s.h_cold_band_mm)
    r_ann   = Float32(s.r_annulus_mm)
    r_hot   = Float32(s.r_hot_port_mm)
    r_cold  = Float32(s.r_cold_port_mm)
    H_cone  = Float32(s.H_cone_mm)
    L_noz   = Float32(s.L_nozzle_mm)

    # Derived coordinates
    z_cone_end = half_L + H_cone
    z_hot_end  = z_cone_end + L_noz
    R_ann_out  = R_core + r_ann
    x_cold_end = R_ann_out + L_noz
    h_ring_half = min(0.32f0 * h_band, max(r_cold * 0.9f0, 2.0f0))

    # Port probe centers (inside each open nozzle near its outer mouth)
    hot_inlet_pt   = Vec3(0f0, 0f0,  z_hot_end - 2f0 * res)
    hot_outlet_pt  = Vec3(0f0, 0f0, -z_hot_end + 2f0 * res)
    cold_inlet_pt  = Vec3( x_cold_end - 2f0 * res, 0f0, -z_cold)
    cold_outlet_pt = Vec3(-x_cold_end + 2f0 * res, 0f0,  z_cold)

    # Domain bounding box with safe margin for outer shell, flanges & feet
    flange_r_hot  = r_hot  + t_shell + 4.5f0
    flange_r_cold = r_cold + t_shell + 4.5f0
    foot_y        = -(R_ann_out + t_shell + 5.0f0)

    pad = t_shell + 6f0 * res
    x_ext = max(x_cold_end + pad, R_ann_out + t_shell + pad)
    y_lo  = min(-(R_ann_out + t_shell + pad), foot_y - 4f0)
    y_hi  = max(R_ann_out + t_shell + pad, flange_r_cold + pad)
    z_ext = z_hot_end + pad
    bmin  = Vec3(-x_ext, y_lo, -z_ext)
    bmax  = Vec3( x_ext, y_hi,  z_ext)

    t0 = time()
    dom = make_grid(bmin, bmax, res; bg_value = 10f0 * res)
    verbose && println("\n=== build_compact_hx ($(p.tpms), res=$(res) mm) ===")
    verbose && println("  Domain : $(dom.dims[1])×$(dom.dims[2])×$(dom.dims[3]) voxels")

    # ── 1. Fluid envelope SDF (union of core, hot diffusers/nozzles, cold rings/nozzles)
    function fluid_env_sdf(pt::Vec3)
        x, y, z = pt[1], pt[2], pt[3]
        r = sqrt(x * x + y * y)
        az = abs(z)

        # Cylindrical core
        d_core = max(r - R_core, az - half_L)

        # Conical hot diffusers at ±Z: linearly taper R_core -> r_hot over [half_L, z_cone_end]
        tc_z = clamp((az - half_L) / H_cone, 0f0, 1f0)
        r_cone = R_core * (1f0 - tc_z) + r_hot * tc_z
        d_cone = max(r - r_cone, max(half_L - az, az - z_cone_end))

        # Axial hot nozzles (+Z inlet, -Z outlet)
        d_hot_noz = max(r - r_hot, max(z_cone_end - 2f0 - az, az - z_hot_end))

        d_env = _smin(d_core, d_cone, 2.0f0)
        d_env = _smin(d_env, d_hot_noz, 1.5f0)

        # Two annular cold collector rings around core at z = ±z_cold
        # Ring spans r ∈ [R_core - 1.5, R_ann_out], z ∈ [±z_cold - h_ring_half, ±z_cold + h_ring_half]
        dz_cold = min(abs(z - z_cold), abs(z + z_cold))
        d_ring_r = max(r - R_ann_out, (R_core - 1.5f0) - r)
        d_ring_z = dz_cold - h_ring_half
        # Rounded cross-section for annular collector (smooth pressure vessel)
        r_corner = min(0.45f0 * h_ring_half, 0.45f0 * r_ann)
        q_r = max(d_ring_r + r_corner, 0f0)
        q_z = max(d_ring_z + r_corner, 0f0)
        d_ring = min(max(d_ring_r + r_corner, d_ring_z + r_corner), 0f0) +
                 sqrt(q_r * q_r + q_z * q_z) - r_corner

        # Radial cold inlet nozzle (+X at z = -z_cold) and outlet nozzle (-X at z = +z_cold)
        d_cold_in  = _sdf_capped_cone(pt, Vec3(R_core - 1f0, 0f0, -z_cold),
                                      Vec3(x_cold_end, 0f0, -z_cold), r_cold, r_cold)
        d_cold_out = _sdf_capped_cone(pt, Vec3(-(R_core - 1f0), 0f0, z_cold),
                                      Vec3(-x_cold_end, 0f0, z_cold), r_cold, r_cold)

        d_cold_all = _smin(d_ring, min(d_cold_in, d_cold_out), 1.5f0)
        min(d_env, d_cold_all)
    end

    env_grid = voxelize_on(fluid_env_sdf, dom; verbose=false)

    # ── 2. Uniform pressure shell via PicoGK-style sparse_offset + sparse_subtract
    outer_grid = sparse_offset(env_grid, t_shell; redistance=true)
    shell_grid = sparse_subtract(outer_grid, env_grid)

    # Add 4 circular end flanges at the port faces
    flange_t = max(t_shell * 1.4f0, 3.0f0)
    function flanges_sdf(pt::Vec3)
        d1 = _sdf_capped_cone(pt, Vec3(0f0, 0f0,  z_hot_end - flange_t),
                              Vec3(0f0, 0f0,  z_hot_end), flange_r_hot, flange_r_hot)
        d2 = _sdf_capped_cone(pt, Vec3(0f0, 0f0, -z_hot_end),
                              Vec3(0f0, 0f0, -z_hot_end + flange_t), flange_r_hot, flange_r_hot)
        d3 = _sdf_capped_cone(pt, Vec3( x_cold_end - flange_t, 0f0, -z_cold),
                              Vec3( x_cold_end, 0f0, -z_cold), flange_r_cold, flange_r_cold)
        d4 = _sdf_capped_cone(pt, Vec3(-x_cold_end, 0f0, z_cold),
                              Vec3(-x_cold_end + flange_t, 0f0, z_cold), flange_r_cold, flange_r_cold)
        min(min(d1, d2), min(d3, d4))
    end
    flange_grid = voxelize_on(flanges_sdf, dom; verbose=false)
    sparse_union!(shell_grid, flange_grid)

    # Punch open the 4 port bores slightly past the outer flange faces
    overshoot = t_shell + 4f0 * res
    function port_bores_sdf(pt::Vec3)
        b1 = _sdf_capped_cone(pt, Vec3(0f0, 0f0,  z_cone_end - 1f0),
                              Vec3(0f0, 0f0,  z_hot_end + overshoot), r_hot, r_hot)
        b2 = _sdf_capped_cone(pt, Vec3(0f0, 0f0, -z_hot_end - overshoot),
                              Vec3(0f0, 0f0, -z_cone_end + 1f0), r_hot, r_hot)
        b3 = _sdf_capped_cone(pt, Vec3( R_core, 0f0, -z_cold),
                              Vec3( x_cold_end + overshoot, 0f0, -z_cold), r_cold, r_cold)
        b4 = _sdf_capped_cone(pt, Vec3(-x_cold_end - overshoot, 0f0, z_cold),
                              Vec3(-R_core, 0f0, z_cold), r_cold, r_cold)
        min(min(b1, b2), min(b3, b4))
    end
    bores_grid = voxelize_on(port_bores_sdf, dom; verbose=false)
    sparse_subtract!(shell_grid, bores_grid)
    verbose && println("  Shell  : $shell_grid")

    # ── 3. Internal biased TPMS separating sheet (clipped cleanly to core + shell fusion)
    tpms_wall_sdf, _ = _make_tpms_field(s)
    # Clip radially to R_core + 0.5*t_shell (fuses into shell wall) EXCEPT in the cold
    # annular windows where we clip at R_core (so cold fluid opens into the ring).
    # Clip axially to half_L (fuses at cone junction; hot fluid opens cleanly into cones).
    function clipped_tpms_sdf(pt::Vec3)
        r  = sqrt(pt[1]^2 + pt[2]^2)
        az = abs(pt[3])
        d_clip = max(r - (R_core + 0.45f0 * t_shell), az - (half_L + 0.25f0 * t_shell))
        max(tpms_wall_sdf(pt), d_clip)
    end
    tpms_grid = voxelize_on(clipped_tpms_sdf, dom; verbose=false)
    verbose && println("  TPMS   : $tpms_grid")

    # ── 4. Structural mounting cradle via first-class Lattice primitive
    mount_grid = empty_like(dom; bg_value = 10f0 * res)
    if add_mounting
        lat = Lattice()
        r_attach = R_core + 0.6f0 * t_shell
        z_foot   = 0.55f0 * z_cold
        x_foot   = 0.85f0 * R_core
        r_strut  = max(1.8f0, 0.8f0 * t_shell)
        r_pad    = max(3.5f0, 1.4f0 * t_shell)

        for sz in (-1f0, 1f0)
            zf = sz * z_foot
            # Two lower attachment points on the shell cylinder
            p_shell_l = Vec3(-0.6f0 * r_attach, -0.8f0 * r_attach, zf)
            p_shell_r = Vec3( 0.6f0 * r_attach, -0.8f0 * r_attach, zf)
            # Two base foot nodes resting on plane y = foot_y
            p_foot_l  = Vec3(-x_foot, foot_y, zf)
            p_foot_r  = Vec3( x_foot, foot_y, zf)

            add_beam!(lat, p_shell_l, p_foot_l, r_strut, r_strut * 1.15f0)
            add_beam!(lat, p_shell_r, p_foot_r, r_strut, r_strut * 1.15f0)
            add_beam!(lat, p_foot_l,  p_foot_r, r_strut * 0.9f0, r_strut * 0.9f0)
            # Cross-bracing strut
            add_beam!(lat, p_shell_l, p_foot_r, r_strut * 0.75f0, r_strut * 0.75f0)
            add_beam!(lat, p_shell_r, p_foot_l, r_strut * 0.75f0, r_strut * 0.75f0)
            add_sphere!(lat, p_foot_l, r_pad)
            add_sphere!(lat, p_foot_r, r_pad)
        end
        # Longitudinal rails connecting front and rear feet
        add_beam!(lat, Vec3(-x_foot, foot_y, -z_foot), Vec3(-x_foot, foot_y, z_foot),
                  r_strut, r_strut)
        add_beam!(lat, Vec3( x_foot, foot_y, -z_foot), Vec3( x_foot, foot_y, z_foot),
                  r_strut, r_strut)

        rasterize_lattice!(mount_grid, lat)
        # Keep mounting strictly outside the fluid envelope (never pokes into channels!)
        sparse_subtract!(mount_grid, env_grid)
        # Flatten bottom of mounting feet cleanly at y = foot_y
        flat_cut = voxelize_on(pt -> pt[2] - foot_y, dom; verbose=false)
        sparse_subtract!(mount_grid, flat_cut)
        verbose && println("  Mount  : $mount_grid ($(length(lat.beams)) beams, $(length(lat.spheres)) pads)")
    end

    # ── 5. Final watertight assembly
    solid_grid = sparse_union(shell_grid, tpms_grid)
    if add_mounting
        sparse_union!(solid_grid, mount_grid)
    end
    # Ensure all 4 ports stay completely unobstructed
    sparse_subtract!(solid_grid, bores_grid)
    sparse_compact!(solid_grid; min_abs = 2.5f0 * res)

    if verbose
        vol_cm3 = sparse_volume_mm3(solid_grid) * 1e-3
        @printf("  Solid  : %s\n", string(solid_grid))
        @printf("  Mass   : %.1f cm³ (Al ≈ %.0f g, SS316L ≈ %.0f g)  built in %.2fs\n",
                vol_cm3, vol_cm3 * 2.7, vol_cm3 * 8.0, time() - t0)
    end

    CompactHXModel(
        s, res, solid_grid, shell_grid, tpms_grid, mount_grid,
        hot_inlet_pt, hot_outlet_pt, cold_inlet_pt, cold_outlet_pt)
end

# ─────────────────────────────────────────────────────────────
# 4. TOPOLOGICAL ZERO-LEAK VERIFICATION (3D VOXEL FLOOD-FILL)
# ─────────────────────────────────────────────────────────────

function _world_to_idx(g::SparseGrid, pt::Vec3)
    nx, ny, nz = g.dims
    i = clamp(round(Int, (pt[1] - g.xs[1]) / voxel_size(g)) + 1, 1, nx)
    j = clamp(round(Int, (pt[2] - g.ys[1]) / voxel_size(g)) + 1, 1, ny)
    k = clamp(round(Int, (pt[3] - g.zs[1]) / voxel_size(g)) + 1, 1, nz)
    (i, j, k)
end

"""
    verify_hx_separation(model::CompactHXModel; verbose=true) → NamedTuple

Run a 6-connected 3D BFS flood-fill through the void (`solid >= 0`) of the
actual voxelized `CompactHXModel.solid` bounded inside the outer housing
envelope (excluding exterior air).

Verifies all three topological invariants of a real two-fluid heat exchanger:
1. `hot_connected`  : Hot inlet reaches Hot outlet through the TPMS core.
2. `cold_connected` : Cold inlet reaches Cold outlet through the TPMS core.
3. `leak_free`      : Hot domain and Cold domain are strictly disjoint (zero leak).
"""
function verify_hx_separation(model::CompactHXModel; verbose::Bool = true)
    g = model.solid
    s = model.sizing
    nx, ny, nz = g.dims

    # Restrict flood-fill to the interior bounding region (stop at the 4 port mouth planes
    # so the flood-fill cannot wrap around through exterior ambient air!)
    half_L    = Float32(s.L_core_mm * 0.5)
    z_hot_cap = half_L + Float32(s.H_cone_mm + s.L_nozzle_mm) - 1.5f0 * model.resolution_mm
    x_cld_cap = Float32(s.R_core_mm + s.r_annulus_mm + s.L_nozzle_mm) - 1.5f0 * model.resolution_mm

    in_interior(i, j, k) = (abs(g.zs[k]) <= z_hot_cap) && (abs(g.xs[i]) <= x_cld_cap)

    hi_idx = _world_to_idx(g, model.hot_inlet_pt)
    ho_idx = _world_to_idx(g, model.hot_outlet_pt)
    ci_idx = _world_to_idx(g, model.cold_inlet_pt)
    co_idx = _world_to_idx(g, model.cold_outlet_pt)

    function bfs_from(start_idx::NTuple{3,Int})
        visited = falses(nx, ny, nz)
        g[start_idx...] < 0f0 && return (visited, 0)
        queue = NTuple{3,Int}[start_idx]
        visited[start_idx...] = true
        head = 1
        while head <= length(queue)
            i, j, k = queue[head]; head += 1
            for (di, dj, dk) in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
                ii, jj, kk = i + di, j + dj, k + dk
                (1 <= ii <= nx && 1 <= jj <= ny && 1 <= kk <= nz) || continue
                @inbounds visited[ii, jj, kk] && continue
                in_interior(ii, jj, kk) || continue
                g[ii, jj, kk] >= 0f0 || continue
                @inbounds visited[ii, jj, kk] = true
                push!(queue, (ii, jj, kk))
            end
        end
        (visited, length(queue))
    end

    vis_hot,  n_hot  = bfs_from(hi_idx)
    vis_cold, n_cold = bfs_from(ci_idx)

    hot_connected  = vis_hot[ho_idx...]
    cold_connected = vis_cold[co_idx...]
    leak_hot_to_cold = vis_hot[ci_idx...] || vis_hot[co_idx...]
    leak_cold_to_hot = vis_cold[hi_idx...] || vis_cold[ho_idx...]
    leak_free = !leak_hot_to_cold && !leak_cold_to_hot

    if verbose
        println("\n=== Topological Verification (3D flood-fill) ===")
        println("  Hot  inlet → outlet : $(hot_connected  ? "PASS" : "FAIL")  ($(n_hot) voxels)")
        println("  Cold inlet → outlet : $(cold_connected ? "PASS" : "FAIL")  ($(n_cold) voxels)")
        println("  Hot ↔ Cold isolated : $(leak_free      ? "PASS (zero leak)" : "FAIL (LEAK DETECTED)")")
    end

    (hot_connected  = hot_connected,
     cold_connected = cold_connected,
     leak_free      = leak_free,
     hot_voxels     = n_hot,
     cold_voxels    = n_cold)
end

# ─────────────────────────────────────────────────────────────
# 5. EXPORT HELPER (FULL PART + SECTION CUTAWAY)
# ─────────────────────────────────────────────────────────────

"""
    export_compact_hx(model::CompactHXModel; prefix="compact_hx", output_dir="output",
                      formats=(:vtk, :stl), cutaway=true)

Export the watertight heat exchanger (`<prefix>.vtu/.stl`) and optionally a
Y < 0 longitudinal cutaway (`<prefix>_cutaway.vtu/.stl`) for ParaView inspection
of internal TPMS walls and manifold transitions.
"""
function export_compact_hx(model::CompactHXModel;
                           prefix::String = "compact_hx",
                           output_dir::String = "output",
                           formats = (:vtk, :stl),
                           cutaway::Bool = true)
    mkpath(output_dir)
    base = joinpath(output_dir, prefix)
    stats_full = export_mesh(model.solid, base; formats=formats)

    stats_cut = nothing
    if cutaway
        cut_mask = voxelize_on(pt -> pt[2], model.solid; verbose=false)  # y < 0 removed
        cut_grid = sparse_subtract(model.solid, cut_mask)
        stats_cut = export_mesh(cut_grid, base * "_cutaway"; formats=formats)
    end
    (full = stats_full, cutaway = stats_cut)
end
