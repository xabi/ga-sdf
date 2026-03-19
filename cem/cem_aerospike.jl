# ============================================================
#  cem_aerospike.jl — CEM Aerospike Rocket Engine
#
#  Computational Engineering Model: functional requirements
#  (thrust, chamber pressure, propellants) → geometry → STL.
#
#  Usage:
#    include("cem_aerospike.jl")
#    render_aerospike(10_000, 5e6)   # 10 kN, 50 bar
#
#  Standalone file — does not depend on ga-sdf-3d.jl.
#
#  Dependencies:
#    pkg> add LinearAlgebra StaticArrays Meshing GeometryBasics FileIO MeshIO
#    pkg> add CUDA    # optional
#    pkg> add Metal   # optional
# ============================================================

include(joinpath(@__DIR__, "..", "src", "voxelizer.jl"))    # → ga_sdf.jl + gpu_backend.jl

using Meshing
using GeometryBasics
using FileIO
using MeshIO
using Printf

# ─────────────────────────────────────────────────────────────
# 1. PHYSICS → PARAMETERS
# ─────────────────────────────────────────────────────────────

const R_univ = 8.314472   # J/(mol·K)  universal gas constant
const g0     = 9.80665    # m/s²       standard gravity

"""
    prandtl_meyer(M, γ) → ν [rad]

Prandtl-Meyer expansion function: turning angle from M=1 to M.
"""
function prandtl_meyer(M::Float64, γ::Float64)
    r = sqrt((γ+1)/(γ-1))
    r * atan(sqrt((γ-1)/(γ+1) * (M^2 - 1))) - atan(sqrt(M^2 - 1))
end

"""
    mach_from_area_ratio(AR, γ) → M (supersonic)

Solve A/A* = AR for M > 1 via Newton iteration.
"""
function mach_from_area_ratio(AR::Float64, γ::Float64)
    # A/A* = (1/M)*((2/(γ+1))*(1+(γ-1)/2*M²))^((γ+1)/(2(γ-1)))
    area_star_ratio(M) = begin
        ex = (γ+1)/(2*(γ-1))
        (1/M) * ((2/(γ+1)) * (1 + (γ-1)/2 * M^2))^ex
    end
    M = 3.0   # initial guess (supersonic)
    for _ in 1:50
        f  = area_star_ratio(M) - AR
        dM = 1e-6
        df = (area_star_ratio(M+dM) - area_star_ratio(M-dM)) / (2dM)
        M -= f / df
        M  = max(M, 1.001)
        abs(f) < 1e-10 && break
    end
    M
end

"""
    gamma_function(γ) → Γ

Vandenkerckhove function Γ = √γ·(2/(γ+1))^((γ+1)/(2(γ-1))).
Used in mass flow and thrust coefficient formulas.
"""
gamma_function(γ::Float64) = sqrt(γ) * (2/(γ+1))^((γ+1)/(2*(γ-1)))

"""
    mach_from_pm(ν, γ) → M > 1

Inverse Prandtl-Meyer: find supersonic M such that prandtl_meyer(M, γ) = ν.
Uses Newton iteration with analytic derivative dν/dM = √(M²−1) / (M·(1+(γ−1)/2·M²)).
"""
function mach_from_pm(ν::Float64, γ::Float64)
    ν < 1e-12 && return 1.0001
    M = 1.0 + 1.2*ν   # linear initial guess
    for _ in 1:60
        f  = prandtl_meyer(M, γ) - ν
        dν = sqrt(M^2 - 1) / (M * (1 + (γ-1)/2 * M^2))
        M -= f / dν
        M  = max(M, 1.0001)
        abs(f) < 1e-12 && break
    end
    M
end

"""
    size_aerospike(F_N, p_c; kwargs...) → NamedTuple

Derive aerospike engine geometry from functional requirements.

**Inputs:**
- `F_N`             : thrust [N]
- `p_c`             : chamber pressure [Pa]

**Keyword options:**
- `gamma`           : specific heat ratio (default 1.22 — LOX/RP-1)
- `T_c`             : chamber temperature [K] (default 3500)
- `M_mol`           : propellant molar mass [kg/mol] (default 0.022)
- `expansion_ratio` : A_exit/A_throat (default 25)
- `truncation`      : fraction of ideal spike length kept (default 0.40)
- `wall_t`          : wall thickness [mm] (default 2.0)
- `L_star`          : characteristic chamber length [m] (default 1.2)
- `contraction_ratio`: A_chamber/A_throat (default 5.0)

**Returns** a NamedTuple with mm-scale geometry fields plus physics summary.
"""
function size_aerospike(F_N::Float64, p_c::Float64;
                        gamma            = 1.22,
                        T_c              = 3500.0,
                        M_mol            = 0.022,
                        expansion_ratio  = 25.0,
                        truncation       = 0.40,
                        wall_t           = 2.0,
                        L_star           = 1.2,
                        contraction_ratio = 5.0)

    γ   = Float64(gamma)
    Γ   = gamma_function(γ)

    # Exit Mach number and pressure ratio
    M_e   = mach_from_area_ratio(Float64(expansion_ratio), γ)
    p_e_ratio = (1 + (γ-1)/2 * M_e^2)^(-γ/(γ-1))  # p_e / p_c
    p_e   = p_e_ratio * p_c

    # Thrust coefficient (vacuum, p_a = 0)
    C_F = Γ * sqrt(2γ/(γ-1) * (1 - p_e_ratio^((γ-1)/γ))) +
          p_e_ratio * Float64(expansion_ratio)

    # Throat area and radius (equivalent circular)
    A_t    = F_N / (p_c * C_F)   # m²
    R_t_eq = sqrt(A_t / π) * 1e3  # mm

    # Isp (vacuum)
    R_gas = R_univ / Float64(M_mol)
    c_star = sqrt(R_gas * Float64(T_c)) / Γ
    Isp   = C_F * c_star / g0

    # Annular throat geometry (cowl factor: R_cowl = 1.5 × R_t_eq)
    annular_factor = 1.5
    R_cowl_t  = R_t_eq * annular_factor                 # mm — cowl at throat
    R_spike_t = sqrt(R_cowl_t^2 - R_t_eq^2)            # mm — spike at throat

    # Chamber
    R_c  = sqrt(A_t * Float64(contraction_ratio) / π) * 1e3  # mm
    L_c  = Float64(L_star) * A_t / (π * (R_c * 1e-3)^2) * 1e3  # mm

    # Wall angle at throat (Rao approximation)
    ν_e        = prandtl_meyer(M_e, γ)
    θ_throat   = clamp(ν_e * 0.45, π/12, 2π/9)   # radians, 15°→40°

    # ── Angelino ideal spike sizing ──────────────────────────────
    # Expansion on the spike covers ν ∈ [0, ν_max] where ν_max = min(θ_throat, ν_e).
    # Beyond ν_max the flow would turn outward — the atmosphere continues the expansion.
    ν_max          = min(θ_throat, ν_e)
    M_exit_spike   = mach_from_pm(ν_max, γ)
    ρ_ref          = R_cowl_t - R_spike_t   # radial gap at throat [mm]

    # M_star: the characteristic is purely radial (φ = π/2)
    # φ(M) ≡ (θ_throat − ν(M)) + arcsin(1/M) = π/2  →  bisection
    M_star = let
        f(M) = (θ_throat - prandtl_meyer(M, γ)) + asin(1/M) - π/2
        M_lo, M_hi = 1.0001, M_exit_spike
        for _ in 1:60
            Mm = (M_lo + M_hi) / 2
            f(Mm) > 0 ? (M_lo = Mm) : (M_hi = Mm)
        end
        (M_lo + M_hi) / 2
    end

    # Compute Angelino points via MOC (C+ from cowl ∩ C- from prev spike point)
    # At each step: s = (−z_prev·sin(α) + (R_cowl−r_prev)·cos(α)) / sin(φ+α)
    # where φ = (θ_throat−ν_next)+μ_next  (C+ direction),
    #       α = (θ_throat−ν_prev)−μ_prev  (C- direction from spike surface)
    _ang_N   = 200   # fine grid for accurate L_ideal / R_spike_exit
    _ang_Ms  = range(M_star, M_exit_spike; length=_ang_N+1)
    _ang_z   = [0.0]
    _ang_r   = [R_spike_t]
    _ν_prev  = prandtl_meyer(M_star, γ)
    _M_prev  = M_star
    for _M in _ang_Ms[2:end]
        _ν  = prandtl_meyer(_M, γ);      _μ  = asin(1/_M)
        _φ  = (θ_throat - _ν)  + _μ
        _μp = asin(1/_M_prev)
        _α  = (θ_throat - _ν_prev) - _μp
        _zp = _ang_z[end];  _rp = _ang_r[end]
        _den = sin(_φ + _α)
        abs(_den) < 1e-8 && break
        _s = (-_zp * sin(_α) + (R_cowl_t - _rp) * cos(_α)) / _den
        _zn = -_s * cos(_φ);  _rn = R_cowl_t - _s * sin(_φ)
        (_s ≤ 0.0 || _zn > _zp || _rn ≥ _rp) && break
        push!(_ang_z, _zn);  push!(_ang_r, max(_rn, 0.1))
        _ν_prev = _ν;  _M_prev = _M
    end
    L_spike_ideal = -_ang_z[end]
    L_spike       = Float64(truncation) * L_spike_ideal

    # R_spike_exit: linear interpolation at z = −L_spike
    _idx = findlast(z -> z >= -L_spike, _ang_z)
    _idx = isnothing(_idx) ? length(_ang_z)-1 : min(_idx, length(_ang_z)-1)
    _dz  = _ang_z[_idx+1] - _ang_z[_idx]
    _s   = abs(_dz) > 1e-9 ? (-L_spike - _ang_z[_idx]) / _dz : 0.0
    R_spike_exit = _ang_r[_idx] + _s * (_ang_r[_idx+1] - _ang_r[_idx])

    # Convergent cowl length (45° half-angle)
    L_conv = (R_c - R_cowl_t) / tan(π/4)   # mm

    wt_mm = Float64(wall_t)

    (# ── Geometry (Float32, mm) ──────────────────────────
     R_t_eq        = Float32(R_t_eq),
     R_cowl_t      = Float32(R_cowl_t),
     R_spike_t     = Float32(R_spike_t),
     R_spike_exit  = Float32(max(R_spike_exit, 0.1)),
     R_c           = Float32(R_c),
     L_c           = Float32(L_c),
     L_conv        = Float32(max(L_conv, 2.0)),
     L_spike       = Float32(L_spike),
     θ_throat      = Float32(θ_throat),
     wall_t        = Float32(wt_mm),
     # ── Angelino precomputed (reused in _angelino_spike_pts) ──
     M_star        = M_star,
     M_exit_spike  = M_exit_spike,
     # ── Physics summary ──────────────────────────────────
     F_N           = F_N,
     p_c           = p_c,
     gamma         = γ,
     M_e           = M_e,
     p_e           = p_e,
     C_F           = C_F,
     Isp           = Isp,
     A_t           = A_t,
     expansion_ratio = Float64(expansion_ratio),
     truncation    = Float64(truncation))
end

# ─────────────────────────────────────────────────────────────
# 2. SDF ASSEMBLY
# ─────────────────────────────────────────────────────────────

"""Translate p to `z0` on the Z axis."""
@inline _at_z(p::Vec3, z0::Float32) = Vec3(p[1], p[2], p[3] - z0)

"""
    _profile_sdf_2d(r_c, z, zs, rs) → Float32

True 2D signed distance from (r_c, z) to the solid-of-revolution profile polyline.
`zs` must be in **ascending** order.

Sign: negative inside (r_c ≤ profile radius at z), positive outside.
Unlike the radial-only approximation `r_c - interp(z)`, this is accurate for
steep tapers and near end caps.
"""
@inline function _profile_sdf_2d(r_c::Float32, z::Float32,
                                  zs::Vector{Float32}, rs::Vector{Float32})::Float32
    n      = length(zs)
    d2_min = Inf32
    for i in 1:n-1
        az, ar = zs[i],   rs[i]
        bz, br = zs[i+1], rs[i+1]
        dz = bz - az;  dr = br - ar
        len2 = dz*dz + dr*dr
        if len2 < 1f-12
            d2 = (z-az)^2 + (r_c-ar)^2
        else
            t  = clamp(((z-az)*dz + (r_c-ar)*dr) / len2, 0f0, 1f0)
            d2 = (z - (az+t*dz))^2 + (r_c - (ar+t*dr))^2
        end
        d2 < d2_min && (d2_min = d2)
    end
    # Sign: inside the capped solid iff z ∈ [zs[1], zs[end]] AND r_c ≤ profile(z)
    inside = (z >= zs[1]) & (z <= zs[end]) & (r_c <= _interp_linear(z, zs, rs))
    (inside ? -1f0 : 1f0) * sqrt(d2_min)
end

"""
    aerospike_spike_body_sdf(params, h_base, R_mount, power; n_body, n_spike)
        → (sdf, R_throat, L_spike)

Single accurate SDF for the combined spike + body assembly, built as a true
solid-of-revolution with closest-point-on-polyline distance computation.

Profile (ascending z):
  z = -L_spike : spike tip (R_tip)
  z = 0        : shared base (R_spike_t) — wide junction
  z = +h_base  : mounting tip (R_mount)  — narrow top, t^power taper

Replaces the inaccurate `sdf_union(spike_fn, base_fn)` which mis-estimates
distances near the z=0 cap, causing cooling channels to cut through the surface.
"""
function aerospike_spike_body_sdf(params, h_base::Float32, R_mount::Float32,
                                   power::Float32; n_body::Int=30, n_spike::Int=200)
    # ── Spike contour (x ascending: 0 → L_spike, r descending: R_spike_t → R_tip)
    xp, rp = _spike_contour(params; n=n_spike)
    scale  = params.R_spike_t / rp[1]
    rp_sc  = rp .* Float32(scale)
    L_spike = xp[end]

    # ── Body contour: z from 0 → h_base, r from R_spike_t → R_mount (t^power taper)
    R_base = params.R_spike_t
    z_body = Float32[h_base *  i/(n_body-1)          for i in 0:n_body-1]
    r_body = Float32[R_base + (R_mount - R_base) * Float32(i/(n_body-1))^power
                     for i in 0:n_body-1]

    # ── Combined profile, ascending z: from -L_spike to h_base
    # Spike: reverse xp→z=-xp so z goes -L_spike→0 (ascending)
    z_spike_asc = Float32.(-reverse(xp))   # -L_spike → 0
    r_spike_asc = Float32.(reverse(rp_sc)) # R_tip    → R_spike_t

    # Concatenate, no duplicate at z=0
    zs = [z_spike_asc; z_body[2:end]]
    rs = [r_spike_asc; r_body[2:end]]

    sdf = let zs=zs, rs=rs, L_spike=L_spike
        p::Vec3 -> _profile_sdf_2d(sqrt(p[1]^2 + p[2]^2), p[3], zs, rs)
    end
    return sdf, params.R_spike_t, L_spike
end

"""
    _interp_linear(x, xs, ys) → Float32

Piecewise-linear interpolation with clamp at both ends.
"""
@inline function _interp_linear(x::Float32, xs::Vector{Float32}, ys::Vector{Float32})::Float32
    x <= xs[1]   && return ys[1]
    x >= xs[end] && return ys[end]
    i = searchsortedlast(xs, x)
    i = clamp(i, 1, length(xs) - 1)
    t = (x - xs[i]) / (xs[i+1] - xs[i])
    ys[i] + t * (ys[i+1] - ys[i])
end

"""
    _spike_contour(params; n=200) → (xp, rp)

Generate the aerospike spike contour (x along axis, r radial) using the
C.C. Lee / Angelino formula:

  r² / R_lip² = (A*/A(M)) · sin(θ+μ) / sin(ν_e)
  x = (R_lip − r) / tan(θ+μ)

where θ = ν_e − ν(M) is the remaining Prandtl-Meyer turning angle.

x = 0 at the throat (widest point), x = L_spike at the truncated tip.
Returns Float32 vectors sorted by increasing x.
"""
function _spike_contour(params; n::Int=200)
    γ   = params.gamma
    R_e = Float64(params.R_cowl_t)   # cowl lip radius
    ε   = params.expansion_ratio

    M_e = mach_from_area_ratio(ε, γ)
    ν_e = prandtl_meyer(M_e, γ)

    # Power-spaced Mach — finer resolution near throat (M≈1)
    M_vals = [1.0001 + (M_e - 1.0001) * (i / (n - 1))^1.3 for i in 0:n-1]

    x_pts = zeros(n)
    r_pts = zeros(n)
    for i in 1:n
        M   = M_vals[i]
        ν_M = prandtl_meyer(M, γ)
        μ_M = asin(1.0 / M)
        θ   = ν_e - ν_M

        # A/A* for Mach M (isentropic)
        ex          = (γ + 1) / (2 * (γ - 1))
        A_over_Astar = (1 / M) * ((2 / (γ + 1)) * (1 + (γ - 1) / 2 * M^2))^ex

        r_ratio_sq = clamp((1.0 / A_over_Astar) * sin(θ + μ_M) / sin(ν_e), 0.0, 1.0)
        r_pts[i]   = sqrt(r_ratio_sq) * R_e
        x_pts[i]   = (θ + μ_M) > 1e-10 ? (R_e - r_pts[i]) / tan(θ + μ_M) : (i > 1 ? x_pts[i-1] : 0.0)
    end

    # imax is where r is maximum, which coincides with θ+μ=π/2 (tan singularity).
    # The physical spike surface starts at imax+1 (just past the singularity),
    # where x ≈ 0 (cowl lip level) and increases monotonically toward the tip.
    imax  = argmax(r_pts)
    start = min(imax + 1, length(r_pts))
    x_pts = x_pts[start:end]
    r_pts = r_pts[start:end]

    # Shift so the throat (first physical point) is at x = 0
    isempty(x_pts) && return Float32[], Float32[]
    x_pts = x_pts .- x_pts[1]

    # Guard against residual non-monotone noise
    keep = [1]
    for i in 2:length(x_pts)
        x_pts[i] > x_pts[keep[end]] && push!(keep, i)
    end
    x_pts = x_pts[keep]
    r_pts = r_pts[keep]

    # Truncate: keep fraction `params.truncation` of the ideal spike length
    x_max   = x_pts[end]
    x_trunc = x_max * params.truncation
    mask    = x_pts .<= x_trunc
    x_pts   = x_pts[mask]
    r_pts   = r_pts[mask]

    Float32.(x_pts), Float32.(r_pts)
end

"""
    aerospike_spike_sdf(params; n=200) → (sdf, R_throat, L_spike)

Returns a closure `p::Vec3 → Float32` for the spike solid of revolution.
The contour is precomputed once — safe to call per-voxel.

Convention (Z axis, revolution around Z):
  z = 0       : throat (widest, r = R_throat = R_spike_t from geometry)
  z = -L_spike: truncated tip (narrowest)

SDF < 0 inside the spike, > 0 outside.
The solid is capped: only occupies z ∈ [-L_spike, 0].
"""
function aerospike_spike_sdf(params; n::Int=200)
    xp, rp = _spike_contour(params; n=n)
    # Use the geometric throat radius (annular throat inner edge), not the
    # formula value, so the spike joins the cowl geometry correctly.
    R_throat = params.R_spike_t
    L_spike  = xp[end]
    # Rescale rp so rp[1] matches R_spike_t exactly
    scale = R_throat / rp[1]
    rp    = rp .* scale
    sdf = let xp=xp, rp=rp, L_spike=L_spike
        p::Vec3 -> begin
            x_local  = Float32(-p[3])   # z=0→x=0 (throat), z=-L→x=L (tip)
            r_c      = sqrt(p[1]^2 + p[2]^2)
            d_radial = r_c - _interp_linear(x_local, xp, rp)
            # Cap: keep solid only for z ∈ [-L_spike, 0]
            d_top    = p[3]               # > 0 above z=0
            d_bot    = -p[3] - L_spike   # > 0 below z=-L_spike
            max(d_radial, d_top, d_bot)
        end
    end
    return sdf, R_throat, L_spike
end

"""
    _cowl_profile(r, z, params)

2D radial profile for the convergent cowl annular wall.
z ∈ [−L_conv, 0] (throat at z=0).  Returns SDF < 0 inside wall material.
"""
function _cowl_profile(r::Float32, z::Float32, params)
    L_conv   = params.L_conv
    R_c      = params.R_c
    R_cowl_t = params.R_cowl_t
    wt       = params.wall_t

    t = clamp(-z / L_conv, 0f0, 1f0)
    r_inner = R_cowl_t + (R_c - R_cowl_t) * (1f0 - t)
    r_outer = r_inner + wt
    # inside wall material when r_inner ≤ r ≤ r_outer
    max(r - r_outer, r_inner - r)
end

"""
    aerospike_chamber(p, params)

Hollow cylindrical combustion chamber, open at both ends (shell only).
z ∈ [0, L_c].
"""
function aerospike_chamber(p::Vec3, params)
    lp    = _at_z(p, params.L_c / 2f0)
    wt    = params.wall_t
    outer = sdf_cylinder(lp, params.R_c,        params.L_c / 2f0)
    inner = sdf_cylinder(lp, params.R_c - wt,   params.L_c / 2f0)
    sdf_subtract(outer, inner)
end

"""
    aerospike_injector(p, params)

Flat circular end-plate at z = L_c + wall_t/2.
"""
function aerospike_injector(p::Vec3, params)
    wt   = params.wall_t
    z0   = params.L_c + wt / 2f0
    lp   = _at_z(p, z0)
    sdf_cylinder(lp, params.R_c, wt / 2f0)
end

"""
    aerospike_cowl(p, params)

Convergent cowl — annular wall between chamber and annular throat.
z ∈ [−L_conv, 0].
"""
function aerospike_cowl(p::Vec3, params)
    sdf_revolve(p, (r, z) -> _cowl_profile(r, z, params))
end

"""
    aerospike_throat_lip(p, params)

Thin annular lip at the cowl exit (z ≈ 0) to close the geometry.
"""
function aerospike_throat_lip(p::Vec3, params)
    wt   = params.wall_t
    z0   = -wt / 2f0
    lp   = _at_z(p, z0)
    R_o  = params.R_cowl_t + wt
    R_i  = params.R_cowl_t
    outer = sdf_cylinder(lp, R_o, wt / 2f0)
    inner = sdf_cylinder(lp, R_i, wt / 2f0)
    sdf_subtract(outer, inner)
end

"""
    aerospike_base_sdf(R_base, R_top, h_base; power=2f0) → sdf

Body frustum SDF — diamond orientation:
  z = 0       : R_base  (wide, shared base with spike throat plane)
  z = +h_base : R_top   (narrow, mounting tip toward combustion chamber)

Taper follows a power curve `t^power` (default quadratic) for a progressive
slope: gentle near z=0, steeper toward the mounting tip.

SDF < 0 inside, > 0 outside.
Solid capped to z ∈ [0, h_base].
"""
function aerospike_base_sdf(R_base::Float32, R_top::Float32, h_base::Float32;
                             power::Float32=2f0)
    let R_base=R_base, R_top=R_top, h_base=h_base, power=power
        p::Vec3 -> begin
            r_c       = sqrt(p[1]^2 + p[2]^2)
            t         = clamp(p[3] / h_base, 0f0, 1f0)
            r_surface = R_base + (R_top - R_base) * t^power   # progressive taper
            d_radial  = r_c - r_surface
            # Cap: keep solid only for z ∈ [0, h_base]
            d_bot     = -p[3]            # > 0 below z=0
            d_top     = p[3] - h_base   # > 0 above z=h_base
            max(d_radial, d_bot, d_top)
        end
    end
end

"""
    aerospike_scene(params; h_base=0f0)

Full aerospike assembly: chamber + injector + cowl + spike [+ frustum base].

- `h_base > 0` : prepend a frustum base upstream of the throat (z ∈ [0, h_base]),
  from R_throat (narrow) to R_c (wide).
"""
function aerospike_scene(params; h_base::Float32=0f0, R_mount::Float32=params.R_spike_t)
    spike_fn, _, _ = aerospike_spike_sdf(params)
    base_fn = h_base > 0f0 ? aerospike_base_sdf(params.R_c, R_mount, h_base) : nothing
    p -> begin
        parts = Float32[
            aerospike_chamber(p, params),
            aerospike_injector(p, params),
            aerospike_cowl(p, params),
            aerospike_throat_lip(p, params),
            spike_fn(p),
        ]
        base_fn !== nothing && push!(parts, base_fn(p))
        sdf_union(parts)
    end
end

# ─────────────────────────────────────────────────────────────
# LOCAL PIPELINE (same pattern as cem_heat_exchanger.jl)
# ─────────────────────────────────────────────────────────────

function _export_stl(grid, xs, ys, zs, filename::String)
    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = GeometryBasics.Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris]
    )
    save(filename, mesh)
    println("STL exported : $filename  ($(length(coordinates(mesh))) vertices, $(length(faces(mesh))) faces)")
end

function _run_pipeline(scene_fn, output::String;
                       bbox_min::Vec3, bbox_max::Vec3,
                       resolution::Float32, use_gpu::Bool,
                       tolerance::Float32=0f0)
    println("\n=== SDF → Voxels → Marching Cubes → STL ===")
    println("Volume     : $bbox_min → $bbox_max mm")
    println("Resolution : $resolution mm")
    tolerance != 0f0 && @printf("Tolerance  : %+.3f mm\n", tolerance)
    t0 = time()
    grid, xs, ys, zs = voxelize(scene_fn, bbox_min, bbox_max, resolution; use_gpu=use_gpu)
    println("Voxelization   : $(round(time()-t0, digits=2))s")
    tolerance != 0f0 && (grid = offset(grid, tolerance))
    t1 = time()
    _export_stl(grid, xs, ys, zs, output)
    println("Marching Cubes : $(round(time()-t1, digits=2))s")
    println("Total          : $(round(time()-t0, digits=2))s")
end

# ─────────────────────────────────────────────────────────────
# 3. CEM ENTRY POINT
# ─────────────────────────────────────────────────────────────

"""
    render_aerospike(F_N, p_c; kwargs...)

Full CEM pipeline: functional requirements → aerospike sizing → SDF → STL.

**Functional inputs:**
- `F_N`  : thrust [N]
- `p_c`  : chamber pressure [Pa]

**Physics options:**
- `gamma`            : specific heat ratio  (default 1.22 — LOX/RP-1)
- `T_c`              : chamber temperature [K]  (default 3500)
- `M_mol`            : propellant molar mass [kg/mol]  (default 0.022)
- `expansion_ratio`  : A_exit/A_throat  (default 25)
- `truncation`       : spike truncation fraction  (default 0.40)
- `wall_t`           : wall thickness [mm]  (default 2.0)
- `L_star`           : characteristic length [m]  (default 1.2)
- `contraction_ratio`: A_c/A_t  (default 5.0)

**Render options:**
- `resolution`  : voxel size [mm]  (default 0.5)
- `output`      : STL filename  (default "aerospike.stl")
- `use_gpu`     : GPU acceleration  (default true)
- `tolerance_mm`: SDF offset for shell thickness compensation  (default 0.0)

**Example:**
```julia
render_aerospike(10_000, 5e6)          # 10 kN, 50 bar
render_aerospike(10_000, 5e6, expansion_ratio=50)   # longer spike
render_aerospike(10_000, 5e6, truncation=0.2)       # short spike
```
"""
function render_aerospike(F_N, p_c;
                          gamma            = 1.22,
                          T_c              = 3500.0,
                          M_mol            = 0.022,
                          expansion_ratio  = 25.0,
                          truncation       = 0.40,
                          wall_t           = 2.0,
                          L_star           = 1.2,
                          contraction_ratio = 5.0,
                          resolution       = 0.5,
                          output           = "aerospike.stl",
                          use_gpu          = true,
                          tolerance_mm     = 0.0,
                          h_base           = 0.0)

    params = size_aerospike(Float64(F_N), Float64(p_c);
                            gamma            = gamma,
                            T_c              = T_c,
                            M_mol            = M_mol,
                            expansion_ratio  = expansion_ratio,
                            truncation       = truncation,
                            wall_t           = wall_t,
                            L_star           = L_star,
                            contraction_ratio = contraction_ratio)

    # ── Sizing report ───────────────────────────────────────
    println("\n╔══════════════════════════════════════════════╗")
    println(  "║  Aerospike Engine  —  Sizing Report          ║")
    println(  "╚══════════════════════════════════════════════╝")
    println("  ── Requirements ──────────────────────────────")
    @printf("  Thrust          F    : %10.0f N\n",    F_N)
    @printf("  Chamber pressure p_c : %10.0f Pa  (%.1f bar)\n",
            p_c, p_c/1e5)
    println("  ── Thermochemistry ───────────────────────────")
    @printf("  γ (specific heat ratio)  : %.3f\n",    params.gamma)
    @printf("  Exit Mach number  M_e   : %.3f\n",     params.M_e)
    @printf("  Exit pressure     p_e   : %.0f Pa\n",  params.p_e)
    @printf("  Thrust coefficient C_F  : %.4f\n",     params.C_F)
    @printf("  Vacuum Isp              : %.1f s\n",   params.Isp)
    println("  ── Throat ────────────────────────────────────")
    @printf("  Throat area       A_t   : %.4f cm²\n", params.A_t * 1e4)
    @printf("  R_t equivalent          : %.2f mm\n",  params.R_t_eq)
    @printf("  R_cowl (throat)         : %.2f mm\n",  params.R_cowl_t)
    @printf("  R_spike (throat)        : %.2f mm\n",  params.R_spike_t)
    println("  ── Chamber ───────────────────────────────────")
    @printf("  Chamber radius    R_c   : %.2f mm\n",  params.R_c)
    @printf("  Chamber length    L_c   : %.1f mm\n",  params.L_c)
    @printf("  Convergent length L_conv: %.1f mm\n",  params.L_conv)
    println("  ── Spike ─────────────────────────────────────")
    @printf("  Wall angle at throat    : %.1f°\n",    rad2deg(params.θ_throat))
    @printf("  Spike length (full)     : %.1f mm\n",  params.L_spike / Float32(params.truncation))
    @printf("  Spike length (trunc.)   : %.1f mm  (%.0f%%)\n",
            params.L_spike, params.truncation * 100)
    @printf("  R_spike at exit         : %.2f mm\n",  params.R_spike_exit)
    println()

    # ── Bounding box ────────────────────────────────────────
    margin  = params.R_c + params.wall_t + 5f0
    z_min   = -(params.L_spike + params.L_conv + 5f0)
    z_max   =   params.L_c + params.wall_t + 5f0

    _run_pipeline(aerospike_scene(params; h_base=Float32(h_base)), output;
        bbox_min   = Vec3(-margin, -margin, z_min),
        bbox_max   = Vec3( margin,  margin, z_max),
        resolution = Float32(resolution),
        use_gpu    = use_gpu,
        tolerance  = Float32(tolerance_mm))
end
