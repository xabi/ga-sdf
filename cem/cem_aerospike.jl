# ============================================================
#  cem_aerospike.jl — Aerospike engine sizing + geometry
#
#  Provides:
#    size_aerospike(F_N, p_c; kwargs...)  → params NamedTuple
#    spike_setup(params, h_base; kwargs…) → geometry NamedTuple
#
#  Requires cem_framework.jl (or physics.jl) to be included first,
#  or is loaded standalone via the include guard below.
# ============================================================

include(joinpath(@__DIR__, "..", "src", "voxelizer.jl"))    # → ga_sdf.jl + gpu_backend.jl
# Physics: include only if not already loaded (e.g. via cem_framework.jl)
isdefined(Main, :prandtl_meyer) ||
    include(joinpath(@__DIR__, "..", "src", "physics", "physics.jl"))

# ─────────────────────────────────────────────────────────────
# 1. SIZING — functional requirements → geometry parameters
# ─────────────────────────────────────────────────────────────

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
    Γ   = vandenkerckhove(γ)

    # Exit Mach number and pressure ratio
    M_e       = mach_from_area_ratio(Float64(expansion_ratio), γ)
    p_e_ratio = (1 + (γ-1)/2 * M_e^2)^(-γ/(γ-1))
    p_e       = p_e_ratio * p_c

    # Thrust coefficient (vacuum, p_a = 0)
    C_F = Γ * sqrt(2γ/(γ-1) * (1 - p_e_ratio^((γ-1)/γ))) +
          p_e_ratio * Float64(expansion_ratio)

    # Throat area and radius (equivalent circular)
    A_t    = F_N / (p_c * C_F)        # m²
    R_t_eq = sqrt(A_t / π) * 1e3      # mm

    # Isp (vacuum)
    R_gas  = R_univ / Float64(M_mol)
    c_star = sqrt(R_gas * Float64(T_c)) / Γ
    Isp    = C_F * c_star / g0

    # Annular throat geometry (cowl factor: R_cowl = 1.5 × R_t_eq)
    R_cowl_t  = R_t_eq * 1.5
    R_spike_t = sqrt(R_cowl_t^2 - R_t_eq^2)

    # Chamber
    R_c = sqrt(A_t * Float64(contraction_ratio) / π) * 1e3
    L_c = Float64(L_star) * A_t / (π * (R_c * 1e-3)^2) * 1e3

    # Wall angle at throat (Rao approximation)
    ν_e      = prandtl_meyer(M_e, γ)
    θ_throat = clamp(ν_e * 0.45, π/12, 2π/9)

    # Angelino ideal spike sizing
    ν_max        = min(θ_throat, ν_e)
    M_exit_spike = mach_from_pm(ν_max, γ)

    M_star = let
        f(M) = (θ_throat - prandtl_meyer(M, γ)) + asin(1/M) - π/2
        M_lo, M_hi = 1.0001, M_exit_spike
        for _ in 1:60
            Mm = (M_lo + M_hi) / 2
            f(Mm) > 0 ? (M_lo = Mm) : (M_hi = Mm)
        end
        (M_lo + M_hi) / 2
    end

    # Angelino MOC points for L_spike / R_spike_exit
    _N      = 200
    _Ms     = range(M_star, M_exit_spike; length=_N+1)
    _ang_z  = [0.0];  _ang_r = [R_spike_t]
    _ν_prev = prandtl_meyer(M_star, γ);  _M_prev = M_star
    for _M in _Ms[2:end]
        _ν = prandtl_meyer(_M, γ);  _μ = asin(1/_M)
        _φ = (θ_throat - _ν) + _μ
        _α = (θ_throat - _ν_prev) - asin(1/_M_prev)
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

    _idx = findlast(z -> z >= -L_spike, _ang_z)
    _idx = isnothing(_idx) ? length(_ang_z)-1 : min(_idx, length(_ang_z)-1)
    _dz  = _ang_z[_idx+1] - _ang_z[_idx]
    _s   = abs(_dz) > 1e-9 ? (-L_spike - _ang_z[_idx]) / _dz : 0.0
    R_spike_exit = _ang_r[_idx] + _s * (_ang_r[_idx+1] - _ang_r[_idx])

    L_conv = (R_c - R_cowl_t) / tan(π/4)

    (R_t_eq        = Float32(R_t_eq),
     R_cowl_t      = Float32(R_cowl_t),
     R_spike_t     = Float32(R_spike_t),
     R_spike_exit  = Float32(max(R_spike_exit, 0.1)),
     R_c           = Float32(R_c),
     L_c           = Float32(L_c),
     L_conv        = Float32(max(L_conv, 2.0)),
     L_spike       = Float32(L_spike),
     θ_throat      = Float32(θ_throat),
     wall_t        = Float32(wall_t),
     M_star        = M_star,
     M_exit_spike  = M_exit_spike,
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
# 2. SDF PRIMITIVES
# ─────────────────────────────────────────────────────────────

"""
    _interp_linear(x, xs, ys) → Float32

Piecewise-linear interpolation with clamp at both ends.
"""
@inline function _interp_linear(x::Float32, xs::Vector{Float32}, ys::Vector{Float32})::Float32
    x <= xs[1]   && return ys[1]
    x >= xs[end] && return ys[end]
    i = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    t = (x - xs[i]) / (xs[i+1] - xs[i])
    ys[i] + t * (ys[i+1] - ys[i])
end

"""
    _profile_sdf_2d(r_c, z, zs, rs) → Float32

True 2D signed distance from (r_c, z) to a solid-of-revolution profile polyline.
`zs` must be in ascending order.  Sign: negative inside.
"""
@inline function _profile_sdf_2d(r_c::Float32, z::Float32,
                                  zs::Vector{Float32}, rs::Vector{Float32})::Float32
    d2_min = Inf32
    for i in 1:length(zs)-1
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
    inside = (z >= zs[1]) & (z <= zs[end]) & (r_c <= _interp_linear(z, zs, rs))
    (inside ? -1f0 : 1f0) * sqrt(d2_min)
end

"""
    _spike_contour(params; n=200) → (xp, rp)

Angelino spike contour (x along axis, r radial).
x = 0 at throat, x = L_spike at truncated tip.
Returns Float32 vectors sorted by increasing x.
"""
function _spike_contour(params; n::Int=200)
    γ   = params.gamma
    R_e = Float64(params.R_cowl_t)
    ε   = params.expansion_ratio

    M_e = mach_from_area_ratio(ε, γ)
    ν_e = prandtl_meyer(M_e, γ)

    M_vals = [1.0001 + (M_e - 1.0001) * (i / (n - 1))^1.3 for i in 0:n-1]

    x_pts = zeros(n);  r_pts = zeros(n)
    for i in 1:n
        M   = M_vals[i]
        ν_M = prandtl_meyer(M, γ);  μ_M = asin(1.0 / M)
        θ   = ν_e - ν_M
        ex  = (γ + 1) / (2 * (γ - 1))
        A_over_Astar = (1/M) * ((2/(γ+1)) * (1 + (γ-1)/2 * M^2))^ex
        r_ratio_sq = clamp((1.0 / A_over_Astar) * sin(θ + μ_M) / sin(ν_e), 0.0, 1.0)
        r_pts[i] = sqrt(r_ratio_sq) * R_e
        x_pts[i] = (θ + μ_M) > 1e-10 ? (R_e - r_pts[i]) / tan(θ + μ_M) :
                   (i > 1 ? x_pts[i-1] : 0.0)
    end

    imax  = argmax(r_pts)
    start = min(imax + 1, length(r_pts))
    x_pts = x_pts[start:end];  r_pts = r_pts[start:end]
    isempty(x_pts) && return Float32[], Float32[]
    x_pts = x_pts .- x_pts[1]

    # Remove non-monotone noise
    keep = [1]
    for i in 2:length(x_pts)
        x_pts[i] > x_pts[keep[end]] && push!(keep, i)
    end
    x_pts = x_pts[keep];  r_pts = r_pts[keep]

    # Truncate
    x_trunc = x_pts[end] * params.truncation
    mask = x_pts .<= x_trunc
    Float32.(x_pts[mask]), Float32.(r_pts[mask])
end

"""
    aerospike_spike_body_sdf(params, h_base, R_mount, power) → (sdf, R_throat, L_spike)

Single accurate SDF for the combined spike + body, as a true solid-of-revolution
with closest-point-on-polyline distance computation.

Profile (ascending z):
  z = -L_spike : spike tip (R_tip)
  z = 0        : shared base (R_spike_t) — wide junction
  z = +h_base  : mounting tip (R_mount)  — t^power taper
"""
function aerospike_spike_body_sdf(params, h_base::Float32, R_mount::Float32,
                                   power::Float32; n_body::Int=30, n_spike::Int=200)
    xp, rp = _spike_contour(params; n=n_spike)
    scale  = params.R_spike_t / rp[1]
    rp_sc  = rp .* Float32(scale)
    L_spike = xp[end]

    R_base = params.R_spike_t
    z_body = Float32[h_base * i/(n_body-1)          for i in 0:n_body-1]
    r_body = Float32[R_base + (R_mount - R_base) * Float32(i/(n_body-1))^power
                     for i in 0:n_body-1]

    z_spike_asc = Float32.(-reverse(xp))
    r_spike_asc = Float32.(reverse(rp_sc))

    zs = [z_spike_asc; z_body[2:end]]
    rs = [r_spike_asc; r_body[2:end]]

    sdf = let zs=zs, rs=rs
        p::Vec3 -> _profile_sdf_2d(sqrt(p[1]^2 + p[2]^2), p[3], zs, rs)
    end
    return sdf, params.R_spike_t, L_spike
end

# ─────────────────────────────────────────────────────────────
# 3. SPIKE SETUP HELPER
# ─────────────────────────────────────────────────────────────

"""
    spike_setup(params; h_base, R_mount, base_power) → NamedTuple

Build spike SDFs and routing data from engine params.

Diamond orientation:
  z = -L_spike : spike tip  (R_tip, narrow)
  z = 0        : shared base plane  (R_spike_t — wide junction)
  z = +h_base  : mounting end  (R_mount, narrow)

`h_base` defaults to `L_c + L_conv` (full chamber height from sizing).

Returns: `(spike_sdf, spike_hot, profile_fn, bbox_min, bbox_max, R_throat, L_spike, R_mount, h_base)`
"""
function spike_setup(params;
                     h_base::Float32     = params.L_spike * 1.5f0,
                     R_mount::Float32    = params.wall_t * 2f0,
                     base_power::Float32 = 2f0)
    spike_sdf, R_throat, L_spike =
        aerospike_spike_body_sdf(params, h_base, R_mount, base_power)
    spike_hot = p -> -spike_sdf(p)

    xp, rp = _spike_contour(params)
    rp     = rp .* Float32(R_throat / rp[1])

    function spike_profile_fn(z::Float64)
        if z > 0.0
            t = clamp(Float32(z / h_base), 0f0, 1f0)
            return Float32(R_throat + (R_mount - R_throat) * t^base_power)
        else
            return _interp_linear(Float32(-z), xp, rp)
        end
    end

    pad      = params.R_c + 5f0
    bbox_min = Vec3(-pad, -pad, -L_spike - 3f0)
    bbox_max = Vec3( pad,  pad,  h_base  + 8f0)

    (spike_sdf=spike_sdf, spike_hot=spike_hot,
     profile_fn=spike_profile_fn, bbox_min=bbox_min, bbox_max=bbox_max,
     R_throat=R_throat, L_spike=L_spike, R_mount=R_mount, h_base=h_base)
end
