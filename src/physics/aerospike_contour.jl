# ============================================================
#  aerospike_contour.jl — Aerospike spike contour (Angelino method)
#
#  Generates the spike (plug) contour for an aerospike nozzle
#  using Prandtl-Meyer expansion and characteristic line geometry.
#
#  Coordinate system (this file):
#    x : axial, downstream positive
#    r : radial, outward positive
#    Cowl lip at (0, R_lip)
#
#  Reference: Angelino (1964), also C.C. Lee.
# ============================================================

"""
    AerospikeParams

Parameters for aerospike nozzle contour generation.

Fields:
- `γ`               : specific heat ratio (default 1.4 for air)
- `expansion_ratio` : A_exit / A_throat
- `R_lip`           : cowl lip radius [any consistent unit, e.g. mm or m]
- `n_points`        : number of contour points (default 200)
- `truncation`      : length fraction removed from tip, 0 = full spike (default 0.2)
- `throat_clearance`: minimum throat gap as fraction of R_lip (default 0.05)
"""
struct AerospikeParams
    γ               :: Float64
    expansion_ratio :: Float64
    R_lip           :: Float64
    n_points        :: Int
    truncation      :: Float64
    throat_clearance:: Float64
end

AerospikeParams(; γ=1.4, expansion_ratio=10.0, R_lip=0.1,
                  n_points=200, truncation=0.2, throat_clearance=0.05) =
    AerospikeParams(γ, expansion_ratio, R_lip, n_points, truncation, throat_clearance)

"""
    generate_contour(p::AerospikeParams) → NamedTuple

Generate the aerospike spike contour via the Angelino/C.C. Lee method.

Returns `(x, r, x_lip, r_lip, throat_angle, M_exit, R_throat)` where:
- `x`, `r` : contour arrays in the same units as `p.R_lip`
- `x_lip`, `r_lip` : cowl lip position
- `throat_angle` : total Prandtl-Meyer angle at exit [rad]
- `M_exit`  : design exit Mach number
- `R_throat`: spike radius at throat

Algorithm: at each Mach number M ∈ [1, M_exit], the characteristic from the
cowl lip at turning angle θ = ν_exit − ν(M) combined with Mach angle μ = arcsin(1/M)
gives the spike point via:

    r² / R_lip² = (A*/A(M)) · sin(θ+μ) / sin(ν_exit)
    x = (R_lip − r) / tan(θ+μ)
"""
function generate_contour(p::AerospikeParams)
    γ   = p.γ
    ε   = p.expansion_ratio
    R_e = p.R_lip
    n   = p.n_points

    M_e  = mach_from_area_ratio(ε, γ)
    ν_e  = prandtl_meyer(M_e, γ)
    θ_t  = ν_e

    # Power-spaced Mach distribution — finer resolution near throat
    t    = range(0, 1, length=n)
    M_vals = 1.0001 .+ (M_e - 1.0001) .* t .^ 1.3

    x_pts = zeros(n)
    r_pts = zeros(n)

    for i in 1:n
        M   = M_vals[i]
        ν_M = prandtl_meyer(M, γ)
        μ_M = asin(1.0 / M)
        θ   = ν_e - ν_M                             # remaining flow deflection

        A_over_Astar = area_mach_ratio(M, γ)
        r_ratio_sq = clamp((1.0 / A_over_Astar) * sin(θ + μ_M) / sin(θ_t), 0.0, 1.0)
        r_pts[i] = sqrt(r_ratio_sq) * R_e

        if θ + μ_M > 1e-10
            x_pts[i] = (R_e - r_pts[i]) / tan(θ + μ_M)
        else
            x_pts[i] = i > 1 ? x_pts[i-1] : 0.0
        end
    end

    # Keep only the monotonically decreasing (expansion) part from the peak
    imax  = argmax(r_pts)
    x_pts = x_pts[imax:end]
    r_pts = r_pts[imax:end]

    # Enforce minimum throat clearance: scale spike inward if needed
    r_max = r_pts[1]
    R_throat_target = R_e * (1.0 - p.throat_clearance)
    if r_max > R_throat_target
        scale = R_throat_target / r_max
        for i in eachindex(x_pts)
            dr_old = R_e - r_pts[i]
            dr_new = R_e - scale * r_pts[i]
            abs(dr_old) > 1e-12 && (x_pts[i] *= dr_new / dr_old)
        end
        r_pts .*= scale
    end

    # Apply truncation (remove tip fraction)
    if p.truncation > 0.0
        x_max   = maximum(x_pts)
        x_trunc = x_max * (1.0 - p.truncation)
        mask    = x_pts .<= x_trunc
        x_pts   = x_pts[mask]
        r_pts   = r_pts[mask]
    end

    (x           = x_pts,
     r           = r_pts,
     x_lip       = 0.0,
     r_lip       = R_e,
     throat_angle= θ_t,
     M_exit      = M_e,
     R_throat    = r_pts[1])
end

"""
    convergent_radius(t, R_start, R_end, throat_angle, L_conv) → r

Cowl convergent profile via cubic Hermite interpolation.

- `t` ∈ [0,1]: normalised position (0 = chamber entry, 1 = lip)
- `R_start` : radius at chamber (t=0)
- `R_end`   : radius at lip (t=1)
- `throat_angle` : exit slope angle [rad] — directs flow toward spike
- `L_conv`  : physical convergent length [same units as R]

Zero slope at t=0 (smooth tangent with chamber),
slope = −tan(throat_angle)·L_conv at t=1.
"""
function convergent_radius(t, R_start, R_end, throat_angle, L_conv)
    t   = clamp(t, 0.0, 1.0)
    m1  = -tan(throat_angle) * L_conv   # exit slope (dt units)
    t2  = t^2;  t3 = t^3
    h00 = 2t3 - 3t2 + 1
    h01 = -2t3 + 3t2
    h11 = t3 - t2
    h00 * R_start + h01 * R_end + h11 * m1
end

"""
    base_taper_radius(t, R_base; tip_ratio=0.3) → r

Spike base (upstream cap) taper profile: cosine interpolation from narrow tip
to full `R_base`.

- `t` ∈ [0,1]: 0 = tip end, 1 = upstream throat
- `tip_ratio`: R_tip / R_base (default 0.3)
"""
function base_taper_radius(t, R_base; tip_ratio=0.3)
    t      = clamp(t, 0.0, 1.0)
    R_tip  = tip_ratio * R_base
    R_tip + (R_base - R_tip) * (1.0 - cos(π * t)) / 2.0
end
