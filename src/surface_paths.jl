# ============================================================
#  surface_paths.jl — Coverage channels for surfaces of revolution
#
#  Works for any axisymmetric body described by R(z).
#  No voxelisation, no Laplacian — coverage is exact by construction.
#
#  Public API:
#    profile_interp(zs, rs)  → R_fn(z)
#    surface_revolution_channels(R_fn, z_base, z_tip, d; kwargs)
#                             → Vector{Vector{Vec3}}
# ============================================================

# ─────────────────────────────────────────────────────────────
# PROFILE INTERPOLATION
# ─────────────────────────────────────────────────────────────

"""
    profile_interp(zs, rs) -> R_fn(z::Real)::Float32

Piecewise-linear radial profile from sampled (z, r) pairs.
Handles ascending or descending z ordering; clamps outside the range.

## Example (aerospike)
```julia
zp, rp    = _angelino_spike_pts(params)
R_fn      = profile_interp(zp, rp)
channels  = surface_revolution_channels(R_fn, 0.0, -spike_length, 1.5)
```
"""
function profile_interp(zs::AbstractVector, rs::AbstractVector)
    length(zs) == length(rs) || error("zs and rs must have the same length")
    order  = sortperm(collect(Float64.(zs)))
    zs_s   = Float64.(zs)[order]
    rs_s   = Float64.(rs)[order]
    n      = length(zs_s)
    function R_fn(z::Real)
        z = Float64(z)
        z <= zs_s[1]   && return Float32(rs_s[1])
        z >= zs_s[end] && return Float32(rs_s[end])
        i = searchsortedlast(zs_s, z)
        i = clamp(i, 1, n - 1)
        t = (z - zs_s[i]) / (zs_s[i+1] - zs_s[i])
        Float32(rs_s[i] * (1 - t) + rs_s[i+1] * t)
    end
    return R_fn
end

# ─────────────────────────────────────────────────────────────
# MAIN FUNCTION
# ─────────────────────────────────────────────────────────────

"""
    surface_revolution_channels(R_fn, z_base, z_tip, d;
                                n_channels=0, n_arc=1000, spiral_turns=0.0)
    -> Vector{Vector{Vec3}}

Cooling channel centerlines for any axisymmetric surface of revolution.

## Arguments
- `R_fn`          : z -> radius (any callable, including `profile_interp` result)
- `z_base`        : z at entry ring (coolant inlet, typically larger R)
- `z_tip`         : z at exit ring  (coolant outlet, typically smaller R)
- `d`             : channel centre-to-centre minimum spacing [mm]
- `n_channels`    : if > 0, cap the initial channel count to this value
                    (use to match CoolingProblem.n_channels)
- `n_arc`         : discretisation steps along the axis (default 1000)
- `spiral_turns`  : fractional azimuthal turns added along the full path
                    (0 = pure meridians, 1 = one full helix from base to tip)

## Algorithm
At each z level the circumference 2πR determines how many channels fit.
When the count must decrease (profile narrows), the two adjacent channels
with the smallest angular gap are merged: one terminates, the other adopts
the midpoint angle so the remaining channels stay as evenly spread as possible.
"""
function surface_revolution_channels(
    R_fn,
    z_base       :: Real,
    z_tip        :: Real,
    d            :: Real;
    n_channels   :: Int  = 0,
    n_arc        :: Int  = 1_000,
    spiral_turns :: Real = 0.0
)
    z_base = Float64(z_base)
    z_tip  = Float64(z_tip)
    d      = Float64(d)

    zs = collect(range(z_base, z_tip, n_arc))
    Rs = Float64[max(Float64(R_fn(z)), 0.0) for z in zs]

    # Enforce monotone profile (R decreases toward exit)
    if Rs[1] >= Rs[end]
        for i in 2:n_arc;       Rs[i] = min(Rs[i], Rs[i-1]); end
    else
        for i in (n_arc-1):-1:1; Rs[i] = min(Rs[i], Rs[i+1]); end
    end
    Rs = max.(Rs, 0.0)

    ns = floor.(Int, 2π .* Rs ./ d)

    n0 = ns[1]
    n0 < 1 && error(
        "Channel spacing d=$d too large at base: 2πR=$(round(2π*Rs[1],digits=2)) < d")

    n0 = n_channels > 0 ? min(n0, n_channels) : n0

    active_fracs = [k / n0        for k in 0:(n0-1)]
    active_pts   = [Vec3[]        for _  in 1:n0]
    completed    = Vector{Vec3}[]

    Δφ = Float64(spiral_turns)   # total extra azimuthal turns base→tip

    for ii in 1:n_arc
        z = zs[ii]; R = Rs[ii]
        t = (ii - 1) / (n_arc - 1)   # 0 at base, 1 at tip

        n_here   = min(ns[ii], n0)    # never exceed initial count
        n_active = length(active_fracs)

        # ── Merge until n_active ≤ n_here ────────────────────────────────────
        while n_active > max(1, n_here)
            min_gap = Inf;  min_j = 1
            for j in 1:n_active
                j_next = (j % n_active) + 1
                gap    = mod(active_fracs[j_next] - active_fracs[j], 1.0)
                gap < min_gap && (min_gap = gap; min_j = j)
            end
            j_a   = min_j
            j_b   = (min_j % n_active) + 1
            f_mid = active_fracs[j_a] + min_gap / 2.0

            length(active_pts[j_b]) >= 2 && push!(completed, active_pts[j_b])
            deleteat!(active_fracs, j_b)
            deleteat!(active_pts,   j_b)
            j_a_adj = j_b < j_a ? j_a - 1 : j_a
            active_fracs[j_a_adj] = mod(f_mid, 1.0)
            n_active -= 1
        end

        # ── Append point ──────────────────────────────────────────────────────
        for j in 1:n_active
            f = mod(active_fracs[j] + Δφ * t, 1.0)
            θ = Float32(2π * f)
            r = Float32(R)
            push!(active_pts[j], Vec3(r*cos(θ), r*sin(θ), Float32(z)))
        end
    end

    channels = vcat(completed, filter(ch -> length(ch) >= 2, active_pts))
    println("surface_revolution_channels: $(length(channels)) channels  " *
            "($(sum(length(c) for c in channels)) pts total)")
    return channels
end
