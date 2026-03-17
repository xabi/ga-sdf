# ============================================================
#  coverage_cooling.jl — Cooling channel coverage for an
#  axisymmetric spike.
#
#  Entry  : base ring (large R)
#  Exit   : tip (R → 0)
#  Channels follow meridional lines, merging as the spike tapers.
#
#  Usage:
#    include("coverage_cooling.jl")
#    pts = spike_channels(R_fn, z_base, z_tip, d)
#    # pts is a Vector{Vector{Vec3}} — one polyline per channel
#    # Feed each polyline to sdf_capsule or sdf_pipe
# ============================================================

include("ga_sdf.jl")

# ─────────────────────────────────────────────────────────────
# CORE ALGORITHM
# ─────────────────────────────────────────────────────────────

"""
    spike_channels(R_fn, z_base, z_tip, d; n_arc=1000) → Vector{Vector{Vec3}}

Compute cooling channel centerlines for an axisymmetric spike.

Arguments
- `R_fn`   : R(z) → radius at axial position z  (must be ≥ 0, decreasing toward tip)
- `z_base` : z-coordinate of the base (entry ring, large R)
- `z_tip`  : z-coordinate of the tip  (exit point, R ≈ 0)
- `d`      : channel diameter — minimum spacing between channel centerlines
- `n_arc`  : number of steps along the meridian (default 1000)

Returns a `Vector{Vector{Vec3}}`, one inner `Vec3[]` per channel centerline.
Each polyline goes from base to the level where the channel terminates due to
merging. All active channels at the last level end at (or near) the tip.

Feed each polyline to `sdf_pipe(p, polyline, mod_constant(d/2))` or
`sdf_capsule` to subtract from the spike SDF.

Algorithm
---------
The number of channels that fit at arc-length s is n(s) = floor(2πR(s)/d).
This decreases monotonically toward the tip.  When n must decrease:
  - The two closest active channels are identified.
  - One is terminated at the current level (its polyline ends here).
  - The other continues.  Its angle is set to the midpoint of the pair so
    that the remaining channels stay as uniform as possible.
"""
function spike_channels(R_fn, z_base::Real, z_tip::Real, d::Real; n_arc::Int=1000)
    z_base = Float32(z_base)
    z_tip  = Float32(z_tip)
    d      = Float32(d)

    # ── 1. Discretise the meridian ────────────────────────────────────────────
    zs = Float32.(range(z_base, z_tip, n_arc))
    Rs = Float32.(R_fn.(zs))

    # Enforce monotone R ≥ 0 (smooth out numerical noise)
    for i in 2:n_arc
        Rs[i] = min(Rs[i], Rs[i-1])
    end
    Rs = max.(Rs, 0f0)

    # ── 2. n(s) = max channels at each level ─────────────────────────────────
    ns = floor.(Int, 2π .* Rs ./ d)

    n0 = ns[1]
    n0 < 1 && error(
        "Channel diameter d=$d is too large for the spike base: " *
        "2πR_base=$(2π*Rs[1]) < d. Reduce d or increase R_base.")

    # ── 3. Initialise channels ────────────────────────────────────────────────
    # Each active channel is described by its phase fraction f ∈ [0,1).
    # The 3-D position at level i is: r = Rs[i], θ = 2πf, z = zs[i].
    #
    # completed_polylines : channels that have been terminated (merged away)
    # active_fracs        : current phase fractions of still-active channels
    # active_pts          : growing Vec3[] for each still-active channel

    active_fracs = [Float64(k) / n0 for k in 0:(n0-1)]
    active_pts   = [Vec3[] for _ in 1:n0]

    completed = Vector{Vec3}[]   # finished polylines

    # Add the base point to every channel
    for (j, f) in enumerate(active_fracs)
        θ = Float32(2π * f)
        push!(active_pts[j], Vec3(Rs[1]*cos(θ), Rs[1]*sin(θ), zs[1]))
    end

    # ── 4. Walk from base to tip ──────────────────────────────────────────────
    for i in 2:n_arc
        n_here   = ns[i]
        n_active = length(active_fracs)

        # ── 4a. Merge: reduce active count until ≤ n_here ───────────────────
        while n_active > max(1, n_here)
            # Find the two adjacent channels with the smallest angular gap.
            # "Adjacent" in phase-fraction space (circular).
            min_gap = Inf
            min_j   = 1
            for j in 1:n_active
                j_next = (j % n_active) + 1
                gap    = mod(active_fracs[j_next] - active_fracs[j], 1.0)
                if gap < min_gap
                    min_gap = gap
                    min_j   = j
                end
            end
            j_a = min_j
            j_b = (min_j % n_active) + 1   # next channel (wraps around)

            # Channel j_b is terminated.  Channel j_a adopts the midpoint angle.
            f_mid = active_fracs[j_a] + min_gap / 2.0

            # Save the terminated polyline (must have ≥ 2 points to be useful)
            if length(active_pts[j_b]) >= 2
                push!(completed, active_pts[j_b])
            end

            # Remove j_b before updating j_a (indices shift when j_b < j_a)
            deleteat!(active_fracs, j_b)
            deleteat!(active_pts,   j_b)
            # j_a index shifts down by 1 if j_b was before it
            j_a_adj = j_b < j_a ? j_a - 1 : j_a
            active_fracs[j_a_adj] = mod(f_mid, 1.0)
            n_active -= 1
        end

        # ── 4b. Append current level point to each active channel ─────────────
        r = Rs[i]
        z = zs[i]
        for j in 1:n_active
            θ = Float32(2π * active_fracs[j])
            push!(active_pts[j], Vec3(r*cos(θ), r*sin(θ), z))
        end
    end

    # All still-active channels have reached the tip
    all_channels = [completed; filter(ch -> length(ch) >= 2, active_pts)]
    return all_channels
end

# ─────────────────────────────────────────────────────────────
# HELPERS
# ─────────────────────────────────────────────────────────────

"""
    channels_to_sdf(p, channels, d) → Float32

Build the SDF of all cooling channels (union of capsule tubes).
Intended to be subtracted from the spike SDF.

    channel_sdf = p -> channels_to_sdf(p, chs, d)
    spike_with_channels = p -> sdf_subtract(spike_sdf(p), channel_sdf(p))
"""
function channels_to_sdf(p::Vec3, channels::Vector{Vector{Vec3}}, d::Float32)
    r = d / 2f0
    best = Inf32
    for ch in channels
        for i in 1:(length(ch)-1)
            best = min(best, sdf_capsule(p, ch[i], ch[i+1], r))
        end
    end
    return best
end

"""
    coverage_fraction(channels, R_fn, z_base, z_tip, d; n_sample=50_000) → Float64

Monte-Carlo estimate of the fraction of the spike *surface* that lies
within d/2 of at least one channel centerline.
"""
function coverage_fraction(channels, R_fn, z_base::Real, z_tip::Real, d::Real;
                            n_sample::Int=50_000)
    d = Float64(d)
    hits = 0
    for _ in 1:n_sample
        # Uniform sample on the spike surface (rejection sample in z, weight by 2πR)
        z = z_base + rand() * (z_tip - z_base)
        R = Float64(R_fn(z))
        θ = rand() * 2π
        q = Vec3(Float32(R*cos(θ)), Float32(R*sin(θ)), Float32(z))

        # Distance to nearest channel
        dist = minimum(
            minimum(sdf_capsule(q, ch[i], ch[i+1], 0f0) for i in 1:(length(ch)-1))
            for ch in channels
        )
        dist <= d/2 && (hits += 1)
    end
    return hits / n_sample
end

# ─────────────────────────────────────────────────────────────
# QUICK DEMO
# ─────────────────────────────────────────────────────────────

"""Run a quick sanity-check on a linear cone (R = R0 - slope*z)."""
function demo_spike_channels()
    R0    = 50f0   # base radius [mm]
    slope = 5f0    # mm of radius per mm of height
    z_base = 0f0
    z_tip  = R0 / slope   # tip at z=10 mm

    R_fn(z) = R0 - slope * z

    d = 5f0  # channel diameter [mm]

    chs = spike_channels(R_fn, z_base, z_tip, d; n_arc=500)

    println("Channels   : $(length(chs))")
    println("Points each: min=$(minimum(length.(chs)))  max=$(maximum(length.(chs)))")

    cov = coverage_fraction(chs, R_fn, z_base, z_tip, d; n_sample=20_000)
    println("Coverage   : $(round(100*cov, digits=1))%")

    return chs
end
