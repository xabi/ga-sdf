# =============================================================================
# aerospike_throat_loop.jl — Upper CH₄ channel shape deduced from the 3D throat map
#
# The 1D march misses the ridge: gas heats the round throat from two sides. The loop
# therefore reads a fast 3D conduction map of the throat (`throat_sector_map`), and the
# error T_map(z) − T_target moves the temperature requested from a 2D rib model at each
# station. The cheapest (t_hot, r_ch, rib) that reaches it becomes the new profile
# `AerospikeSpec(spike_profile=...)`, shared by the march, the 3D map and the builder.
# Everything outside the window keeps the nominal shape.
# =============================================================================

"""
    ThroatLimits(; t_min_mm=0.7, r_min_mm=0.5, rib_min_mm=0.8, ...)

Bounds of the throat loop. The minimum wall, bore and rib are printing assumptions for
copper, not measured capabilities. The maxima are the nominal shape of the engine.
"""
Base.@kwdef struct ThroatLimits
    t_min_mm::Float64 = 0.7
    r_min_mm::Float64 = 0.5
    rib_min_mm::Float64 = 0.8
    helix_max_deg::Float64 = 79.0
    dp_weight_MPa::Float64 = 0.15 # loss over 10 mm of wall that costs as much as one full metal margin
end

# Shapes found by `solve_throat_cooling` and kept as named options of the engine, chosen with
# `AerospikeSpec(spike_profile=:wall_1mm)`. The default engine uses none of them.
# :wall_1mm keeps the 1.0 mm wall and narrows the channels (1.30 -> 1.08 mm bore) and the ribs
# at the throat. See validation/calculix/THROAT_LOOP.md.
const _SPIKE_PROFILES = (;
    wall_1mm=(;
        z_mm=collect(-4.0:1.0:26.0),
        t_hot_mm=[1.1216, 1.1002, 1.0803, 1.0616, 1.0447, 1.0301, 1.0181, 1.0091, 1.0034, 1.0011,
                  1.0024, 1.0071, 1.0152, 1.0263, 1.0402, 1.0565, 1.0746, 1.0942, 1.1146, 1.1356,
                  1.1564, 1.1778, 1.1982, 1.2173, 1.2351, 1.2512, 1.2658, 1.2794, 1.2917, 1.3026,
                  1.3119],
        r_ch_mm=[0.6783, 0.6724, 0.6661, 0.6611, 0.6582, 0.654, 0.6479, 0.6194, 0.5593, 0.5396,
                 0.5818, 0.6321, 0.6514, 0.6556, 0.6587, 0.6624, 0.6667, 0.6716, 0.6768, 0.6824,
                 0.6883, 0.6935, 0.6977, 0.703, 0.7093, 0.716, 0.723, 0.7288, 0.7357, 0.7433,
                 0.7494],
        helix_deg=[58.7585, 61.2586, 63.6156, 65.8079, 67.773, 69.5022, 71.0468, 73.3048, 76.3496, 77.5656,
                   76.3451, 73.6118, 71.5391, 70.0424, 68.4007, 66.5095, 64.3798, 62.14, 59.7565, 57.3371,
                   54.8705, 52.4407, 49.9194, 47.5795, 45.4797, 43.5509, 41.8266, 40.3531, 38.9173, 37.5945,
                   36.4576]))

"""Centreline of the first upper channel: r, z, angle and radius (mm, rad)."""
function _upper_channel_path(a, z_samps)
    p = a.spec
    c = _aerospike_spike_channel_rz(a, p, z_samps)
    θ = zeros(length(z_samps))
    for i in 2:length(θ)
        ds = hypot(c.r_cs[i] - c.r_cs[i-1], c.z_cs[i] - c.z_cs[i-1])
        β = _aerospike_spike_helix_deg(a, p, 0.5 * (c.z_cs[i] + c.z_cs[i-1]))
        θ[i] = θ[i-1] + tand(β) / (0.5 * (c.r_cs[i] + c.r_cs[i-1])) * ds
    end
    (; r=c.r_cs, z=c.z_cs, θ, r_ch=c.r_rs)
end

# Exact Euclidean distance from (r, z) to the polyline (Rs, zt) and the z-coordinate
# of the closest point on the skin. Using segments avoids the ±ds/2 jump across wall = 0
# that point-only distance produces, which otherwise inflates the finite-difference normal
# and surface area in `solve_solid_conduction` as dx shrinks.
@inline function _polyline_dist_z(r::Float64, z::Float64, zt, Rs, n_hint::Int, half_win::Int)
    d2 = Inf
    best_z = z
    lo = max(1, n_hint - half_win)
    hi = min(length(zt) - 1, n_hint + half_win)
    @inbounds for m in lo:hi
        r1 = Rs[m]; z1 = zt[m]
        dr = Rs[m+1] - r1; dz = zt[m+1] - z1
        t = clamp(((r - r1) * dr + (z - z1) * dz) / (dr * dr + dz * dz), 0.0, 1.0)
        er = r - (r1 + t * dr)
        ez = z - (z1 + t * dz)
        dist2 = er * er + ez * ez
        if dist2 < d2
            d2 = dist2
            best_z = z1 + t * dz
        end
    end
    sqrt(d2), best_z
end

"""
    throat_sector_map(a; dx_mm=0.25, z_mm=(-10, 26), pitches=5, depth_mm=6.5, film_at=:skin)

3D conduction in the hot wall of the spike throat, on a sector a few channels wide with
adiabatic cuts and an adiabatic back. Films come from the sizing `a`, as in
`aerospike_temperature_map`; `film_at=:skin` (default) reads the 1D CH₄ profile at the
nearest skin station (matching the 1D march), while `film_at=:channel` reads it at the
voxel's own `z`. Returns the conduction result, its grid, and the peak skin temperature
`T_K` of each `z_mm` slice in the central pitches, away from the cuts.
"""
function throat_sector_map(a::AerospikeSizing; dx_mm::Real=0.25, z_mm=(-10.0, 26.0),
                           pitches::Int=5, depth_mm::Real=6.5, k_W_mK::Real=a.spec.λ_wall_W_mK,
                           smooth::Bool=false, bin_mm::Real=1.0, film_at::Symbol=:skin)
    film_at in (:skin, :channel) || throw(ArgumentError("expected film_at=:skin or :channel"))
    p = a.spec
    pitch = 2π / p.n_channels
    half = pitches * pitch / 2
    z0, z1 = Float64.(z_mm)
    rs(z) = Float64(_aerospike_spike_r(a, z))
    zt = collect(range(z0 - 2, z1 + 2; length=800))
    Rs = rs.(zt)
    slopes = [hypot(1, (rs(z + .05) - rs(z - .05)) / .1) for z in zt]
    r_hi = maximum(Rs)
    ax(lo, hi) = range(Float32(lo); step=Float32(dx_mm), length=ceil(Int, (hi - lo) / dx_mm) + 1)
    xs = ax((minimum(Rs) - 1.5depth_mm) * cos(half), r_hi + 3dx_mm)
    ys = ax(-r_hi * sin(half) - 2dx_mm, r_hi * sin(half) + 2dx_mm)
    zs = ax(z0 - 2dx_mm, z1 + 2dx_mm)
    dims = (length(xs), length(ys), length(zs))
    g = SparseGrid(dims, xs, ys, zs; bg_value=Float32(3dx_mm))
    path = _upper_channel_path(a, collect(range(z0 - 4, z1 + 6; step=0.4)))
    lat = Lattice()
    # Centre a rib or channel anywhere: the helix sweeps every phase along z.
    for c in 0:p.n_channels-1, i in 1:length(path.r)-1
        θ = path.θ[i] + c * pitch
        abs(rem2pi(θ, RoundNearest)) < half + 0.08 || continue
        q(j) = Vec3(path.r[j] * cos(path.θ[j] + c * pitch), path.r[j] * sin(path.θ[j] + c * pitch), path.z[j])
        add_beam!(lat, q(i), q(i + 1), path.r_ch[i], path.r_ch[i+1]; round_caps=true)
    end
    rasterize_lattice!(g, lat)
    # Continuous signed distance to the revolved wall segments, exact near it.
    solid = SparseGrid(dims, xs, ys, zs; bg_value=Float32(3dx_mm))
    z_skin = film_at === :skin ? ScalarField(solid; bg_value=NaN) : nothing
    k_of(z) = clamp(searchsortedfirst(zt, z), 2, length(zt))
    for k in 1:dims[3]
        z = Float64(zs[k])
        z0 <= z <= z1 || continue
        n = k_of(z)
        rz = rs(z)
        for j in 1:dims[2], i in 1:dims[1]
            r = hypot(Float64(xs[i]), Float64(ys[j]))
            rough = (r - rz) / slopes[n]
            -depth_mm - 1 < rough < 3 || continue
            dist, best_z = _polyline_dist_z(r, z, zt, Rs, n, 160)
            wall = copysign(dist, r - rz)
            gv = Float64(g[i, j, k])
            solid[i, j, k] = Float32(max(wall, -wall - depth_mm, -gv))
            z_skin !== nothing && gv < 0 && (z_skin[i, j, k] = best_z)
        end
    end
    laws = WallLaw[]
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    D_t = 2a.throat_gap_mm * 1e-3
    mach, area = _aerospike_spike_mach(a, p), _aerospike_subsonic_area(a, true)
    zg = range(z0, z1; length=300)
    for z in zg
        s = _aerospike_gas_state(a, p, mach, area, z, true)
        b = [_bartz_film(p, D_t, c_star, s, T) for T in _WALL_T_K]
        push!(laws, WallLaw(Float64.(first.(b)), Float64.(getindex.(b, 2))))
    end
    prof = (smooth ? a.cooling_smooth : a.cooling).fuel_up.profile
    order = sortperm(prof; by=s -> s.z_mm)
    zp = [Float64(prof[i].z_mm) for i in order]
    hc0_p = [Float64(prof[i].h_c / prof[i].jh_factor) for i in order]
    Tc_p = [Float64(prof[i].T_cool_K) for i in order]
    pc_p = [Float64(prof[i].p_Pa) for i in order]
    for z in zg
        h0, Tc, pc = _lin(zp, hc0_p, z), _lin(zp, Tc_p, z), _lin(zp, pc_p, z)
        push!(laws, WallLaw(T -> h0 * jackson_hall_factor(:ch4, pc, Tc, max(T, Tc + 0.5)).factor, Tc))
    end
    n_g = length(zg)
    idx_z(z) = clamp(round(Int, (z - z0) / (z1 - z0) * (n_g - 1)) + 1, 1, n_g)
    sector(q) = q[1] > 0 && abs(atan(q[2], q[1])) < half && z0 <= q[3] <= z1
    function law_at(q, I)
        if g[I...] < 0
            zw = z_skin !== nothing ? z_skin[I...] : NaN
            return n_g + idx_z(isnan(zw) ? Float64(q[3]) : zw)
        end
        z = Float64(q[3])
        r = hypot(Float64(q[1]), Float64(q[2]))
        m = k_of(z)
        r > rs(z) - 1.0 * slopes[m] ? idx_z(z) : 0
    end
    result = solve_solid_conduction(solid, laws, law_at; k_W_mK, region=sector)
    edges = z0:bin_mm:z1
    T = fill(-Inf, length(edges) - 1)
    for w in result.walls
        w.law <= n_g || continue
        q = _voxel_point(solid, w.solid)
        abs(atan(q[2], q[1])) < 0.6half || continue
        b = clamp(floor(Int, (q[3] - z0) / bin_mm) + 1, 1, length(T))
        T[b] = max(T[b], w.T_K)
    end
    (; result, grid=solid, z_mm=collect(edges[1:end-1] .+ bin_mm / 2), T_K=T, T_max_K=maximum(T),
       converged=result.converged)
end

"""Rib model at one station for a trial shape: hot peak (K) and friction per metre of wall."""
function _throat_station(a, st, m_ch, film, t, r, rib)
    p = a.spec
    z = st.z_mm
    rw = _aerospike_spike_r(a, z)
    rc = rw - t - r
    cosβ = p.n_channels * (2r + rib) / (2π * rc)
    cosβ < 1 || return nothing
    β = acosd(cosβ)
    D = 2e-3r
    props = cryo_props(:ch4, st.p_Pa, st.T_cool_K)
    v = m_ch / (props.ρ * π * D^2 / 4)
    Re = reynolds(props.ρ, v, D, props.μ)
    f = colebrook_friction(Re, p.roughness_um * 1e-6 / D)
    κ = curvature_ratio(2e-3r, 2e-3rc / sind(β)^2)
    h = gnielinski(Re, props.Pr, props.k, D) * coil_nusselt_factor(κ) *
        norris_roughness_factor(f, colebrook_friction(Re, 0.0), props.Pr)
    s = solve_channel_wall_2d(; w_eff_m=2e-3π * rw / p.n_channels * cosβ, r_ch_m=1e-3r, t_hot_m=1e-3t,
                              t_cold_m=1e-3p.t_cold_mm, λ_wall=p.λ_wall_W_mK, h_g=st.h_g, T_aw_K=st.T_aw_K,
                              h_c=h, T_cool_K=st.T_cool_K, fluid=:ch4, p_Pa=st.p_Pa, film_model=:fixed_n,
                              bartz_fn=film, nx=16, ny=28)
    dp = f * coil_friction_factor(κ) / D * 0.5 * props.ρ * v^2 / cosβ
    (; T_K=s.T_wall_hot_max_K, dp, β)
end

"""Metal between two neighbouring upper channels, across them (mm)."""
_rib_width(a, z) = (p = a.spec; 2π * (_aerospike_spike_r(a, z) - _aerospike_spike_t_hot(a, p, z) - _aerospike_spike_ch_r(a, p, z)) /
                      p.n_channels * cosd(_aerospike_spike_helix_deg(a, p, z)) - 2_aerospike_spike_ch_r(a, p, z))

"""Cheapest shape whose rib temperature stays below `T_K`; the coldest one if none does.
Using up the whole wall margin, or the whole rib margin, costs as much as
`lim.dp_weight_MPa` lost over 10 mm of wall: thin metal and narrow bores are both used only
when they pay off. A narrow bore also sends CH₄ to the lower branch, hence a low weight."""
function _throat_shape(a, nominal, st, m_ch, film, T_K, lim)
    z = st.z_mm
    t0, r0, b0 = _aerospike_spike_t_hot(nominal, nominal.spec, z), _aerospike_spike_ch_r(nominal, nominal.spec, z), _rib_width(nominal, z)
    ref = _throat_station(a, st, m_ch, film, t0, r0, b0)
    ref.T_K <= T_K && return (; t=t0, r=r0, rib=b0, ref..., T_nominal_K=ref.T_K, reached=true)
    best, best_J = nothing, Inf
    coldest = (; t=t0, r=r0, rib=b0, ref..., T_nominal_K=ref.T_K, reached=false)
    grid(lo, hi) = hi <= lo ? [hi] : collect(range(lo, hi; length=7))
    t_lo, b_lo = min(lim.t_min_mm, t0), min(lim.rib_min_mm, b0)
    used(v, v0, lo) = v0 > lo ? (v0 - v) / (v0 - lo) : 0.0
    for r in grid(lim.r_min_mm, r0), rib in grid(lim.rib_min_mm, b0)
        cold = _throat_station(a, st, m_ch, film, t_lo, r, rib)
        (cold === nothing || cold.β > lim.helix_max_deg) && continue
        cold.T_K < coldest.T_K && (coldest = (; t=t_lo, r, rib, cold..., T_nominal_K=ref.T_K, reached=false))
        cold.T_K > T_K && continue
        lo, hi, s = t_lo, t0, cold
        for _ in 1:5
            t = (lo + hi) / 2
            q = _throat_station(a, st, m_ch, film, t, r, rib)
            q !== nothing && q.T_K <= T_K && q.β <= lim.helix_max_deg ? ((lo, s) = (t, q)) : (hi = t)
        end
        J = 0.01 * (s.dp - ref.dp) / (1e6lim.dp_weight_MPa) + used(lo, t0, t_lo) + used(rib, b0, b_lo)
        J < best_J && ((best, best_J) = ((; t=lo, r, rib, s..., T_nominal_K=ref.T_K, reached=true), J))
    end
    best === nothing ? coldest : best
end

function _smooth_column(z, v, σ)
    [sum(exp(-((z[j] - z[i]) / σ)^2 / 2) * v[j] for j in eachindex(z)) /
     sum(exp(-((z[j] - z[i]) / σ)^2 / 2) for j in eachindex(z)) for i in eachindex(z)]
end

"""
    solve_throat_cooling(spec=AerospikeSpec(); T_target_K, limits=ThroatLimits(),
                         window_mm=(-4, 26), iterations=12, dx_mm=0.4, verbose=true)

Feedback loop from the 3D throat map to the upper channel shape. At each pass the map error
`T(z) − T_target_K` corrects the temperature asked from the rib model, `_throat_shape` picks
wall, bore and rib, the profile is smoothed and tied to the nominal shape at both ends of
the window, and the engine is sized again: pressure losses and the flow shared with the
lower branch follow.

Returns `(; sizing, map, history, reached)`. `reached` means that the map peak inside the
window is within 3 K of the target. The pass with the lowest violation, then the lowest
pressure drop, is kept among the feasible ones. `sizing.feasible` still has to be checked.
"""
function solve_throat_cooling(spec::AerospikeSpec=AerospikeSpec(); T_target_K::Real,
                              limits::ThroatLimits=ThroatLimits(), window_mm=(-4.0, 26.0),
                              iterations::Int=12, dx_mm::Real=0.4, verbose::Bool=true)
    base = _with_aerospike_spec(spec; spike_profile=nothing)
    nominal = size_aerospike_engine(base; verbose=false)
    p = base
    c_star = p.p_c_Pa * nominal.A_throat_mm2 * 1e-6 / nominal.m_dot_tot_kg_s
    D_t = 2nominal.throat_gap_mm * 1e-3
    mach, area = _aerospike_spike_mach(nominal, p), _aerospike_subsonic_area(nominal, true)
    z = collect(range(Float64(window_mm[1]), Float64(window_mm[2]); step=1.0))
    films = map(z) do q
        gas = _aerospike_gas_state(nominal, p, mach, area, q, true)
        T -> (b = _bartz_film(p, D_t, c_star, gas, T); (b.h_g, b.T_aw))
    end
    weight = [clamp(min(q - z[1], z[end] - q) / 3, 0, 1) for q in z]
    weight = @. weight^2 * (3 - 2weight)
    a = nominal
    asked, ceiling, floor_K = zeros(length(z)), zeros(length(z)), fill(300.0, length(z))
    history = NamedTuple[]
    best = nothing
    for k in 0:iterations
        m = throat_sector_map(a; dx_mm, z_mm=(z[1] - 6, z[end] + 6))
        m.converged || error("throat map did not converge")
        inside = findall(q -> z[1] <= q <= z[end], m.z_mm)
        peak = maximum(m.T_K[inside])
        c = a.cooling
        row = (; pass=k, T_max_K=peak, z_peak_mm=m.z_mm[inside[argmax(m.T_K[inside])]],
               dp_MPa=1e-6c.fuel.dp_Pa, split_dn=c.fuel_split_dn, feasible=a.feasible, status=c.fuel.status)
        push!(history, row)
        verbose && (@printf("  passe %d : %.1f K à z=%.1f mm, ΔP %.3f MPa, branche basse %.1f %%, faisable %s\n", k, peak,
                            row.z_peak_mm, row.dp_MPa, 100row.split_dn, row.feasible); flush(stdout))
        score = (max(peak - T_target_K - 3, 0.0) + (a.feasible ? 0.0 : 1e3), row.dp_MPa)
        (best === nothing || score < best.score) && (best = (; score, sizing=a, map=m, pass=k))
        k == iterations && break
        T3 = [_lin(m.z_mm, m.T_K, q) for q in z]
        m_ch = a.m_dot_fuel_kg_s * (1 - c.fuel_split_dn) / p.n_channels
        prof = c.fuel_up.profile
        states = [prof[argmin(i -> abs(prof[i].z_mm - q), eachindex(prof))] for q in z]
        states = [merge(s, (; z_mm=q)) for (s, q) in zip(states, z)]
        # The map error moves the temperature asked from the rib model. Where the bounds
        # already stop the shape, or the nominal shape suffices, asking more would only wind
        # the correction up.
        if k == 0
            asked = [_throat_station(a, s, m_ch, f, _aerospike_spike_t_hot(a, p, q), _aerospike_spike_ch_r(a, p, q),
                                     _rib_width(a, q)).T_K for (q, s, f) in zip(z, states, films)]
            ceiling = fill(Inf, length(z))
        end
        asked = clamp.(asked .- 0.7 .* (T3 .- T_target_K), floor_K, ceiling)
        shapes = Vector{Any}(undef, length(z))
        Threads.@threads for i in eachindex(z)
            shapes[i] = _throat_shape(a, nominal, states[i], m_ch, films[i], asked[i], limits)
        end
        floor_K = [s.reached ? 300.0 : s.T_K for s in shapes]
        ceiling = [s.T_nominal_K for s in shapes]
        nom(f) = [f(nominal, p, q) for q in z]
        blend(v, v0) = v0 .+ weight .* (_smooth_column(z, v, 0.8) .- v0)
        # Half of each move only: the trial shapes are discrete and would make the loop hunt.
        move(v, v0, old) = 0.5 .* old .+ 0.5 .* blend(v, v0)
        now(f) = [f(a, a.spec, q) for q in z]
        t = move([s.t for s in shapes], nom(_aerospike_spike_t_hot), now(_aerospike_spike_t_hot))
        r = move([s.r for s in shapes], nom(_aerospike_spike_ch_r), now(_aerospike_spike_ch_r))
        rib = move([s.rib for s in shapes], [_rib_width(nominal, q) for q in z], [_rib_width(a, q) for q in z])
        # Smoothing three columns apart can pass the helix limit slightly: the rib then widens.
        helix = [min(limits.helix_max_deg, acosd(min(p.n_channels * (2r[i] + rib[i]) / (2π * (_aerospike_spike_r(nominal, z[i]) - t[i] - r[i])), 1.0))) for i in eachindex(z)]
        a = size_aerospike_engine(_with_aerospike_spec(base; spike_profile=(; z_mm=z, t_hot_mm=t, r_ch_mm=r, helix_deg=helix)); verbose=false)
    end
    (; best.sizing, best.map, best.pass, history, reached=best.score[1] == 0.0)
end
