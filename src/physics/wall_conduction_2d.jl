# =============================================================================
# wall_conduction_2d.jl — Steady 2D Finite-Volume Wall Conduction Solvers
#
# Pure-Julia, zero-dependency 2D Cartesian (inter-channel cross-section / fin
# effect) and 2D axisymmetric (r, z) (aerospike sonic cowl lip) finite-volume
# conduction solvers using Jacobi-Preconditioned Conjugate Gradient (PCG).
#
# Curved boundaries (circular channels, teardrop lip torus, Angelino-tilted
# cowl inner wall) use Cauchy normal projection Δs = Δf·|e_f·n| with exact
# normal wall distance d_wall = d_sdf(p_cell), eliminating the +27% staircase
# perimeter bias while keeping the discrete operator symmetric positive-definite.
# =============================================================================

# Sensitivity assumption for LPBF CuCrZr thermal conductivity λ(T) [W/(m·K)]:
# linear decline from 320 (300 K) to 285 (900 K), clamped to [260, 340] W/(m·K).
# (Aged wrought CuCrZr-IG stays near 320–340 W/(m·K) while LPBF/unaged lots can drop.)
@inline _cucrzr_lambda_conservative(T_K::Float64) =
    clamp(320.0 - 35.0 * (T_K - 300.0) / 600.0, 260.0, 340.0)

# Solve a symmetric positive-definite 5-point FV system on an (nx, ny) grid
# where `solid[i, j]` marks active solid cells.
# Equations: aC[i,j]*T[i,j] - aW*T[i-1,j] - aE*T[i+1,j] - aS*T[i,j-1] - aN*T[i,j+1] = rhs[i,j]
function _solve_fv_pcg!(T::Matrix{Float64}, solid::BitMatrix,
                        aC::Matrix{Float64}, aW::Matrix{Float64}, aE::Matrix{Float64},
                        aS::Matrix{Float64}, aN::Matrix{Float64}, rhs::Matrix{Float64};
                        tol::Float64 = 1e-11, maxiter::Int = 4000)
    nx, ny = size(T)
    r  = zeros(Float64, nx, ny)
    z  = zeros(Float64, nx, ny)
    p  = zeros(Float64, nx, ny)
    Ap = zeros(Float64, nx, ny)

    rhs_norm = 0.0
    rz = 0.0
    @inbounds for j in 1:ny, i in 1:nx
        solid[i, j] || continue
        ax = aC[i, j] * T[i, j]
        i > 1  && (ax -= aW[i, j] * T[i - 1, j])
        i < nx && (ax -= aE[i, j] * T[i + 1, j])
        j > 1  && (ax -= aS[i, j] * T[i, j - 1])
        j < ny && (ax -= aN[i, j] * T[i, j + 1])
        ri = rhs[i, j] - ax
        r[i, j] = ri
        zi = ri / aC[i, j]
        z[i, j] = zi
        p[i, j] = zi
        rz += ri * zi
        rhs_norm += rhs[i, j] * rhs[i, j]
    end
    rhs_norm = sqrt(max(rhs_norm, 1e-30))
    iter = 0
    for it in 1:maxiter
        iter = it
        pAp = 0.0
        @inbounds for j in 1:ny, i in 1:nx
            solid[i, j] || continue
            val = aC[i, j] * p[i, j]
            i > 1  && (val -= aW[i, j] * p[i - 1, j])
            i < nx && (val -= aE[i, j] * p[i + 1, j])
            j > 1  && (val -= aS[i, j] * p[i, j - 1])
            j < ny && (val -= aN[i, j] * p[i, j + 1])
            Ap[i, j] = val
            pAp += p[i, j] * val
        end
        pAp <= 1e-30 && break
        α = rz / pAp
        rz_new = 0.0
        r_norm2 = 0.0
        @inbounds for j in 1:ny, i in 1:nx
            solid[i, j] || continue
            T[i, j] += α * p[i, j]
            ri = r[i, j] - α * Ap[i, j]
            r[i, j] = ri
            r_norm2 += ri * ri
            zi = ri / aC[i, j]
            z[i, j] = zi
            rz_new += ri * zi
        end
        sqrt(r_norm2) <= tol * rhs_norm && break
        β = rz_new / max(rz, 1e-30)
        @inbounds for j in 1:ny, i in 1:nx
            solid[i, j] || continue
            p[i, j] = z[i, j] + β * p[i, j]
        end
        rz = rz_new
    end
    iter
end

"""
    solve_channel_wall_2d(; w_eff_m, r_ch_m, t_hot_m, t_cold_m, λ_wall,
                            h_g, T_aw_K, h_c, T_cool_K,
                            fluid=nothing, p_Pa=NaN, supercritical_film=false,
                            bartz_fn=nothing, λ_fn=nothing, nx=48, ny=80) → NamedTuple

Solve steady 2D heat conduction `∇·(λ ∇T) = 0` in one periodic half-cell of a
regeneratively-cooled wall perpendicular to the cooling channel axis:
- `x ∈ [0, w_eff_m / 2]` (channel centerline at `x = 0`, rib centerline at `x = w_eff_m/2`, both symmetric/adiabatic)
- `y ∈ [0, t_hot_m + 2 r_ch_m + t_cold_m]` (hot gas Robin BC at `y = 0`, adiabatic cold wall at `y = H`)
- Circular coolant channel centered at `(0, t_hot_m + r_ch_m)` with radius `r_ch_m`

Uses Cauchy normal projection (`Δs = Δf·|e_f·n|`) and exact radial wall distance on the
circular channel perimeter so total wetted area converges to `π r_ch_m` without staircase bias.
When `supercritical_film=true` (with `fluid` and `p_Pa`), updates local `h_c(T_wc)` around
the channel perimeter with `jackson_hall_factor`. When `bartz_fn` is provided (`T_wg -> (h_g, T_aw)`),
updates local `h_g(T_wg)` along the hot gas face.
"""
function solve_channel_wall_2d(; w_eff_m::Real, r_ch_m::Real, t_hot_m::Real, t_cold_m::Real,
                                 λ_wall::Real, h_g::Real, T_aw_K::Real, h_c::Real, T_cool_K::Real,
                                 fluid::Union{Nothing,Symbol} = nothing,
                                 p_Pa::Real = NaN,
                                 film_model::Symbol = :none,
                                 bartz_fn = nothing,
                                 λ_fn = nothing,
                                 nx::Int = 48, ny::Int = 80)
    w_half = 0.5 * Float64(w_eff_m)
    r_ch   = Float64(r_ch_m)
    t_hot  = Float64(t_hot_m)
    t_cold = Float64(t_cold_m)
    H      = t_hot + 2.0 * r_ch + t_cold
    w_half > r_ch || throw(ArgumentError("solve_channel_wall_2d: half-pitch ($w_half) must exceed channel radius ($r_ch)"))

    dx = w_half / nx
    dy = H / ny
    xs = [(i - 0.5) * dx for i in 1:nx]
    ys = [(j - 0.5) * dy for j in 1:ny]
    y_c = t_hot + r_ch

    solid = BitMatrix(undef, nx, ny)
    d_ch  = Matrix{Float64}(undef, nx, ny)
    @inbounds for j in 1:ny, i in 1:nx
        d = hypot(xs[i], ys[j] - y_c) - r_ch
        d_ch[i, j] = d
        solid[i, j] = d >= 0.0
    end

    # Precompute channel boundary faces on solid cells adjacent to fluid cavity:
    # (i, j, ds_true, d_wall) where ds_true = Δf * |e_f · n_circle|
    ch_faces = NTuple{4, Float64}[]
    ch_idx   = NTuple{2, Int}[]
    d_min_floor = 0.1 * min(dx, dy)
    @inbounds for j in 1:ny, i in 1:nx
        solid[i, j] || continue
        dw = max(d_ch[i, j], d_min_floor)
        # West face (i-1, j)
        if i > 1 && !solid[i - 1, j]
            xf = (i - 1) * dx; yf = ys[j]
            nx_c = xf / max(hypot(xf, yf - y_c), 1e-12)
            push!(ch_idx, (i, j)); push!(ch_faces, (dy * abs(nx_c), dw, xf, yf))
        end
        # East face (i+1, j)
        if i < nx && !solid[i + 1, j]
            xf = i * dx; yf = ys[j]
            nx_c = xf / max(hypot(xf, yf - y_c), 1e-12)
            push!(ch_idx, (i, j)); push!(ch_faces, (dy * abs(nx_c), dw, xf, yf))
        end
        # South face (i, j-1)
        if j > 1 && !solid[i, j - 1]
            xf = xs[i]; yf = (j - 1) * dy
            ny_c = (yf - y_c) / max(hypot(xf, yf - y_c), 1e-12)
            push!(ch_idx, (i, j)); push!(ch_faces, (dx * abs(ny_c), dw, xf, yf))
        end
        # North face (i, j+1)
        if j < ny && !solid[i, j + 1]
            xf = xs[i]; yf = j * dy
            ny_c = (yf - y_c) / max(hypot(xf, yf - y_c), 1e-12)
            push!(ch_idx, (i, j)); push!(ch_faces, (dx * abs(ny_c), dw, xf, yf))
        end
    end

    # Initial uniform guess (1D mean wall temperature)
    R_1d_init = 1.0 / h_g + t_hot / λ_wall + Float64(w_eff_m) / (h_c * π * 2.0 * r_ch)
    q_1d_init = (T_aw_K - T_cool_K) / R_1d_init
    T_init    = Float64(T_cool_K) + 0.5 * q_1d_init * (t_hot / λ_wall + 2.0 * Float64(w_eff_m) / (h_c * π * 2.0 * r_ch))
    T   = fill(T_init, nx, ny)
    λ   = fill(Float64(λ_wall), nx, ny)
    aC  = zeros(Float64, nx, ny)
    aW  = zeros(Float64, nx, ny)
    aE  = zeros(Float64, nx, ny)
    aS  = zeros(Float64, nx, ny)
    aN  = zeros(Float64, nx, ny)
    rhs = zeros(Float64, nx, ny)

    T_wg_hot  = fill(Float64(T_aw_K - q_1d_init / h_g), nx)
    h_g_loc   = fill(Float64(h_g), nx)
    T_aw_loc  = fill(Float64(T_aw_K), nx)
    T_wc_face = fill(Float64(T_cool_K) + 150.0, length(ch_faces))
    h_c_face  = fill(Float64(h_c), length(ch_faces))

    nonlinear = (film_model !== :none && fluid !== nothing && !isnan(p_Pa)) ||
                bartz_fn !== nothing || λ_fn !== nothing
    n_outer = nonlinear ? 25 : 1

    for outer in 1:n_outer
        if λ_fn !== nothing
            @inbounds for j in 1:ny, i in 1:nx
                solid[i, j] && (λ[i, j] = Float64(λ_fn(T[i, j])))
            end
        end
        if bartz_fn !== nothing
            for i in 1:nx
                hg_i, Taw_i = bartz_fn(T_wg_hot[i])
                h_g_loc[i] = hg_i; T_aw_loc[i] = Taw_i
            end
        end
        if film_model !== :none && fluid !== nothing && !isnan(p_Pa)
            for k in eachindex(ch_faces)
                jh = jackson_hall_factor(fluid, p_Pa, T_cool_K, T_wc_face[k]; variant = film_model).factor
                h_c_face[k] = Float64(h_c) * jh
            end
        end

        fill!(aC, 0.0); fill!(aW, 0.0); fill!(aE, 0.0); fill!(aS, 0.0); fill!(aN, 0.0); fill!(rhs, 0.0)
        # Interior conduction conductances (harmonic mean λ)
        @inbounds for j in 1:ny, i in 1:nx
            solid[i, j] || continue
            λij = λ[i, j]
            if i > 1 && solid[i - 1, j]
                λf = 2.0 * λij * λ[i - 1, j] / (λij + λ[i - 1, j])
                g = λf * dy / dx
                aW[i, j] = g; aC[i, j] += g
            end
            if i < nx && solid[i + 1, j]
                λf = 2.0 * λij * λ[i + 1, j] / (λij + λ[i + 1, j])
                g = λf * dy / dx
                aE[i, j] = g; aC[i, j] += g
            end
            if j > 1 && solid[i, j - 1]
                λf = 2.0 * λij * λ[i, j - 1] / (λij + λ[i, j - 1])
                g = λf * dx / dy
                aS[i, j] = g; aC[i, j] += g
            end
            if j < ny && solid[i, j + 1]
                λf = 2.0 * λij * λ[i, j + 1] / (λij + λ[i, j + 1])
                g = λf * dx / dy
                aN[i, j] = g; aC[i, j] += g
            end
            # Hot gas Robin BC on y = 0 (j == 1)
            if j == 1
                g_hot = dx / (0.5 * dy / λij + 1.0 / h_g_loc[i])
                aC[i, 1] += g_hot
                rhs[i, 1] += g_hot * T_aw_loc[i]
            end
        end
        # Coolant channel Robin BC on curved boundary faces
        @inbounds for k in eachindex(ch_faces)
            i, j = ch_idx[k]
            ds_t, dw, _, _ = ch_faces[k]
            g_c = ds_t / (dw / λ[i, j] + 1.0 / h_c_face[k])
            aC[i, j] += g_c
            rhs[i, j] += g_c * Float64(T_cool_K)
        end

        _solve_fv_pcg!(T, solid, aC, aW, aE, aS, aN, rhs)

        # Update surface temperatures T_wg_hot and T_wc_face (with under-relaxation for nonlinear loop)
        max_dT = 0.0
        @inbounds for i in 1:nx
            g_hot = dx / (0.5 * dy / λ[i, 1] + 1.0 / h_g_loc[i])
            q_i   = g_hot * (T_aw_loc[i] - T[i, 1]) / dx
            T_new = T_aw_loc[i] - q_i / h_g_loc[i]
            max_dT = max(max_dT, abs(T_new - T_wg_hot[i]))
            T_wg_hot[i] = outer == 1 ? T_new : 0.6 * T_new + 0.4 * T_wg_hot[i]
        end
        @inbounds for k in eachindex(ch_faces)
            i, j = ch_idx[k]
            ds_t, dw, _, _ = ch_faces[k]
            q_f   = (T[i, j] - Float64(T_cool_K)) / (dw / λ[i, j] + 1.0 / h_c_face[k])
            T_new = Float64(T_cool_K) + q_f / h_c_face[k]
            max_dT = max(max_dT, abs(T_new - T_wc_face[k]))
            T_wc_face[k] = outer == 1 ? T_new : 0.6 * T_new + 0.4 * T_wc_face[k]
        end
        nonlinear && max_dT < 1e-2 && break
    end

    # Post-process exact surface temperatures, fluxes, energy balance & 1D comparison
    Q_hot = 0.0; q_hot_max = 0.0
    @inbounds for i in 1:nx
        g_hot = dx / (0.5 * dy / λ[i, 1] + 1.0 / h_g_loc[i])
        q_i   = g_hot * (T_aw_loc[i] - T[i, 1]) / dx
        T_wg_hot[i] = T_aw_loc[i] - q_i / h_g_loc[i]
        Q_hot += q_i * dx
        q_hot_max = max(q_hot_max, q_i)
    end
    Q_cool = 0.0; S_ch = 0.0; T_wc_sum = 0.0; T_wc_max = -Inf; hc_sum = 0.0
    @inbounds for k in eachindex(ch_faces)
        i, j = ch_idx[k]
        ds_t, dw, _, _ = ch_faces[k]
        q_f = (T[i, j] - Float64(T_cool_K)) / (dw / λ[i, j] + 1.0 / h_c_face[k])
        T_wc_face[k] = Float64(T_cool_K) + q_f / h_c_face[k]
        Q_cool   += q_f * ds_t
        S_ch     += ds_t
        T_wc_sum += T_wc_face[k] * ds_t
        hc_sum   += h_c_face[k] * ds_t
        T_wc_max  = max(T_wc_max, T_wc_face[k])
    end

    q_hot_mean = Q_hot / w_half
    T_wg_mean  = mean(T_wg_hot)
    T_wg_max   = maximum(T_wg_hot)
    T_wg_min   = minimum(T_wg_hot)
    T_wc_mean  = T_wc_sum / max(S_ch, 1e-12)
    hc_mean    = hc_sum / max(S_ch, 1e-12)
    hg_mean    = mean(h_g_loc)

    # Effective 2D wall+coolant thermal resistance (per unit hot-wall area) vs 1D model
    R_wall_cool_2d = (T_wg_max - Float64(T_cool_K)) / max(q_hot_mean, 1e-12)
    R_wall_cool_1d = t_hot / Float64(λ_wall) + Float64(w_eff_m) / (hc_mean * π * 2.0 * r_ch)
    # 1D reference using the same converged mean h_g and mean h_c
    q_1d = (mean(T_aw_loc) - Float64(T_cool_K)) / (1.0 / hg_mean + R_wall_cool_1d)
    T_1d_hot = mean(T_aw_loc) - q_1d / hg_mean

    (; T_wall_hot_max_K = T_wg_max,
       T_wall_hot_min_K = T_wg_min,
       T_wall_hot_mean_K = T_wg_mean,
       T_wall_cold_max_K = T_wc_max,
       T_wall_cold_mean_K = T_wc_mean,
       T_1d_hot_K = T_1d_hot,
       dT_2d_vs_1d_K = T_wg_max - T_1d_hot,
       q_hot_mean_MW_m2 = q_hot_mean * 1e-6,
       q_hot_max_MW_m2 = q_hot_max * 1e-6,
       h_c_mean = hc_mean,
       perim_ratio = S_ch / (π * r_ch),
       Q_balance_rel = abs(Q_hot - Q_cool) / max(abs(Q_hot), 1e-12),
       R_wall_cool_2d, R_wall_cool_1d,
       T_field = T, solid, xs, ys)
end

# 2D -Z teardrop SDF in Float64 matching `_sdf_teardrop_2d_negz` in aerospike_engine.jl
@inline function _sdf_teardrop_negz_f64(u::Float64, v::Float64, rm::Float64)
    sinθ = sin(deg2rad(48.0))
    cosθ = cos(deg2rad(48.0))
    vn = -v
    d_circ = hypot(u, vn) - rm
    d_roof = max(abs(u) * sinθ + vn * cosθ - rm, rm * cosθ - vn)
    min(d_circ, d_roof)
end

"""
    solve_cowl_lip_2d(a::AerospikeSizing; z_top_mm=16.0, dz_mm=0.15, dr_mm=0.15,
                      z_bot_mm=nothing, z_lip_ring_mm=nothing, r_lip_ring_mm=nothing,
                      r_lip_center_mm=nothing, film_model=:fixed_n, rough_htc=true,
                      λ_fn=nothing, torus_v_mode=:min, plume_frac=0.25,
                      outer_lip_flux_frac=0.0) → NamedTuple

Solve steady 2D axisymmetric `(r, z)` heat conduction in the aerospike outer cowl
near the blunt cooled sonic lip (`z ∈ [z_bot_mm, z_top_mm]`, `r ∈ [R_e, R_cowl_out]`):
- Exact inner hot-gas profile `_aerospike_cowl_in_r(a, z)` for `z ≥ 0` with local Bartz
  `h_g(z, T_wg)`
- Blunt outer nose (`z ∈ [z_bot_mm, 0]`, `r ≥ R_e`) with external plume/recirculation
  heating `plume_frac × h_g(z = 0)` on the vertical inner cylinder `r = R_e` and bottom
  face `z = z_bot_mm` (`r ≤ R_e + 4 mm`)
- Exact `-Z` 48° teardrop LOX lip distribution torus (`_aerospike_lip_geom`), cooled at
  the periodic swirled torus velocity (`torus_v_mode = :min` audits the worst azimuthal
  point just upstream of each tangential jet; `:avg` uses sector average; `:stagnant`
  sets `v = 0.5 m/s` for comparison)
- Axisymmetric equivalent of the `N_cowl` helical UP channels above `z = 0`, using
  exact `spec.t_hot_mm` (zero hidden offset) and Norris LPBF roughness (`rough_htc=true`)
  or smooth-tube Gnielinski (`rough_htc=false`).
"""
function solve_cowl_lip_2d(a::AerospikeSizing;
                           z_top_mm::Real = 16.0,
                           dz_mm::Real = 0.15,
                           dr_mm::Real = 0.15,
                           z_bot_mm::Union{Nothing,Real} = nothing,
                           z_lip_ring_mm::Union{Nothing,Real} = nothing,
                           r_lip_ring_mm::Union{Nothing,Real} = nothing,
                           r_lip_center_mm::Union{Nothing,Real} = nothing,
                           film_model::Symbol = :fixed_n,
                           rough_htc::Bool = true,
                           λ_fn = nothing,
                           torus_v_mode::Symbol = :min,
                           plume_frac::Float64 = 0.25,
                           outer_lip_flux_frac::Float64 = 0.0)
    p  = a.spec
    lg = _aerospike_lip_geom(a, p)
    R_e      = a.R_e_mm
    R_out    = a.R_cowl_out_mm
    z_top    = Float64(z_top_mm)
    z_bot    = z_bot_mm === nothing ? lg.z_bot : Float64(z_bot_mm)
    z_lip    = z_lip_ring_mm === nothing ? lg.z_lip : Float64(z_lip_ring_mm)
    r_lip    = r_lip_ring_mm === nothing ? lg.r_tor : Float64(r_lip_ring_mm)
    r_lip_c  = r_lip_center_mm === nothing ? lg.r_lip_c : Float64(r_lip_center_mm)
    z_tor_tip = z_lip - r_lip / cos(deg2rad(48.0))
    tip_to_torus_mm = hypot(r_lip_c - R_e, z_lip) - r_lip

    # Minimum solid wall around the lip torus (inner cowl, vertical r=R_e, bottom z=z_bot)
    d_in_cowl = minimum(hypot(_aerospike_cowl_in_r(a, z) - r_lip_c, z - z_lip)
                        for z in range(0.0, 15.0; length = 601)) - r_lip
    d_vert_bl = (r_lip_c - R_e) - r_lip
    d_bot_bl  = z_tor_tip - z_bot
    t_min_mm  = min(d_in_cowl, d_vert_bl, d_bot_bl)
    σ_hoop_MPa = (p.p_ox_cool_in_Pa * r_lip / max(t_min_mm, 0.1)) * 1e-6

    # Gas & coolant reference states near the lip from `a.cooling` (rough or smooth!)
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    D_t    = 2.0 * a.throat_gap_mm * 1e-3
    spike_mach = _aerospike_spike_mach(a, p)
    area_cw    = _aerospike_subsonic_area(a, false)
    gas_cw(z)  = _aerospike_gas_state(a, p, spike_mach, area_cw, max(z, 0.0), false)

    ox_loop = rough_htc ? a.cooling.ox : a.cooling_smooth.ox
    ox_prof = ox_loop.profile
    ox_zs   = [s.z_mm for s in ox_prof]
    ox_Tc   = [s.T_cool_K for s in ox_prof]
    ox_p    = [s.p_Pa for s in ox_prof]
    # Base Gnielinski × Dean (× Norris if rough_htc) along z (strip any previous jh_factor)
    ox_hc0  = [s.h_c / get(s, :jh_factor, 1.0) for s in ox_prof]

    # Lip distribution torus base h_c from periodic tangential swirl balance
    p_lip0  = ox_p[1]
    T_lip0  = ox_Tc[1]
    ls      = a.cooling.lip_swirl
    v_tor_used = torus_v_mode === :min ? ls.v_min_m_s :
                 torus_v_mode === :avg ? ls.v_avg_m_s :
                 torus_v_mode === :stagnant ? 0.5 : ls.v_min_m_s
    h_c_tor_base = if torus_v_mode === :min
        rough_htc ? ls.h_c_min_rough : ls.h_c_min_smooth
    elseif torus_v_mode === :avg
        rough_htc ? ls.h_c_avg_rough : ls.h_c_avg_smooth
    else
        pr_lip = cryo_props(:o2, p_lip0, T_lip0)
        D_tor  = 2.0 * r_lip * 1e-3
        Re_tor = reynolds(pr_lip.ρ, max(v_tor_used, 0.1), D_tor, pr_lip.μ)
        κ_tor  = curvature_ratio(D_tor, 2.0 * r_lip_c * 1e-3)
        h_s = gnielinski(Re_tor, pr_lip.Pr, pr_lip.k, D_tor) * coil_nusselt_factor(κ_tor)
        if rough_htc
            ε = p.roughness_um * 1e-6
            h_s * norris_roughness_factor(colebrook_friction(Re_tor, ε / D_tor),
                                          colebrook_friction(Re_tor, 0.0), pr_lip.Pr)
        else
            h_s
        end
    end

    # Grid in meters
    r_lo_m = (R_e - 0.5) * 1e-3
    r_hi_m = R_out * 1e-3
    z_lo_m = z_bot * 1e-3
    z_hi_m = z_top * 1e-3
    nr = max(round(Int, (r_hi_m - r_lo_m) / (dr_mm * 1e-3)), 40)
    nz = max(round(Int, (z_hi_m - z_lo_m) / (dz_mm * 1e-3)), 40)
    dr = (r_hi_m - r_lo_m) / nr
    dz = (z_hi_m - z_lo_m) / nz
    rs = [r_lo_m + (i - 0.5) * dr for i in 1:nr]
    zs = [z_lo_m + (j - 0.5) * dz for j in 1:nz]

    # Tabulate inner cowl profile & channel centerline along zs (exact spec.t_hot_mm, no +0.35!)
    # `f_wet_tot_z = π D_ch / w_eff` is the total helical wetted area per unit meridional hot-wall area.
    # Because an axisymmetric void slot disconnects the outer backing shell from the hot wall,
    # splitting 80 % onto the inner (hot-wall) face and 20 % onto the outer face is an explicit
    # calibration against `solve_channel_wall_2d` (50/50 leaves the hot wall above the lip around
    # ~1 050 K because the outer slot face carries no rib conduction in 2D axisymmetric; 80/20
    # matches `solve_channel_wall_2d` at z = 14 mm to ~1 %, audited by unit test).
    r_in_z      = Vector{Float64}(undef, nz)
    sl_in_z     = Vector{Float64}(undef, nz)
    r_ch_c_z    = Vector{Float64}(undef, nz)
    r_ch_r_z    = Vector{Float64}(undef, nz)
    f_wet_tot_z = Vector{Float64}(undef, nz)
    for j in 1:nz
        zm = zs[j] * 1e3
        rc = _aerospike_cowl_in_r(a, zm)
        eps = 0.05
        sl = zm <= 0.0 ? 0.0 :
             (_aerospike_cowl_in_r(a, zm + eps) - _aerospike_cowl_in_r(a, max(zm - eps, 0.0))) /
             max((zm + eps) - max(zm - eps, 0.0), 1e-4)
        sec_c = sqrt(1.0 + sl * sl)
        rch = _aerospike_cowl_ch_r(p, max(zm, 0.0))
        β   = _aerospike_cowl_helix_deg(p, max(zm, 0.0))
        w_eff = (2π * rc / p.n_cowl_channels) * cosd(β)
        r_in_z[j]      = rc * 1e-3
        sl_in_z[j]     = sl
        r_ch_c_z[j]    = (rc + (p.t_hot_mm + rch) * sec_c) * 1e-3
        r_ch_r_z[j]    = rch * 1e-3
        f_wet_tot_z[j] = π * 2.0 * rch / w_eff
    end

    # Classify cells: 0 = solid, 1 = hot gas (z >= 0) / plume (z < 0, r < R_e), 2 = lip torus, 3 = helical UP slot
    cell_type = zeros(Int8, nr, nz)
    d_gas     = Matrix{Float64}(undef, nr, nz)
    d_cool    = Matrix{Float64}(undef, nr, nz)
    solid     = BitMatrix(undef, nr, nz)

    @inbounds for j in 1:nz, i in 1:nr
        r_mm = rs[i] * 1e3; z_mm = zs[j] * 1e3
        sec_c = sqrt(1.0 + sl_in_z[j]^2)
        dg = (rs[i] - r_in_z[j]) / sec_c
        d_gas[i, j] = dg
        if dg < 0.0
            cell_type[i, j] = 1
            d_cool[i, j] = 1.0
            solid[i, j] = false
            continue
        end
        dtor = _sdf_teardrop_negz_f64(r_mm - r_lip_c, z_mm - z_lip, r_lip) * 1e-3
        dch  = z_mm >= 0.5 ? (abs(rs[i] - r_ch_c_z[j]) - r_ch_r_z[j]) / sec_c :
                             hypot(rs[i] - r_ch_c_z[j], (z_mm - 0.5) * 1e-3) - r_ch_r_z[j]
        if dtor < 0.0
            cell_type[i, j] = 2
            d_cool[i, j] = dtor
            solid[i, j] = false
        elseif dch < 0.0
            cell_type[i, j] = 3
            d_cool[i, j] = dch
            solid[i, j] = false
        else
            cell_type[i, j] = 0
            d_cool[i, j] = min(dtor, dch)
            solid[i, j] = true
        end
    end

    # Collect hot-gas & plume boundary faces + coolant boundary faces with Cauchy axisymmetric areas!
    # Hot face: (i, j), (area_m2, d_wall_m, z_mm, r_mm, flux_scale)
    hot_idx   = NTuple{2, Int}[]
    hot_data  = NTuple{5, Float64}[]
    # Cool face: (i, j), (area_eff_m2, d_wall_m, T_cool, p_Pa, h_c_base)
    cool_idx  = NTuple{2, Int}[]
    cool_data = NTuple{5, Float64}[]

    d_min_floor = 0.1 * min(dr, dz)
    @inbounds for j in 1:nz, i in 1:nr
        solid[i, j] || continue
        dg_c = max(d_gas[i, j], d_min_floor)
        dc_c = max(d_cool[i, j], d_min_floor)
        sec_c = sqrt(1.0 + sl_in_z[j]^2)
        nr_g = 1.0 / sec_c
        nz_g = -sl_in_z[j] / sec_c

        for (di, dj, is_rface) in ((-1, 0, true), (1, 0, true), (0, -1, false), (0, 1, false))
            ni, nj = i + di, j + dj
            (1 <= ni <= nr && 1 <= nj <= nz) || continue
            ct = cell_type[ni, nj]
            ct == 0 && continue
            rf = is_rface ? (r_lo_m + (i - 0.5 + 0.5 * di) * dr) : rs[i]
            zf = is_rface ? zs[j] : (z_lo_m + (j - 0.5 + 0.5 * dj) * dz)
            df = is_rface ? dz : dr
            if ct == 1
                z_f_mm = zf * 1e3
                if z_f_mm >= 0.0
                    proj = is_rface ? abs(nr_g) : abs(nz_g)
                    area = 2π * rf * df * max(proj, 0.05)
                    push!(hot_idx, (i, j))
                    push!(hot_data, (area, dg_c, z_f_mm, rf * 1e3, 1.0))
                elseif plume_frac > 0.0
                    # Vertical cylindrical nose face at r = R_e below z = 0: plume/recirculation heating
                    area = 2π * rf * df
                    push!(hot_idx, (i, j))
                    push!(hot_data, (area, dg_c, 0.0, rf * 1e3, plume_frac))
                end
            elseif ct == 2
                rm = rf * 1e3; zm = zf * 1e3; h_fd = 1e-3
                gr = (_sdf_teardrop_negz_f64(rm + h_fd - r_lip_c, zm - z_lip, r_lip) -
                      _sdf_teardrop_negz_f64(rm - h_fd - r_lip_c, zm - z_lip, r_lip)) / (2 * h_fd)
                gz = (_sdf_teardrop_negz_f64(rm - r_lip_c, zm + h_fd - z_lip, r_lip) -
                      _sdf_teardrop_negz_f64(rm - r_lip_c, zm - h_fd - z_lip, r_lip)) / (2 * h_fd)
                gn = max(hypot(gr, gz), 1e-9)
                proj = is_rface ? abs(gr / gn) : abs(gz / gn)
                area = 2π * rf * df * max(proj, 0.05)
                push!(cool_idx, (i, j))
                push!(cool_data, (area, dc_c, T_lip0, p_lip0, h_c_tor_base))
            elseif ct == 3
                proj = is_rface ? abs(nr_g) : abs(nz_g)
                w_side = rs[i] < r_ch_c_z[j] ? 0.80 : 0.20
                area = 2π * rf * df * max(proj, 0.05) * (w_side * f_wet_tot_z[j])
                zm = clamp(zf * 1e3, first(ox_zs), last(ox_zs))
                Tc = _lin(ox_zs, ox_Tc, zm)
                pp = _lin(ox_zs, ox_p,  zm)
                hc = _lin(ox_zs, ox_hc0, zm)
                push!(cool_idx, (i, j))
                push!(cool_data, (area, dc_c, Tc, pp, hc))
            end
        end
        # Bottom face of blunt lip nose (z = z_bot, j == 1): plume/recirculation heating near R_e
        bot_frac = max(plume_frac, outer_lip_flux_frac)
        if bot_frac > 0.0 && j == 1 && (rs[i] * 1e3) <= R_e + 4.0
            area = 2π * rs[i] * dr
            push!(hot_idx, (i, j))
            push!(hot_data, (area, 0.5 * dz, 0.0, rs[i] * 1e3, bot_frac))
        end
    end

    # Precompute gas states on all hot faces
    hot_gas = [gas_cw(d[3]) for d in hot_data]

    T   = fill(500.0, nr, nz)
    λ   = fill(p.λ_wall_W_mK, nr, nz)
    aC  = zeros(Float64, nr, nz)
    aW  = zeros(Float64, nr, nz)
    aE  = zeros(Float64, nr, nz)
    aS  = zeros(Float64, nr, nz)
    aN  = zeros(Float64, nr, nz)
    rhs = zeros(Float64, nr, nz)

    T_wg_f  = fill(750.0, length(hot_data))
    h_g_f   = Vector{Float64}(undef, length(hot_data))
    T_aw_f  = Vector{Float64}(undef, length(hot_data))
    T_wc_f  = fill(450.0, length(cool_data))
    h_c_f   = [d[5] for d in cool_data]

    for outer in 1:30
        if λ_fn !== nothing
            @inbounds for j in 1:nz, i in 1:nr
                solid[i, j] && (λ[i, j] = Float64(λ_fn(T[i, j])))
            end
        end
        for k in eachindex(hot_data)
            g_k = hot_gas[k]
            f_sc = hot_data[k][5]
            hg, Taw, _ = bartz_htc_local(p.p_c_Pa, D_t, c_star, p.mu_g, p.cp_g,
                                         p.Pr_g, p.T_c_K, p.γ_gas;
                                         area_ratio = g_k.area_ratio, M = g_k.M, T_wall_K = T_wg_f[k])
            h_g_f[k] = hg * f_sc; T_aw_f[k] = Taw
        end
        if film_model !== :none
            for k in eachindex(cool_data)
                _, _, Tc, pp, hc0 = cool_data[k]
                h_c_f[k] = hc0 * jackson_hall_factor(:o2, pp, Tc, T_wc_f[k]; variant = film_model).factor
            end
        end

        fill!(aC, 0.0); fill!(aW, 0.0); fill!(aE, 0.0); fill!(aS, 0.0); fill!(aN, 0.0); fill!(rhs, 0.0)
        # Axisymmetric interior conductances: 2π r_face λ_face Δf / Δn
        @inbounds for j in 1:nz, i in 1:nr
            solid[i, j] || continue
            λij = λ[i, j]
            if i > 1 && solid[i - 1, j]
                rf = r_lo_m + (i - 1) * dr
                λf = 2.0 * λij * λ[i - 1, j] / (λij + λ[i - 1, j])
                g  = 2π * rf * λf * dz / dr
                aW[i, j] = g; aC[i, j] += g
            end
            if i < nr && solid[i + 1, j]
                rf = r_lo_m + i * dr
                λf = 2.0 * λij * λ[i + 1, j] / (λij + λ[i + 1, j])
                g  = 2π * rf * λf * dz / dr
                aE[i, j] = g; aC[i, j] += g
            end
            if j > 1 && solid[i, j - 1]
                λf = 2.0 * λij * λ[i, j - 1] / (λij + λ[i, j - 1])
                g  = 2π * rs[i] * λf * dr / dz
                aS[i, j] = g; aC[i, j] += g
            end
            if j < nz && solid[i, j + 1]
                λf = 2.0 * λij * λ[i, j + 1] / (λij + λ[i, j + 1])
                g  = 2π * rs[i] * λf * dr / dz
                aN[i, j] = g; aC[i, j] += g
            end
        end
        @inbounds for k in eachindex(hot_data)
            i, j = hot_idx[k]
            area, dw, _, _, _ = hot_data[k]
            g_h = area / (dw / λ[i, j] + 1.0 / h_g_f[k])
            aC[i, j]  += g_h
            rhs[i, j] += g_h * T_aw_f[k]
        end
        @inbounds for k in eachindex(cool_data)
            i, j = cool_idx[k]
            area, dw, Tc, _, _ = cool_data[k]
            g_c = area / (dw / λ[i, j] + 1.0 / h_c_f[k])
            aC[i, j]  += g_c
            rhs[i, j] += g_c * Tc
        end

        _solve_fv_pcg!(T, solid, aC, aW, aE, aS, aN, rhs)

        max_dT = 0.0
        @inbounds for k in eachindex(hot_data)
            i, j = hot_idx[k]
            _, dw, _, _, _ = hot_data[k]
            q_k   = (T_aw_f[k] - T[i, j]) / (dw / λ[i, j] + 1.0 / h_g_f[k])
            T_new = T_aw_f[k] - q_k / h_g_f[k]
            max_dT = max(max_dT, abs(T_new - T_wg_f[k]))
            T_wg_f[k] = outer == 1 ? T_new : 0.6 * T_new + 0.4 * T_wg_f[k]
        end
        @inbounds for k in eachindex(cool_data)
            i, j = cool_idx[k]
            _, dw, Tc, _, _ = cool_data[k]
            q_k   = (T[i, j] - Tc) / (dw / λ[i, j] + 1.0 / h_c_f[k])
            T_new = Tc + q_k / h_c_f[k]
            max_dT = max(max_dT, abs(T_new - T_wc_f[k]))
            T_wc_f[k] = outer == 1 ? T_new : 0.6 * T_new + 0.4 * T_wc_f[k]
        end
        max_dT < 1e-2 && break
    end

    # Post-process lip temperatures, peak flux, and global energy balance
    Q_in = 0.0; T_wh_max = -Inf; z_pk = 0.0; r_pk = 0.0; q_max = 0.0
    T_tip_max = -Inf
    @inbounds for k in eachindex(hot_data)
        i, j = hot_idx[k]
        area, dw, z_mm, r_mm, _ = hot_data[k]
        q_k = (T_aw_f[k] - T[i, j]) / (dw / λ[i, j] + 1.0 / h_g_f[k])
        Tw  = T_aw_f[k] - q_k / h_g_f[k]
        Q_in += q_k * area
        q_max = max(q_max, q_k)
        if Tw > T_wh_max
            T_wh_max = Tw; z_pk = z_mm; r_pk = r_mm
        end
        z_mm <= 1.0 && (T_tip_max = max(T_tip_max, Tw))
    end
    Q_out = 0.0; T_wc_max = -Inf
    @inbounds for k in eachindex(cool_data)
        i, j = cool_idx[k]
        area, dw, Tc, _, _ = cool_data[k]
        q_k = (T[i, j] - Tc) / (dw / λ[i, j] + 1.0 / h_c_f[k])
        Twc = Tc + q_k / h_c_f[k]
        Q_out += q_k * area
        T_wc_max = max(T_wc_max, Twc)
    end

    (; T_wall_hot_max_K = T_wh_max,
       T_lip_tip_K = T_tip_max,
       z_peak_mm = z_pk,
       r_peak_mm = r_pk,
       T_wall_cold_max_K = T_wc_max,
       q_max_MW_m2 = q_max * 1e-6,
       Q_in_W = Q_in,
       Q_out_W = Q_out,
       Q_balance_rel = abs(Q_in - Q_out) / max(abs(Q_in), 1e-12),
       z_torus_tip_mm = z_tor_tip,
       tip_to_torus_mm = tip_to_torus_mm,
       t_min_mm = t_min_mm,
       σ_hoop_MPa = σ_hoop_MPa,
       v_torus_used = v_tor_used,
       h_c_torus_base = h_c_tor_base,
       T_field = T, solid, cell_type, rs, zs)
end

# Distance from (r_mm, z_mm) to a variable-radius piecewise-linear channel centerline
function _polyline_channel_sdf_mm(r_mm::Float64, z_mm::Float64, r_cs, z_cs, r_rs)
    dmin = Inf
    @inbounds for i in 1:(length(r_cs) - 1)
        ax, ay = r_cs[i], z_cs[i]
        bx, by = r_cs[i + 1], z_cs[i + 1]
        dx, dy = bx - ax, by - ay
        l2 = dx * dx + dy * dy
        t  = l2 > 1e-12 ? clamp(((r_mm - ax) * dx + (z_mm - ay) * dy) / l2, 0.0, 1.0) : 0.0
        px = ax + t * dx; py = ay + t * dy
        rr = r_rs[i] * (1.0 - t) + r_rs[i + 1] * t
        d  = hypot(r_mm - px, z_mm - py) - rr
        d < dmin && (dmin = d)
    end
    dmin
end

"""
    solve_spike_ridge_2d(a::AerospikeSizing; z_lo_mm=-10.0, z_hi_mm=24.0,
                         dr_mm=0.12, dz_mm=0.12, film_model=:fixed_n, rough_htc=true,
                         λ_fn=nothing, w_slot_hot=0.85, use_legacy_smoothing=false)
        → NamedTuple

Solve steady 2D axisymmetric `(r, z)` heat conduction around the spike throat ridge
(`z ∈ [z_lo_mm, z_hi_mm]`):
- Exact spike outer hot wall `_aerospike_spike_r(a, z)` (including the `C¹` circular
  throat arc `r_spike_throat_fillet_mm`, or sharp corner when `0.0`)
- Exact as-built CH₄ upper channel centerline `_aerospike_spike_channel_rz` (exact 2D
  inward normal offset, or legacy 4-pass `r_sm` smoothing when `use_legacy_smoothing=true`)
- Exact 2D signed distance to the curved spike wall and channel, with hot-side slot
  classification (`d_gas < t_hot(z) + r_ch(z)`) and `w_slot_hot / (1 - w_slot_hot)`
  calibrated against `solve_channel_wall_2d` (audited by unit test).

Detects two-sided corner/ridge overheating missed by 1D marches and planar 2D rib slices.
"""
function solve_spike_ridge_2d(a::AerospikeSizing;
                              z_lo_mm::Real = -10.0,
                              z_hi_mm::Real = 24.0,
                              dr_mm::Real = 0.12,
                              dz_mm::Real = 0.12,
                              film_model::Symbol = :fixed_n,
                              rough_htc::Bool = true,
                              λ_fn = nothing,
                              w_slot_hot::Float64 = 0.85,
                              use_legacy_smoothing::Bool = false)
    p = a.spec
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    D_t    = 2.0 * a.throat_gap_mm * 1e-3
    spike_mach = _aerospike_spike_mach(a, p)
    area_sp    = _aerospike_subsonic_area(a, true)
    gas_sp(z)  = _aerospike_gas_state(a, p, spike_mach, area_sp, z, true)

    z_sp   = _aerospike_spike_split_z(a, p)
    z_samps = collect(range(z_sp, a.z_face_mm + 0.5; length = 140))
    ch_rz  = _aerospike_spike_channel_rz(a, p, z_samps; use_legacy_smoothing)
    r_cs, z_cs, r_rs = ch_rz.r_cs, ch_rz.z_cs, ch_rz.r_rs

    # Exact geometric wall distances on the throat ridge & minimum across the window
    z_lo = Float64(z_lo_mm); z_hi = Float64(z_hi_mm)
    d_at_zt    = _polyline_channel_sdf_mm(_aerospike_spike_r(a, a.z_throat_in_mm), a.z_throat_in_mm, r_cs, z_cs, r_rs)
    d_at_crest = _polyline_channel_sdf_mm(_aerospike_spike_r(a, a.z_throat_crest_mm), a.z_throat_crest_mm, r_cs, z_cs, r_rs)
    d_ridge_mm = max(d_at_zt, d_at_crest)
    d_wall_min = minimum(_polyline_channel_sdf_mm(_aerospike_spike_r(a, z), z, r_cs, z_cs, r_rs)
                         for z in range(z_lo, z_hi; length = 401))

    # Pressure containment checks across the minimum throat wall at p_fuel_cool_in_Pa:
    # thin-cylinder hoop stress p·r_ch/t_min + clamped-plate bending 0.5·p·(2 r_ch / t_min)²
    r_ch_th    = _aerospike_spike_ch_r(a, p, a.z_throat_in_mm)
    t_eff_mm   = max(d_wall_min, 0.1)
    σ_hoop_MPa = (p.p_fuel_cool_in_Pa * r_ch_th / t_eff_mm) * 1e-6
    σ_bend_MPa = (0.5 * p.p_fuel_cool_in_Pa * (2.0 * r_ch_th / t_eff_mm)^2) * 1e-6

    fu_loop = rough_htc ? a.cooling.fuel_up : a.cooling_smooth.fuel_up
    fu_prof = fu_loop.profile
    fu_zs   = [s.z_mm for s in fu_prof]
    fu_Tc   = [s.T_cool_K for s in fu_prof]
    fu_p    = [s.p_Pa for s in fu_prof]
    fu_hc0  = [s.h_c / get(s, :jh_factor, 1.0) for s in fu_prof]

    # Radial span generously covers z_lo (spike narrows toward -Z) up to r_crest + margin
    r_wall_lo = min(_aerospike_spike_r(a, z_lo), _aerospike_spike_r(a, z_hi))
    r_lo_m = max(r_wall_lo - 10.0, 45.0) * 1e-3
    r_hi_m = (max(a.r_throat_in_mm, a.r_throat_crest_mm) + 0.8) * 1e-3
    z_lo_m = z_lo * 1e-3
    z_hi_m = z_hi * 1e-3
    nr = max(round(Int, (r_hi_m - r_lo_m) / (dr_mm * 1e-3)), 50)
    nz = max(round(Int, (z_hi_m - z_lo_m) / (dz_mm * 1e-3)), 80)
    dr = (r_hi_m - r_lo_m) / nr
    dz = (z_hi_m - z_lo_m) / nz
    rs = [r_lo_m + (i - 0.5) * dr for i in 1:nr]
    zs = [z_lo_m + (j - 0.5) * dz for j in 1:nz]

    # Exact 2D signed distance & unit normal to the curved spike hot wall
    z_d_lo = z_lo - 5.0; z_d_hi = z_hi + 5.0; n_d = 1801
    zs_dense = collect(range(z_d_lo, z_d_hi; length = n_d))
    rs_dense = [_aerospike_spike_r(a, z) for z in zs_dense]

    cell_type = zeros(Int8, nr, nz)
    d_gas     = Matrix{Float64}(undef, nr, nz)
    d_cool    = Matrix{Float64}(undef, nr, nz)
    solid     = BitMatrix(undef, nr, nz)
    n_gas_r   = Matrix{Float64}(undef, nr, nz)
    n_gas_z   = Matrix{Float64}(undef, nr, nz)

    @inbounds for j in 1:nz, i in 1:nr
        rm = rs[i] * 1e3; zm = zs[j] * 1e3
        rw = _aerospike_spike_r(a, zm)
        k0 = clamp(round(Int, (zm - z_d_lo) / (z_d_hi - z_d_lo) * (n_d - 1)) + 1, 1, n_d)
        lo_k = max(1, k0 - 160); hi_k = min(n_d, k0 + 160)
        d2min = Inf; kmin = k0
        for k in lo_k:hi_k
            d2 = (rm - rs_dense[k])^2 + (zm - zs_dense[k])^2
            if d2 < d2min
                d2min = d2; kmin = k
            end
        end
        d_abs = sqrt(d2min) * 1e-3
        sgn   = rm <= rw ? 1.0 : -1.0
        dg    = sgn * d_abs
        d_gas[i, j] = dg
        if d_abs > 1e-9
            n_gas_r[i, j] = sgn * (rs_dense[kmin] - rm) * 1e-3 / d_abs
            n_gas_z[i, j] = sgn * (zs_dense[kmin] - zm) * 1e-3 / d_abs
        else
            n_gas_r[i, j] = 1.0; n_gas_z[i, j] = 0.0
        end
        if dg < 0.0
            cell_type[i, j] = 1; d_cool[i, j] = 1.0; solid[i, j] = false
            continue
        end
        dch = _polyline_channel_sdf_mm(rm, zm, r_cs, z_cs, r_rs) * 1e-3
        if dch < 0.0
            cell_type[i, j] = 2; d_cool[i, j] = dch; solid[i, j] = false
        else
            cell_type[i, j] = 0; d_cool[i, j] = dch; solid[i, j] = true
        end
    end

    hot_idx   = NTuple{2, Int}[]
    hot_data  = NTuple{4, Float64}[]
    cool_idx  = NTuple{2, Int}[]
    cool_data = NTuple{5, Float64}[]
    d_min_floor = 0.1 * min(dr, dz)

    @inbounds for j in 1:nz, i in 1:nr
        solid[i, j] || continue
        dg_c = max(d_gas[i, j], d_min_floor)
        dc_c = max(d_cool[i, j], d_min_floor)
        nr_g = n_gas_r[i, j]; nz_g = n_gas_z[i, j]
        for (di, dj, is_r) in ((-1, 0, true), (1, 0, true), (0, -1, false), (0, 1, false))
            ni, nj = i + di, j + dj
            (1 <= ni <= nr && 1 <= nj <= nz) || continue
            ct = cell_type[ni, nj]
            ct == 0 && continue
            rf = is_r ? (r_lo_m + (i - 0.5 + 0.5 * di) * dr) : rs[i]
            zf = is_r ? zs[j] : (z_lo_m + (j - 0.5 + 0.5 * dj) * dz)
            df = is_r ? dz : dr
            if ct == 1
                proj = is_r ? abs(nr_g) : abs(nz_g)
                push!(hot_idx, (i, j))
                push!(hot_data, (2π * rf * df * max(proj, 0.05), dg_c, zf * 1e3, rf * 1e3))
            else
                zm  = zf * 1e3; rm = rf * 1e3
                rch = _aerospike_spike_ch_r(a, p, zm)
                β   = _aerospike_spike_helix_deg(a, p, zm)
                rw  = _aerospike_spike_r(a, zm)
                f_wet = π * 2.0 * rch / ((2π * rw / p.n_channels) * cosd(β))
                is_hot_side = (d_gas[i, j] * 1e3) < (_aerospike_spike_t_hot(a, p, zm) + rch)
                w_s = is_hot_side ? w_slot_hot : (1.0 - w_slot_hot)
                hfd = 1e-3
                gr  = (_polyline_channel_sdf_mm(rm + hfd, zm, r_cs, z_cs, r_rs) -
                       _polyline_channel_sdf_mm(rm - hfd, zm, r_cs, z_cs, r_rs)) / (2 * hfd)
                gz  = (_polyline_channel_sdf_mm(rm, zm + hfd, r_cs, z_cs, r_rs) -
                       _polyline_channel_sdf_mm(rm, zm - hfd, r_cs, z_cs, r_rs)) / (2 * hfd)
                gn  = max(hypot(gr, gz), 1e-9)
                proj = is_r ? abs(gr / gn) : abs(gz / gn)
                zmc = clamp(zm, first(fu_zs), last(fu_zs))
                push!(cool_idx, (i, j))
                push!(cool_data, (2π * rf * df * max(proj, 0.05) * (w_s * f_wet), dc_c,
                                  _lin(fu_zs, fu_Tc, zmc), _lin(fu_zs, fu_p, zmc), _lin(fu_zs, fu_hc0, zmc)))
            end
        end
    end

    hot_gas = [gas_sp(d[3]) for d in hot_data]
    T   = fill(500.0, nr, nz)
    λ   = fill(p.λ_wall_W_mK, nr, nz)
    aC  = zeros(nr, nz); aW = zeros(nr, nz); aE = zeros(nr, nz)
    aS  = zeros(nr, nz); aN = zeros(nr, nz); rhs = zeros(nr, nz)
    T_wg_f = fill(750.0, length(hot_data))
    h_g_f  = Vector{Float64}(undef, length(hot_data))
    T_aw_f = Vector{Float64}(undef, length(hot_data))
    T_wc_f = fill(450.0, length(cool_data))
    h_c_f  = [d[5] for d in cool_data]

    for outer in 1:30
        if λ_fn !== nothing
            @inbounds for j in 1:nz, i in 1:nr
                solid[i, j] && (λ[i, j] = Float64(λ_fn(T[i, j])))
            end
        end
        for k in eachindex(hot_data)
            g_k = hot_gas[k]
            hg, Taw, _ = bartz_htc_local(p.p_c_Pa, D_t, c_star, p.mu_g, p.cp_g,
                                         p.Pr_g, p.T_c_K, p.γ_gas;
                                         area_ratio = g_k.area_ratio, M = g_k.M, T_wall_K = T_wg_f[k])
            h_g_f[k] = hg; T_aw_f[k] = Taw
        end
        if film_model !== :none
            for k in eachindex(cool_data)
                _, _, Tc, pp, hc0 = cool_data[k]
                h_c_f[k] = hc0 * jackson_hall_factor(:ch4, pp, Tc, T_wc_f[k]; variant = film_model).factor
            end
        end
        fill!(aC, 0.0); fill!(aW, 0.0); fill!(aE, 0.0); fill!(aS, 0.0); fill!(aN, 0.0); fill!(rhs, 0.0)
        @inbounds for j in 1:nz, i in 1:nr
            solid[i, j] || continue
            λij = λ[i, j]
            if i > 1 && solid[i - 1, j]
                rf = r_lo_m + (i - 1) * dr
                λf = 2.0 * λij * λ[i - 1, j] / (λij + λ[i - 1, j])
                g  = 2π * rf * λf * dz / dr; aW[i, j] = g; aC[i, j] += g
            end
            if i < nr && solid[i + 1, j]
                rf = r_lo_m + i * dr
                λf = 2.0 * λij * λ[i + 1, j] / (λij + λ[i + 1, j])
                g  = 2π * rf * λf * dz / dr; aE[i, j] = g; aC[i, j] += g
            end
            if j > 1 && solid[i, j - 1]
                λf = 2.0 * λij * λ[i, j - 1] / (λij + λ[i, j - 1])
                g  = 2π * rs[i] * λf * dr / dz; aS[i, j] = g; aC[i, j] += g
            end
            if j < nz && solid[i, j + 1]
                λf = 2.0 * λij * λ[i, j + 1] / (λij + λ[i, j + 1])
                g  = 2π * rs[i] * λf * dr / dz; aN[i, j] = g; aC[i, j] += g
            end
        end
        @inbounds for k in eachindex(hot_data)
            i, j = hot_idx[k]; area, dw, _, _ = hot_data[k]
            gh = area / (dw / λ[i, j] + 1.0 / h_g_f[k])
            aC[i, j] += gh; rhs[i, j] += gh * T_aw_f[k]
        end
        @inbounds for k in eachindex(cool_data)
            i, j = cool_idx[k]; area, dw, Tc, _, _ = cool_data[k]
            gc = area / (dw / λ[i, j] + 1.0 / h_c_f[k])
            aC[i, j] += gc; rhs[i, j] += gc * Tc
        end
        _solve_fv_pcg!(T, solid, aC, aW, aE, aS, aN, rhs)

        max_dT = 0.0
        @inbounds for k in eachindex(hot_data)
            i, j = hot_idx[k]; _, dw, _, _ = hot_data[k]
            q_k   = (T_aw_f[k] - T[i, j]) / (dw / λ[i, j] + 1.0 / h_g_f[k])
            T_new = T_aw_f[k] - q_k / h_g_f[k]
            max_dT = max(max_dT, abs(T_new - T_wg_f[k]))
            T_wg_f[k] = outer == 1 ? T_new : 0.6 * T_new + 0.4 * T_wg_f[k]
        end
        @inbounds for k in eachindex(cool_data)
            i, j = cool_idx[k]; _, dw, Tc, _, _ = cool_data[k]
            q_k   = (T[i, j] - Tc) / (dw / λ[i, j] + 1.0 / h_c_f[k])
            T_new = Tc + q_k / h_c_f[k]
            max_dT = max(max_dT, abs(T_new - T_wc_f[k]))
            T_wc_f[k] = outer == 1 ? T_new : 0.6 * T_new + 0.4 * T_wc_f[k]
        end
        max_dT < 1e-2 && break
    end

    Q_in = 0.0; Q_out = 0.0; T_max = -Inf; z_pk = 0.0; r_pk = 0.0
    T_ridge_max = -Inf; q_max = 0.0; T_wc_max = -Inf
    z_r_lo = a.z_throat_in_mm - 2.0; z_r_hi = a.z_throat_crest_mm + 2.0
    @inbounds for k in eachindex(hot_data)
        i, j = hot_idx[k]; area, dw, zm, rm = hot_data[k]
        q_k = (T_aw_f[k] - T[i, j]) / (dw / λ[i, j] + 1.0 / h_g_f[k])
        Tw  = T_aw_f[k] - q_k / h_g_f[k]
        Q_in += q_k * area
        q_max = max(q_max, q_k)
        if Tw > T_max
            T_max = Tw; z_pk = zm; r_pk = rm
        end
        if zm >= z_r_lo && zm <= z_r_hi
            T_ridge_max = max(T_ridge_max, Tw)
        end
    end
    @inbounds for k in eachindex(cool_data)
        i, j = cool_idx[k]; area, dw, Tc, _, _ = cool_data[k]
        q_k = (T[i, j] - Tc) / (dw / λ[i, j] + 1.0 / h_c_f[k])
        Q_out += q_k * area
        T_wc_max = max(T_wc_max, Tc + q_k / h_c_f[k])
    end

    (; T_ridge_max_K = T_ridge_max,
       T_wall_hot_max_K = T_max,
       z_peak_mm = z_pk,
       r_peak_mm = r_pk,
       T_wall_cold_max_K = T_wc_max,
       q_max_MW_m2 = q_max * 1e-6,
       d_ridge_to_ch_mm = d_ridge_mm,
       d_wall_min_mm = d_wall_min,
       σ_hoop_MPa, σ_bend_MPa,
       Q_in_W = Q_in,
       Q_out_W = Q_out,
       Q_balance_rel = abs(Q_in - Q_out) / max(abs(Q_in), 1e-12),
       T_field = T, solid, cell_type, rs, zs)
end

# Elastic hot-wall bending thermal stress σ_th = E α q'' t_hot / (2 (1 - ν) λ) [MPa]
# compared against an order-of-magnitude CuCrZr hot 0.2% yield strength curve σ_y(T)
# (indicative values only — to be sourced against a qualified hot CuCrZr material datasheet
# before mechanical qualification: ~290 MPa at 300 K → ~125 MPa at 800 K → ~85 MPa at 873 K).
function _hot_wall_thermal_stress(q_MW_m2::Real, t_hot_mm::Real, T_hot_K::Real;
                                  E_GPa::Real = 110.0, α_per_K::Real = 18.5e-6,
                                  ν::Real = 0.34, λ_W_mK::Real = 320.0)
    σ_th_MPa = (Float64(E_GPa) * 1e3) * Float64(α_per_K) * (Float64(q_MW_m2) * 1e6) *
               (Float64(t_hot_mm) * 1e-3) / (2.0 * (1.0 - Float64(ν)) * Float64(λ_W_mK))
    Ts  = (300.0, 500.0, 600.0, 700.0, 773.0, 823.0, 873.0, 950.0)
    sys = (290.0, 250.0, 220.0, 175.0, 140.0, 110.0,  85.0,  55.0)
    Tc  = clamp(Float64(T_hot_K), first(Ts), last(Ts))
    σ_y_hot_MPa = _lin(collect(Ts), collect(sys), Tc)
    (; σ_th_MPa, σ_y_hot_MPa, ratio_to_yield = σ_th_MPa / σ_y_hot_MPa,
       plastic_lcf_regime = σ_th_MPa > σ_y_hot_MPa)
end

"""
    audit_aerospike_thermal_2d(a::AerospikeSizing; verbose=true) → NamedTuple

Full 1D + 2D thermal & hot-wall thermal-stress audit of an `AerospikeSizing` at exact
`spec.t_hot_mm`:
1. Supercritical film property variation (`:none`, `:cook`, `:fixed_n` `n=0.4`, `:jackson2002`)
   bracketed explicitly between Norris (1971) LPBF roughness (`rough_htc=true`) and
   smooth-tube Gnielinski (`rough_htc=false`).
2. 2D inter-channel cross-section conduction swept across ~17 stations along every branch
   (15 evenly spaced stations plus endpoints and 1D peak, locating the 2D maximum at exact
   `spec.t_hot_mm`) for **both** Norris-rough and smooth-tube `JH (n = 0.4)`.
3. 2D axisymmetric conduction at the blunt cooled sonic cowl lip (`_aerospike_lip_geom`)
   at the worst swirled torus velocity `v_min` with `25 %` external plume/recirculation
   heating (unmeasured hypothesis; high sensitivity to plume fraction and torus `h_c` —
   margin is not demonstrated).
4. Order-of-magnitude hot-wall elastic thermal stress `σ_th = E α q'' t_hot / (2 (1 - ν) λ)`
   compared to an indicative hot CuCrZr yield curve `σ_y(T)` (to be sourced; flags
   elasto-plastic LCF regime).
"""
function audit_aerospike_thermal_2d(a::AerospikeSizing; verbose::Bool = true)
    p = a.spec
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    D_t    = 2.0 * a.throat_gap_mm * 1e-3

    # 1. Full 1D station march: Norris-rough .. smooth bracket under all film variants
    c_base        = aerospike_cooling(a, p, c_star; film_model = :none,        rough_htc = false)
    c_cook        = aerospike_cooling(a, p, c_star; film_model = :cook,        rough_htc = false)
    c_jh_fix      = a.cooling_smooth
    c_jh2002      = aerospike_cooling(a, p, c_star; film_model = :jackson2002, rough_htc = false)
    c_base_rough  = aerospike_cooling(a, p, c_star; film_model = :none,        rough_htc = true)
    c_cook_rough  = aerospike_cooling(a, p, c_star; film_model = :cook,        rough_htc = true)
    c_jh_rough    = a.cooling

    # 2. 2D inter-channel cross-section audit swept along each branch (exact spec.t_hot_mm, rough + smooth!)
    function audit_branch_2d(loop_base, loop_jh_r, loop_jh_s, fluid::Symbol, r_ch_fn, β_fn, n_ch::Int, on_spike::Bool)
        spike_mach = _aerospike_spike_mach(a, p)
        area_fn    = _aerospike_subsonic_area(a, on_spike)
        function at_station(st, fm::Symbol; nx::Int = 48, ny::Int = 80)
            z = st.z_mm
            r_w = on_spike ? _aerospike_spike_r(a, z) : _aerospike_cowl_in_r(a, z)
            r_ch = r_ch_fn(z)
            β = β_fn(z)
            w_eff = (2π * r_w / n_ch) * cosd(β) * 1e-3
            gas = _aerospike_gas_state(a, p, spike_mach, area_fn, z, on_spike)
            bfn = T -> begin
                hg, Taw, _ = bartz_htc_local(p.p_c_Pa, D_t, c_star, p.mu_g, p.cp_g,
                                             p.Pr_g, p.T_c_K, p.γ_gas;
                                             area_ratio = gas.area_ratio, M = gas.M, T_wall_K = T)
                (hg, Taw)
            end
            hc0 = st.h_c / get(st, :jh_factor, 1.0)
            t_h_loc = on_spike ? _aerospike_spike_t_hot(a, p, z) : p.t_hot_mm
            solve_channel_wall_2d(w_eff_m = w_eff, r_ch_m = r_ch * 1e-3,
                                  t_hot_m = t_h_loc * 1e-3, t_cold_m = p.t_cold_mm * 1e-3,
                                  λ_wall = p.λ_wall_W_mK, h_g = st.h_g, T_aw_K = st.T_aw_K,
                                  h_c = hc0, T_cool_K = st.T_cool_K,
                                  fluid = fluid, p_Pa = st.p_Pa,
                                  film_model = fm, bartz_fn = bfn, nx = nx, ny = ny)
        end
        # Sweep stations along the branch (coarse 24×40) to locate true 2D peak, then refine 48×80
        function sweep_peak_2d(loop, fm::Symbol)
            prof = loop.profile
            n_p  = length(prof)
            i_1d = argmax([s.T_wall_hot_K for s in prof])
            idxs = unique(sort(vcat([1, i_1d, n_p], round.(Int, range(1, n_p; length = 15)))))
            best_i = i_1d; best_T = -Inf
            for idx in idxs
                r = at_station(prof[idx], fm; nx = 24, ny = 40)
                if r.T_wall_hot_max_K > best_T
                    best_T = r.T_wall_hot_max_K; best_i = idx
                end
            end
            st_pk = prof[best_i]
            (st_pk, at_station(st_pk, fm; nx = 48, ny = 80))
        end
        st_b,  r2d_b  = sweep_peak_2d(loop_base, :none)
        st_jr, r2d_jr = sweep_peak_2d(loop_jh_r, :fixed_n)
        st_js, r2d_js = sweep_peak_2d(loop_jh_s, :fixed_n)
        t_pk_r   = on_spike ? _aerospike_spike_t_hot(a, p, st_jr.z_mm) : p.t_hot_mm
        stress_r = _hot_wall_thermal_stress(r2d_jr.q_hot_max_MW_m2, t_pk_r, r2d_jr.T_wall_hot_max_K;
                                            λ_W_mK = p.λ_wall_W_mK)
        # Also evaluate elastic thermal stress at the peak heat-flux station (e.g. sonic throat)
        st_qmax = loop_jh_r.profile[argmax([s.q_MW_m2 for s in loop_jh_r.profile])]
        t_qm    = on_spike ? _aerospike_spike_t_hot(a, p, st_qmax.z_mm) : p.t_hot_mm
        stress_qmax = _hot_wall_thermal_stress(st_qmax.q_MW_m2, t_qm, st_qmax.T_wall_hot_K;
                                               λ_W_mK = p.λ_wall_W_mK)
        (; z_base_mm = st_b.z_mm, T_1d_smooth_base_K = st_b.T_wall_hot_K,
           T_1d_local_base_K = r2d_b.T_1d_hot_K,
           T_2d_base_K = r2d_b.T_wall_hot_max_K,
           dT_2d_base_K = r2d_b.dT_2d_vs_1d_K,
           z_jh_rough_mm = st_jr.z_mm, T_1d_jh_rough_K = st_jr.T_wall_hot_K,
           T_2d_jh_rough_K = r2d_jr.T_wall_hot_max_K,
           dT_2d_jh_rough_K = r2d_jr.dT_2d_vs_1d_K,
           z_jh_smooth_mm = st_js.z_mm, T_1d_jh_smooth_K = st_js.T_wall_hot_K,
           T_2d_jh_smooth_K = r2d_js.T_wall_hot_max_K,
           dT_2d_jh_smooth_K = r2d_js.dT_2d_vs_1d_K,
           jh_factor_rough = st_jr.jh_factor, jh_factor_smooth = st_js.jh_factor,
           thermal_stress = stress_r, thermal_stress_qmax = stress_qmax,
           z_qmax_mm = st_qmax.z_mm, q_max_MW_m2 = st_qmax.q_MW_m2,
           res_base = r2d_b, res_jh_rough = r2d_jr, res_jh_smooth = r2d_js)
    end

    rib_up   = audit_branch_2d(c_base.fuel_up,   c_jh_rough.fuel_up,   c_jh_fix.fuel_up,   :ch4,
                               z -> _aerospike_spike_ch_r(a, p, z),
                               z -> _aerospike_spike_helix_deg(a, p, z), p.n_channels, true)
    rib_dn   = audit_branch_2d(c_base.fuel_down, c_jh_rough.fuel_down, c_jh_fix.fuel_down, :ch4,
                               z -> _aerospike_lower_ch_r(a, p, z),
                               z -> _aerospike_lower_helix_deg(a, p, z), p.n_lower_channels, true)
    rib_cowl = audit_branch_2d(c_base.ox,        c_jh_rough.ox,        c_jh_fix.ox,        :o2,
                               z -> _aerospike_cowl_ch_r(p, z),
                               z -> _aerospike_cowl_helix_deg(p, z), p.n_cowl_channels, false)

    # 3. 2D axisymmetric blunt cooled cowl lip audit at worst swirled velocity v_min
    lip_rough       = solve_cowl_lip_2d(a; film_model = :fixed_n, rough_htc = true,  torus_v_mode = :min, plume_frac = 0.25)
    lip_rough_lam   = solve_cowl_lip_2d(a; film_model = :fixed_n, rough_htc = true,  torus_v_mode = :min, plume_frac = 0.25, λ_fn = _cucrzr_lambda_conservative)
    lip_smooth      = solve_cowl_lip_2d(a; film_model = :fixed_n, rough_htc = false, torus_v_mode = :min, plume_frac = 0.25)
    lip_stagnant    = solve_cowl_lip_2d(a; film_model = :fixed_n, rough_htc = true,  torus_v_mode = :stagnant, plume_frac = 0.25)
    lip_stress      = _hot_wall_thermal_stress(lip_rough.q_max_MW_m2, p.t_hot_mm, lip_rough.T_wall_hot_max_K;
                                               λ_W_mK = p.λ_wall_W_mK)

    # 4. 2D axisymmetric spike throat ridge audit (detects sharp-corner/ridge overheating!)
    ridge_rough     = solve_spike_ridge_2d(a; film_model = :fixed_n, rough_htc = true)
    ridge_rough_lam = solve_spike_ridge_2d(a; film_model = :fixed_n, rough_htc = true,  λ_fn = _cucrzr_lambda_conservative)
    ridge_smooth    = solve_spike_ridge_2d(a; film_model = :fixed_n, rough_htc = false)
    ridge_stress    = _hot_wall_thermal_stress(ridge_rough.q_max_MW_m2, ridge_rough.d_wall_min_mm,
                                               ridge_rough.T_ridge_max_K; λ_W_mK = p.λ_wall_W_mK)

    if verbose
        println("\n=== Aerospike Thermal 2D & Supercritical Film Audit (t_hot=$(p.t_hot_mm) mm, Pc=$(round(p.p_c_Pa/1e5, digits=1)) bar, sans film) ===")
        println("  1. 1D march — rough(Norris) .. smooth bracket (Gnielinski×Dean vs supercritical film):")
        for (lbl, br, b, ckr, ck, jfr, jf, j2) in (
                ("CH4 spike UP", c_base_rough.fuel_up,   c_base.fuel_up,   c_cook_rough.fuel_up,   c_cook.fuel_up,   c_jh_rough.fuel_up,   c_jh_fix.fuel_up,   c_jh2002.fuel_up),
                ("CH4 spike DN", c_base_rough.fuel_down, c_base.fuel_down, c_cook_rough.fuel_down, c_cook.fuel_down, c_jh_rough.fuel_down, c_jh_fix.fuel_down, c_jh2002.fuel_down),
                ("O2  cowl    ", c_base_rough.ox,        c_base.ox,        c_cook_rough.ox,        c_cook.ox,        c_jh_rough.ox,        c_jh_fix.ox,        c_jh2002.ox))
            @printf("     %-12s : base=%5.0f..%5.0f | Cook=%5.0f..%5.0f | JH(0.4)=%5.0f..%5.0f (clamp %d..%d) | J2002=%5.0f (clamp=%d)\n",
                    lbl, br.T_wall_hot_max_K, b.T_wall_hot_max_K,
                    ckr.T_wall_hot_max_K, ck.T_wall_hot_max_K,
                    jfr.T_wall_hot_max_K, jf.T_wall_hot_max_K, jfr.film_clamped_stations, jf.film_clamped_stations,
                    j2.T_wall_hot_max_K, j2.film_clamped_stations)
        end
        println("  2. 2D inter-channel cross-section (~17-station sweep @ exact t_hot=$(p.t_hot_mm) mm, Norris-rough .. smooth):")
        for (lbl, rb) in (("CH4 spike UP", rib_up), ("CH4 spike DN", rib_dn), ("O2  cowl    ", rib_cowl))
            ts = rb.thermal_stress_qmax
            @printf("     %-12s : JH(0.4) 2D rough=%5.1f K @ z=%5.1f mm (%+4.1f vs 1D) .. smooth=%6.1f K @ z=%5.1f mm | σ_th@qmax=%.0f MPa (z=%.1f) vs σ_y≈%.0f MPa (%s)\n",
                    lbl, rb.T_2d_jh_rough_K, rb.z_jh_rough_mm, rb.dT_2d_jh_rough_K,
                    rb.T_2d_jh_smooth_K, rb.z_jh_smooth_mm,
                    ts.σ_th_MPa, rb.z_qmax_mm, ts.σ_y_hot_MPa, ts.plastic_lcf_regime ? "LCF plastic" : "elastic")
        end
        ls = a.cooling.lip_swirl
        @printf("  3. 2D blunt cooled sonic cowl lip (t_min=%.2f mm, σ_hoop=%.1f MPa, v_torus=%.1f..%.1f m/s, 25%% plume):\n",
                lip_rough.t_min_mm, lip_rough.σ_hoop_MPa, ls.v_min_m_s, ls.v_max_m_s)
        @printf("     JH(0.4) rough  @ v_min (λ=320) : T_max=%6.1f K  (T_tip=%6.1f K @ z=%.1f mm, T_wc=%5.1f K, bal=%.1e)\n",
                lip_rough.T_wall_hot_max_K, lip_rough.T_lip_tip_K, lip_rough.z_peak_mm, lip_rough.T_wall_cold_max_K, lip_rough.Q_balance_rel)
        @printf("     JH(0.4) rough  @ v_min + λ(T)  : T_max=%6.1f K  (T_tip=%6.1f K @ z=%.1f mm, T_wc=%5.1f K, bal=%.1e)\n",
                lip_rough_lam.T_wall_hot_max_K, lip_rough_lam.T_lip_tip_K, lip_rough_lam.z_peak_mm, lip_rough_lam.T_wall_cold_max_K, lip_rough_lam.Q_balance_rel)
        @printf("     JH(0.4) smooth @ v_min (λ=320) : T_max=%6.1f K  (T_tip=%6.1f K @ z=%.1f mm, T_wc=%5.1f K, bal=%.1e)\n",
                lip_smooth.T_wall_hot_max_K, lip_smooth.T_lip_tip_K, lip_smooth.z_peak_mm, lip_smooth.T_wall_cold_max_K, lip_smooth.Q_balance_rel)
        @printf("     Control: stagnant torus (0.5 m/s): T_tip=%6.1f K  (proves tangential swirl is essential)\n",
                lip_stagnant.T_lip_tip_K)
        @printf("     Hot-wall lip σ_th=%.0f MPa vs CuCrZr σ_y(T)≈%.0f MPa (%s; GRCop-42 if high-cycle LCF required)\n",
                lip_stress.σ_th_MPa, lip_stress.σ_y_hot_MPa, lip_stress.plastic_lcf_regime ? "LCF plastic" : "elastic")
        @printf("  4. 2D axisymmetric spike throat ridge (R_fillet=%.1f mm, t_hot_throat=%.2f mm, d_ridge=%.2f mm, d_min=%.2f mm):\n",
                p.r_spike_throat_fillet_mm, p.t_hot_throat_mm, ridge_rough.d_ridge_to_ch_mm, ridge_rough.d_wall_min_mm)
        @printf("     JH(0.4) rough  (λ=320)         : T_ridge=%6.1f K  (T_max=%6.1f K @ z=%.1f mm, bal=%.1e)\n",
                ridge_rough.T_ridge_max_K, ridge_rough.T_wall_hot_max_K, ridge_rough.z_peak_mm, ridge_rough.Q_balance_rel)
        @printf("     JH(0.4) rough  + λ(T)          : T_ridge=%6.1f K  (T_max=%6.1f K @ z=%.1f mm, bal=%.1e)\n",
                ridge_rough_lam.T_ridge_max_K, ridge_rough_lam.T_wall_hot_max_K, ridge_rough_lam.z_peak_mm, ridge_rough_lam.Q_balance_rel)
        @printf("     JH(0.4) smooth (λ=320)         : T_ridge=%6.1f K  (T_max=%6.1f K @ z=%.1f mm, bal=%.1e)\n",
                ridge_smooth.T_ridge_max_K, ridge_smooth.T_wall_hot_max_K, ridge_smooth.z_peak_mm, ridge_smooth.Q_balance_rel)
        @printf("     Throat wall pressure/thermal   : σ_hoop=%.1f MPa, σ_bend=%.1f MPa, σ_th=%.0f MPa vs σ_y(T)≈%.0f MPa (%s)\n",
                ridge_rough.σ_hoop_MPa, ridge_rough.σ_bend_MPa, ridge_stress.σ_th_MPa, ridge_stress.σ_y_hot_MPa,
                ridge_stress.plastic_lcf_regime ? "LCF plastic" : "elastic")
    end

    (; cooling_base = c_base, cooling_cook = c_cook, cooling_jh_fixed = c_jh_fix, cooling_jh2002 = c_jh2002,
       cooling_base_rough = c_base_rough, cooling_cook_rough = c_cook_rough, cooling_jh_rough = c_jh_rough,
       rib_up, rib_dn, rib_cowl,
       lip_rough, lip_rough_lam, lip_smooth, lip_stagnant, lip_stress,
       ridge_rough, ridge_rough_lam, ridge_smooth, ridge_stress)
end

"""
    audit_rocket_thermal_2d(e::RocketEngineSizing; verbose=true) → NamedTuple

Diagnostic thermal audit of the monolithic bell `RocketEngineSizing`, bracketing
smooth-tube Gnielinski vs Norris (1971) rough-wall convection under `:none`, `:cook`,
`:fixed_n` (`n = 0.4`), and `:jackson2002`, plus 2D inter-channel rib conduction.
"""
function audit_rocket_thermal_2d(e::RocketEngineSizing; verbose::Bool = true)
    n = e.nozzle; ns = n.spec
    g_n = (R_t = n.R_throat_mm, R_c = n.R_chamber_mm, R_e = n.R_exit_mm,
           L_conv = n.L_conv_mm, L_div = n.L_div_mm, z_exit = n.z_exit_mm,
           z_top = n.z_top_mm, c_star = n.c_star_m_s, m_dot_cool = n.m_dot_cool_kg_s)
    run(fm, rh) = _regen_nozzle_march(ns, g_n, n.n_channels, n.r_ch_throat_mm, n.r_ch_max_mm;
                                      n_stations = 480, film_model = fm, rough_htc = rh)
    c_base       = run(:none,        false)
    c_cook       = run(:cook,        false)
    c_jh_fix     = run(:fixed_n,     false)
    c_jh2002     = run(:jackson2002, false)
    c_base_rough = run(:none,        true)
    c_cook_rough = run(:cook,        true)
    c_jh_rough   = run(:fixed_n,     true)

    function rib_at(loop, fm::Symbol)
        st = loop.profile[argmax([s.T_wall_hot_K for s in loop.profile])]
        z = st.z_mm
        r_in = _nozzle_inner_radius(z, g_n.R_t, g_n.R_c, g_n.R_e, g_n.L_conv, g_n.L_div)
        r_ch = _nozzle_channel_radius(z, n.r_ch_throat_mm, n.r_ch_max_mm, g_n.R_t)
        H = g_n.z_top - g_n.z_exit; r_c = r_in + ns.t_hot_mm + r_ch
        sl = _nozzle_inner_slope(z, g_n.R_t, g_n.R_c, g_n.R_e, g_n.L_conv, g_n.L_div)
        ds_dz = hypot(1.0, sl); arc_dz = 2π * abs(ns.spiral_turns) / H * r_c
        w_eff = (2π * r_in / n.n_channels) * (ds_dz / hypot(ds_dz, arc_dz)) * 1e-3
        hc0 = st.h_c / get(st, :jh_factor, 1.0)
        solve_channel_wall_2d(w_eff_m = w_eff, r_ch_m = r_ch * 1e-3,
                              t_hot_m = ns.t_hot_mm * 1e-3, t_cold_m = ns.t_cold_mm * 1e-3,
                              λ_wall = ns.λ_wall_W_mK, h_g = st.h_g, T_aw_K = st.T_aw_K,
                              h_c = hc0, T_cool_K = st.T_cool_K,
                              fluid = :ch4, p_Pa = st.p_Pa, film_model = fm)
    end
    rib_base       = rib_at(c_base,       :none)
    rib_jh_smooth  = rib_at(c_jh_fix,     :fixed_n)
    rib_jh_rough   = rib_at(c_jh_rough,   :fixed_n)

    if verbose
        println("\n=== Classic Rocket Engine Thermal Audit (rough Norris .. smooth bracket) ===")
        @printf("  1D base    : %5.1f .. %5.1f K  (2D smooth rib: %5.1f K, %+4.1f K)\n",
                c_base_rough.T_wall_hot_max_K, c_base.T_wall_hot_max_K,
                rib_base.T_wall_hot_max_K, rib_base.dT_2d_vs_1d_K)
        @printf("  1D Cook    : %5.1f .. %5.1f K\n",
                c_cook_rough.T_wall_hot_max_K, c_cook.T_wall_hot_max_K)
        @printf("  1D JH(0.4) : %5.1f .. %5.1f K  (clamp %d..%d; 2D rib %5.1f .. %5.1f K)\n",
                c_jh_rough.T_wall_hot_max_K, c_jh_fix.T_wall_hot_max_K,
                c_jh_rough.film_clamped_stations, c_jh_fix.film_clamped_stations,
                rib_jh_rough.T_wall_hot_max_K, rib_jh_smooth.T_wall_hot_max_K)
        @printf("  1D J2002   : %5.1f K (smooth, clamp=%d)\n",
                c_jh2002.T_wall_hot_max_K, c_jh2002.film_clamped_stations)
    end

    (; cooling_base = c_base, cooling_cook = c_cook, cooling_jh_fixed = c_jh_fix, cooling_jh2002 = c_jh2002,
       cooling_base_rough = c_base_rough, cooling_cook_rough = c_cook_rough, cooling_jh_rough = c_jh_rough,
       rib_base, rib_jh_smooth, rib_jh_rough)
end
