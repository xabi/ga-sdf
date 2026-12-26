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
                      z_lip_ring_mm=5.5, r_lip_ring_mm=1.65,
                      supercritical_film=false, λ_fn=nothing,
                      torus_hc_mode=:torus) → NamedTuple

Solve steady 2D axisymmetric `(r, z)` heat conduction in the aerospike outer cowl
near the sonic lip (`z ∈ [0, z_top_mm]`, `r ∈ [R_e, R_cowl_out]`):
- Exact inner hot-gas profile `_aerospike_cowl_in_r(a, z)` with local Bartz `h_g(z, T_wg)`
- Exact `-Z` 48° teardrop LOX lip distribution torus (`z_lip_ring_mm`, `r_lip_ring_mm`)
  whose apex reaches `z = z_lip_ring_mm - r_lip_ring_mm / cos(48°)`
- Axisymmetric equivalent of the `N_cowl` helical UP channels above `z_lip_ring_mm`,
  weighted so total wetted area per unit meridional length equals `π D_ch / w_eff(z)`
- Optional Jackson-Hall supercritical film factor (`supercritical_film=true`) and
  temperature-dependent CuCrZr conductivity (`λ_fn`).
"""
function solve_cowl_lip_2d(a::AerospikeSizing;
                           z_top_mm::Real = 16.0,
                           dz_mm::Real = 0.15,
                           dr_mm::Real = 0.15,
                           z_lip_ring_mm::Real = 5.5,
                           r_lip_ring_mm::Real = 1.65,
                           r_lip_center_mm::Union{Nothing,Real} = nothing,
                           film_model::Symbol = :none,
                           λ_fn = nothing,
                           torus_hc_mode::Symbol = :torus,
                           outer_lip_flux_frac::Float64 = 0.0)
    p = a.spec
    R_e      = a.R_e_mm
    R_out    = a.R_cowl_out_mm
    z_top    = Float64(z_top_mm)
    z_lip    = Float64(z_lip_ring_mm)
    r_lip    = Float64(r_lip_ring_mm)
    r_lip_c  = r_lip_center_mm === nothing ?
               (_aerospike_cowl_in_r(a, z_lip) + p.t_hot_mm + r_lip + 0.35) :
               Float64(r_lip_center_mm)
    z_tor_tip = z_lip - r_lip / cos(deg2rad(48.0))
    tip_to_torus_mm = hypot(r_lip_c - R_e, z_lip) - r_lip

    # Gas & coolant reference states near the lip from `a.cooling.ox`
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    D_t    = 2.0 * a.throat_gap_mm * 1e-3
    spike_mach = _aerospike_spike_mach(a, p)
    area_cw    = _aerospike_subsonic_area(a, false)
    gas_cw(z)  = _aerospike_gas_state(a, p, spike_mach, area_cw, z, false)

    ox_prof = a.cooling.ox.profile
    ox_zs   = [s.z_mm for s in ox_prof]
    ox_Tc   = [s.T_cool_K for s in ox_prof]
    ox_p    = [s.p_Pa for s in ox_prof]
    # Base Gnielinski × Dean h_c along z (strip any previous jh_factor)
    ox_hc0  = [s.h_c / get(s, :jh_factor, 1.0) for s in ox_prof]

    # Lip distribution torus base h_c: each of the N_dn downcomers splits into 2 opposite torus arcs
    p_lip0  = ox_p[1]
    T_lip0  = ox_Tc[1]
    pr_lip  = cryo_props(:o2, p_lip0, T_lip0)
    D_tor   = 2.0 * r_lip * 1e-3
    m_arc   = a.m_dot_ox_kg_s / (2.0 * p.n_cowl_downcomers)
    v_tor   = m_arc / (pr_lip.ρ * π * D_tor^2 / 4.0)
    Re_tor  = reynolds(pr_lip.ρ, v_tor, D_tor, pr_lip.μ)
    κ_tor   = curvature_ratio(D_tor, 2.0 * r_lip_c * 1e-3)
    h_c_tor_base = torus_hc_mode === :torus ?
                   gnielinski(Re_tor, pr_lip.Pr, pr_lip.k, D_tor) * coil_nusselt_factor(κ_tor) :
                   ox_hc0[1]

    # Grid in meters
    r_lo_m = (R_e - 0.5) * 1e-3
    r_hi_m = R_out * 1e-3
    z_lo_m = 0.0
    z_hi_m = z_top * 1e-3
    nr = max(round(Int, (r_hi_m - r_lo_m) / (dr_mm * 1e-3)), 40)
    nz = max(round(Int, (z_hi_m - z_lo_m) / (dz_mm * 1e-3)), 40)
    dr = (r_hi_m - r_lo_m) / nr
    dz = (z_hi_m - z_lo_m) / nz
    rs = [r_lo_m + (i - 0.5) * dr for i in 1:nr]
    zs = [z_lo_m + (j - 0.5) * dz for j in 1:nz]

    # Tabulate inner cowl profile & channel centerline along zs
    r_in_z  = Vector{Float64}(undef, nz)
    sl_in_z = Vector{Float64}(undef, nz)
    r_ch_c_z = Vector{Float64}(undef, nz)
    r_ch_r_z = Vector{Float64}(undef, nz)
    f_wet_z  = Vector{Float64}(undef, nz)   # wetted perimeter per unit 2-sided slot area = (π D_ch / w_eff) / 2
    for j in 1:nz
        zm = zs[j] * 1e3
        rc = _aerospike_cowl_in_r(a, zm)
        eps = 0.05
        sl = (_aerospike_cowl_in_r(a, zm + eps) - _aerospike_cowl_in_r(a, max(zm - eps, 0.0))) /
             max((zm + eps) - max(zm - eps, 0.0), 1e-4)
        sec_c = sqrt(1.0 + sl * sl)
        rch = _aerospike_cowl_ch_r(p, zm)
        β   = _aerospike_cowl_helix_deg(p, zm)
        w_eff = (2π * rc / p.n_cowl_channels) * cosd(β)
        r_in_z[j]   = rc * 1e-3
        sl_in_z[j]  = sl
        r_ch_c_z[j] = (rc + (p.t_hot_mm + rch + 0.35) * sec_c) * 1e-3
        r_ch_r_z[j] = rch * 1e-3
        f_wet_z[j]  = 0.5 * (π * 2.0 * rch / w_eff)
    end

    # Classify cells: 0 = solid, 1 = hot gas, 2 = lip torus, 3 = helical channel slot
    # Keep signed distance to the nearest cavity for exact wall distance!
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
        dch  = z_mm >= z_lip ? (abs(rs[i] - r_ch_c_z[j]) - r_ch_r_z[j]) / sec_c :
                               hypot(rs[i] - r_ch_c_z[j], (z_mm - z_lip) * 1e-3) - r_ch_r_z[j]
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

    # Collect hot-gas boundary faces & coolant boundary faces with Cauchy axisymmetric areas!
    # Hot face: (i, j, area_m2, d_wall_m, z_mm, r_mm)
    hot_idx   = NTuple{2, Int}[]
    hot_data  = NTuple{4, Float64}[]
    # Cool face: (i, j, area_eff_m2, d_wall_m, T_cool, p_Pa, h_c_base)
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

        # Check all 4 neighbors
        for (di, dj, is_rface) in ((-1, 0, true), (1, 0, true), (0, -1, false), (0, 1, false))
            ni, nj = i + di, j + dj
            (1 <= ni <= nr && 1 <= nj <= nz) || continue
            ct = cell_type[ni, nj]
            ct == 0 && continue
            rf = is_rface ? (r_lo_m + (i - 0.5 + 0.5 * di) * dr) : rs[i]
            zf = is_rface ? zs[j] : (z_lo_m + (j - 0.5 + 0.5 * dj) * dz)
            df = is_rface ? dz : dr
            if ct == 1
                # Hot gas wall face
                proj = is_rface ? abs(nr_g) : abs(nz_g)
                area = 2π * rf * df * max(proj, 0.05)
                push!(hot_idx, (i, j))
                push!(hot_data, (area, dg_c, zf * 1e3, rf * 1e3))
            elseif ct == 2
                # Lip torus face (numerical gradient of teardrop SDF for exact Cauchy normal)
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
                # Helical UP channel slot face, scaled by `f_wet_z[j]` so total area = helical wetted area
                proj = is_rface ? abs(nr_g) : abs(nz_g)
                area = 2π * rf * df * max(proj, 0.05) * f_wet_z[j]
                zm = clamp(zf * 1e3, first(ox_zs), last(ox_zs))
                Tc = _lin(ox_zs, ox_Tc, zm)
                pp = _lin(ox_zs, ox_p,  zm)
                hc = _lin(ox_zs, ox_hc0, zm)
                push!(cool_idx, (i, j))
                push!(cool_data, (area, dc_c, Tc, pp, hc))
            end
        end
        # Optional two-sided lip-end heating on the blunt outer face z = 0 (j == 1, r ∈ [R_e, R_e + 2 mm])
        if outer_lip_flux_frac > 0.0 && j == 1 && (rs[i] * 1e3) <= R_e + 2.0
            area = 2π * rs[i] * dr * outer_lip_flux_frac
            push!(hot_idx, (i, j))
            push!(hot_data, (area, 0.5 * dz, 0.0, rs[i] * 1e3))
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
            hg, Taw, _ = bartz_htc_local(p.p_c_Pa, D_t, c_star, p.mu_g, p.cp_g,
                                         p.Pr_g, p.T_c_K, p.γ_gas;
                                         area_ratio = g_k.area_ratio, M = g_k.M, T_wall_K = T_wg_f[k])
            h_g_f[k] = hg; T_aw_f[k] = Taw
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
            area, dw, _, _ = hot_data[k]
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
            _, dw, _, _ = hot_data[k]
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
        area, dw, z_mm, r_mm = hot_data[k]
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
       h_c_torus_base = h_c_tor_base,
       T_field = T, solid, cell_type, rs, zs)
end

"""
    audit_aerospike_thermal_2d(a::AerospikeSizing; verbose=true) → NamedTuple

Diagnostic thermal audit of an existing `AerospikeSizing` (without redesigning it),
isolating:
1. Supercritical film property variation (`:cook`, `:fixed_n` `n=0.4`, `:jackson2002`)
   bracketed between smooth-tube Gnielinski (`rough_htc=false`) and Norris (1971)
   rough-wall enhancement (`rough_htc=true`, `ε = 15 µm`, empirical upper bound)
2. 2D inter-channel cross-section conduction (rib fin effect vs 1D `η_f = 1`) at both
   nominal `t_hot = 1.00 mm` and the as-built 3D voxel offset `t_hot + 0.35 = 1.35 mm`
3. 2D axisymmetric conduction at the sonic cowl lip (`z ∈ [0, 16 mm]`) including
   the actual `-Z` teardrop lip distribution torus (`z_lip = 5.5 mm`, apex `3.03 mm`,
   `10.84 mm` from the `71.3°` Angelino sonic lip tip).
"""
function audit_aerospike_thermal_2d(a::AerospikeSizing; verbose::Bool = true)
    p = a.spec
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    D_t    = 2.0 * a.throat_gap_mm * 1e-3

    # 1. Full 1D station march: smooth vs Norris-rough bracket under all film variants
    c_base        = a.cooling
    c_cook        = aerospike_cooling(a, p, c_star; film_model = :cook,        rough_htc = false)
    c_jh_fix      = aerospike_cooling(a, p, c_star; film_model = :fixed_n,     rough_htc = false)
    c_jh2002      = aerospike_cooling(a, p, c_star; film_model = :jackson2002, rough_htc = false)
    c_base_rough  = aerospike_cooling(a, p, c_star; film_model = :none,        rough_htc = true)
    c_cook_rough  = aerospike_cooling(a, p, c_star; film_model = :cook,        rough_htc = true)
    c_jh_rough    = aerospike_cooling(a, p, c_star; film_model = :fixed_n,     rough_htc = true)

    # 2. 2D inter-channel cross-section audit at peak station:
    #    both nominal `t_hot` (1.00 mm) and as-built 3D geometry `t_hot + 0.35` (1.35 mm)!
    t_hot_asbuilt = p.t_hot_mm + 0.35
    function audit_branch_2d(loop_base, loop_jh, fluid::Symbol, r_ch_fn, β_fn, n_ch::Int, on_spike::Bool)
        spike_mach = _aerospike_spike_mach(a, p)
        area_fn    = _aerospike_subsonic_area(a, on_spike)
        function at_station(st, fm::Symbol, t_hot_mm::Float64)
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
            solve_channel_wall_2d(w_eff_m = w_eff, r_ch_m = r_ch * 1e-3,
                                  t_hot_m = t_hot_mm * 1e-3, t_cold_m = p.t_cold_mm * 1e-3,
                                  λ_wall = p.λ_wall_W_mK, h_g = st.h_g, T_aw_K = st.T_aw_K,
                                  h_c = hc0, T_cool_K = st.T_cool_K,
                                  fluid = fluid, p_Pa = st.p_Pa,
                                  film_model = fm, bartz_fn = bfn)
        end
        st_b  = loop_base.profile[argmax([s.T_wall_hot_K for s in loop_base.profile])]
        st_jh = loop_jh.profile[argmax([s.T_wall_hot_K for s in loop_jh.profile])]
        r2d_b_nom = at_station(st_b,  :none,    p.t_hot_mm)
        r2d_b_asb = at_station(st_b,  :none,    t_hot_asbuilt)
        r2d_jh_nom = at_station(st_jh, :fixed_n, p.t_hot_mm)
        r2d_jh_asb = at_station(st_jh, :fixed_n, t_hot_asbuilt)
        (; z_base_mm = st_b.z_mm, T_1d_smooth_base_K = st_b.T_wall_hot_K,
           T_1d_local_base_K = r2d_b_nom.T_1d_hot_K,
           T_2d_base_K = r2d_b_nom.T_wall_hot_max_K,
           dT_2d_base_K = r2d_b_nom.dT_2d_vs_1d_K,
           T_2d_asbuilt_base_K = r2d_b_asb.T_wall_hot_max_K,
           dT_asbuilt_base_K = r2d_b_asb.T_wall_hot_max_K - r2d_b_nom.T_wall_hot_max_K,
           z_jh_mm = st_jh.z_mm, T_1d_smooth_jh_K = st_jh.T_wall_hot_K,
           T_1d_local_jh_K = r2d_jh_nom.T_1d_hot_K,
           T_2d_jh_K = r2d_jh_nom.T_wall_hot_max_K,
           dT_2d_jh_K = r2d_jh_nom.dT_2d_vs_1d_K,
           T_2d_asbuilt_jh_K = r2d_jh_asb.T_wall_hot_max_K,
           jh_factor_at_pk = st_jh.jh_factor,
           res_base = r2d_b_nom, res_asbuilt = r2d_b_asb, res_jh = r2d_jh_nom)
    end

    rib_up   = audit_branch_2d(c_base.fuel_up,   c_jh_fix.fuel_up,   :ch4,
                               z -> _aerospike_spike_ch_r(a, p, z),
                               z -> _aerospike_spike_helix_deg(a, p, z), p.n_channels, true)
    rib_dn   = audit_branch_2d(c_base.fuel_down, c_jh_fix.fuel_down, :ch4,
                               z -> _aerospike_lower_ch_r(a, p, z),
                               z -> _aerospike_lower_helix_deg(a, p, z), p.n_lower_channels, true)
    rib_cowl = audit_branch_2d(c_base.ox,        c_jh_fix.ox,        :o2,
                               z -> _aerospike_cowl_ch_r(p, z),
                               z -> _aerospike_cowl_helix_deg(p, z), p.n_cowl_channels, false)

    # 3. 2D axisymmetric cowl lip audit: baseline, +JH(fixed_n), +JH+λ(T), +outer face, +near-tip torus
    lip_base   = solve_cowl_lip_2d(a; film_model = :none)
    lip_jh     = solve_cowl_lip_2d(a; film_model = :fixed_n)
    lip_jh_lam = solve_cowl_lip_2d(a; film_model = :fixed_n, λ_fn = _cucrzr_lambda_conservative)
    lip_2side  = solve_cowl_lip_2d(a; film_model = :fixed_n, outer_lip_flux_frac = 0.25)
    lip_near   = solve_cowl_lip_2d(a; z_lip_ring_mm = 2.0, r_lip_ring_mm = 1.2,
                                   r_lip_center_mm = a.R_e_mm + 4.5, film_model = :fixed_n)

    if verbose
        println("\n=== Aerospike Thermal 2D & Supercritical Film Audit (diagnostic, no redesign) ===")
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
        println("  2. 2D inter-channel cross-section (nominal t_hot=1.00 mm vs as-built 1.35 mm):")
        for (lbl, rb) in (("CH4 spike UP", rib_up), ("CH4 spike DN", rib_dn), ("O2  cowl    ", rib_cowl))
            @printf("     %-12s : base 1D_loc=%5.1f -> 2D(1.00)=%5.1f (%+4.1f) -> 2D(1.35)=%5.1f K | +JH(0.4) 2D(1.00)=%6.1f -> 2D(1.35)=%6.1f K\n",
                    lbl, rb.T_1d_local_base_K, rb.T_2d_base_K, rb.dT_2d_base_K, rb.T_2d_asbuilt_base_K,
                    rb.T_2d_jh_K, rb.T_2d_asbuilt_jh_K)
        end
        println("  3. 2D axisymmetric sonic cowl lip (current torus: z=5.5 mm, tip distance=$(round(lip_base.tip_to_torus_mm, digits=2)) mm):")
        @printf("     Base (Gnielinski, λ=320)       : T_tip=%6.1f K  (T_wc_max=%6.1f K, bal=%.1e)\n",
                lip_base.T_lip_tip_K, lip_base.T_wall_cold_max_K, lip_base.Q_balance_rel)
        @printf("     + JH(n=0.4), λ=320             : T_tip=%6.1f K  (T_wc_max=%6.1f K, bal=%.1e)\n",
                lip_jh.T_lip_tip_K, lip_jh.T_wall_cold_max_K, lip_jh.Q_balance_rel)
        @printf("     + JH(n=0.4) + λ(T) CuCrZr      : T_tip=%6.1f K  (T_wc_max=%6.1f K, bal=%.1e)\n",
                lip_jh_lam.T_lip_tip_K, lip_jh_lam.T_wall_cold_max_K, lip_jh_lam.Q_balance_rel)
        @printf("     + JH(n=0.4) + 25%% outer lip    : T_tip=%6.1f K  (T_wc_max=%6.1f K, bal=%.1e)\n",
                lip_2side.T_lip_tip_K, lip_2side.T_wall_cold_max_K, lip_2side.Q_balance_rel)
        @printf("     Sensitivity near-tip torus     : T_tip=%6.1f K  (dist=%.2f mm, T_wc_max=%6.1f K)\n",
                lip_near.T_lip_tip_K, lip_near.tip_to_torus_mm, lip_near.T_wall_cold_max_K)
    end

    (; cooling_base = c_base, cooling_cook = c_cook, cooling_jh_fixed = c_jh_fix, cooling_jh2002 = c_jh2002,
       cooling_base_rough = c_base_rough, cooling_cook_rough = c_cook_rough, cooling_jh_rough = c_jh_rough,
       rib_up, rib_dn, rib_cowl,
       lip_base, lip_jh, lip_jh_lam, lip_2side, lip_near)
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
