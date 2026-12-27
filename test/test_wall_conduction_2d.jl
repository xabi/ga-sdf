using Test
using GaSdf

@testset "Supercritical Film (Jackson-Hall) & 2D Wall Conduction Solvers" begin
    # 1. Extended CoolProp tables (up to 1200 K) & pseudocritical temperature T_pc(p)
    @test cryo_props(:ch4, 8e6, 1000.0).ρ > 10.0
    @test cryo_props(:o2,  8e6, 1000.0).ρ > 20.0
    @test cryo_pseudocritical_T(:ch4, 6e6) < cryo_pseudocritical_T(:ch4, 8e6) < cryo_pseudocritical_T(:ch4, 10e6)
    @test cryo_pseudocritical_T(:o2,  6e6) < cryo_pseudocritical_T(:o2,  8e6) < cryo_pseudocritical_T(:o2,  10e6)
    @test 195.0 < cryo_pseudocritical_T(:ch4, 6e6) < 205.0
    @test 165.0 < cryo_pseudocritical_T(:o2,  8e6) < 172.0

    # 2. Jackson-Hall / Cook supercritical film factor invariants
    @test jackson_hall_factor(:ch4, 8e6, 300.0, 280.0).factor == 1.0      # cooling / no heating
    jh_fix  = jackson_hall_factor(:ch4, 8e6, 294.0, 830.0; variant = :fixed_n)
    jh_cook = jackson_hall_factor(:ch4, 8e6, 294.0, 830.0; variant = :cook)
    jh_2002 = jackson_hall_factor(:ch4, 8e6, 200.0, 900.0; variant = :jackson2002)
    @test 0.5 < jh_fix.factor < 0.9 && !jh_fix.clamped && jh_fix.extrapolated_eos
    @test isapprox(jh_fix.factor, jh_cook.factor; rtol = 0.20)
    @test jh_2002.n > 0.8 && jh_2002.factor < 0.5
    # Clamping above 1200 K is explicitly flagged (never silent)
    @test jackson_hall_factor(:o2, 8e6, 150.0, 1500.0).clamped
    @test !jackson_hall_factor(:o2, 8e6, 150.0, 900.0).extrapolated_eos

    # 3. Analytical benchmark A — Hollow circular annulus (tests Cauchy projection Δs = Δf·|e_f·n|
    #    and exact radial distance on curved boundaries: exact Q = 2π λ ΔT / ln(r_out / r_in))
    function annulus_q_err(N::Int)
        r_in = 0.8e-3; r_out = 2.0e-3; λ = 320.0; T_in = 200.0; T_out = 800.0
        L = 2.2e-3; dx = L / N
        xs = [(i - 0.5) * dx for i in 1:N]
        ys = [(j - 0.5) * dx for j in 1:N]
        solid = BitMatrix(undef, N, N)
        d_in  = Matrix{Float64}(undef, N, N)
        d_out = Matrix{Float64}(undef, N, N)
        for j in 1:N, i in 1:N
            r = hypot(xs[i], ys[j])
            d_in[i, j]  = r - r_in
            d_out[i, j] = r_out - r
            solid[i, j] = (r >= r_in && r <= r_out)
        end
        aC = zeros(N, N); aW = zeros(N, N); aE = zeros(N, N); aS = zeros(N, N); aN = zeros(N, N); rhs = zeros(N, N)
        in_faces = Tuple{Int,Int,Float64,Float64}[]
        dmin = 0.1 * dx
        for j in 1:N, i in 1:N
            solid[i, j] || continue
            for (di, dj, is_x) in ((-1,0,true),(1,0,true),(0,-1,false),(0,1,false))
                ni, nj = i + di, j + dj
                (1 <= ni <= N && 1 <= nj <= N) || continue
                if solid[ni, nj]
                    g = λ
                    di == -1 && (aW[i,j] = g); di == 1 && (aE[i,j] = g)
                    dj == -1 && (aS[i,j] = g); dj == 1 && (aN[i,j] = g)
                    aC[i,j] += g
                else
                    xf = is_x ? (i - 0.5 + 0.5 * di) * dx : xs[i]
                    yf = is_x ? ys[j] : (j - 0.5 + 0.5 * dj) * dx
                    rf = max(hypot(xf, yf), 1e-12)
                    proj = is_x ? abs(xf / rf) : abs(yf / rf)
                    ds_t = dx * proj
                    if hypot(xs[ni], ys[nj]) < r_in
                        dw = max(d_in[i, j], dmin)
                        g = λ * ds_t / dw
                        aC[i,j] += g; rhs[i,j] += g * T_in
                        push!(in_faces, (i, j, ds_t, dw))
                    else
                        dw = max(d_out[i, j], dmin)
                        g = λ * ds_t / dw
                        aC[i,j] += g; rhs[i,j] += g * T_out
                    end
                end
            end
        end
        T = fill(500.0, N, N)
        GaSdf._solve_fv_pcg!(T, solid, aC, aW, aE, aS, aN, rhs)
        Q_quarter = sum(λ * ds_t / dw * (T[i, j] - T_in) for (i, j, ds_t, dw) in in_faces)
        Q_exact   = 0.25 * 2π * λ * (T_out - T_in) / log(r_out / r_in)
        perim_err = abs(sum(f[3] for f in in_faces) / (0.5 * π * r_in) - 1.0)
        (rel_Q = abs(Q_quarter / Q_exact - 1.0), perim_err)
    end
    e24 = annulus_q_err(24)
    e48 = annulus_q_err(48)
    e96 = annulus_q_err(96)
    @test e48.perim_err < 0.015 && e96.perim_err < 0.010   # zero +27% staircase perimeter bias!
    @test e48.rel_Q < 0.025 && e96.rel_Q < 0.015
    @test e96.rel_Q < e24.rel_Q

    # 4. Analytical benchmark B — High-conductivity limit of `solve_channel_wall_2d`:
    #    as λ → ∞ (Bi → 0), wall becomes isothermal and T_2d must match exact 1D balance!
    iso = solve_channel_wall_2d(w_eff_m = 4.0e-3, r_ch_m = 0.8e-3, t_hot_m = 1.0e-3, t_cold_m = 2.0e-3,
                                λ_wall = 1.0e6, h_g = 1.0e4, T_aw_K = 3000.0, h_c = 4.0e4, T_cool_K = 200.0,
                                nx = 48, ny = 80)
    @test iso.Q_balance_rel < 1e-7
    @test abs(iso.perim_ratio - 1.0) < 0.01
    @test isapprox(iso.T_wall_hot_max_K, iso.T_1d_hot_K; rtol = 5e-3)
    @test (iso.T_wall_hot_max_K - iso.T_wall_hot_min_K) < 1.0

    # 5. Physical rib hotspot & grid convergence on aerospike channel cross-section
    a = size_aerospike_engine(AerospikeSpec(); verbose = false)
    st_up = a.cooling.fuel_up.profile[argmax([s.T_wall_hot_K for s in a.cooling.fuel_up.profile])]
    r_w   = GaSdf._aerospike_spike_r(a, st_up.z_mm)
    r_ch  = GaSdf._aerospike_spike_ch_r(a, a.spec, st_up.z_mm)
    β     = GaSdf._aerospike_spike_helix_deg(a, a.spec, st_up.z_mm)
    w_eff = (2π * r_w / a.spec.n_channels) * cosd(β) * 1e-3
    th_up = GaSdf._aerospike_spike_t_hot(a, a.spec, st_up.z_mm)
    r32 = solve_channel_wall_2d(w_eff_m = w_eff, r_ch_m = r_ch * 1e-3,
                                t_hot_m = th_up * 1e-3, t_cold_m = a.spec.t_cold_mm * 1e-3,
                                λ_wall = a.spec.λ_wall_W_mK, h_g = st_up.h_g, T_aw_K = st_up.T_aw_K,
                                h_c = st_up.h_c, T_cool_K = st_up.T_cool_K, nx = 32, ny = 54)
    r64 = solve_channel_wall_2d(w_eff_m = w_eff, r_ch_m = r_ch * 1e-3,
                                t_hot_m = th_up * 1e-3, t_cold_m = a.spec.t_cold_mm * 1e-3,
                                λ_wall = a.spec.λ_wall_W_mK, h_g = st_up.h_g, T_aw_K = st_up.T_aw_K,
                                h_c = st_up.h_c, T_cool_K = st_up.T_cool_K, nx = 64, ny = 108)
    @test r64.Q_balance_rel < 1e-9
    @test r64.T_wall_hot_max_K > r64.T_wall_hot_min_K       # rib center hotter than channel center
    @test r64.dT_2d_vs_1d_K > 15.0                          # real fin resistance > 1D η_f = 1
    @test abs(r64.T_wall_hot_max_K - r32.T_wall_hot_max_K) / r64.T_wall_hot_max_K < 0.01

    # 6. 2D axisymmetric blunt cooled sonic cowl lip solver (20 bar, swirled v_min, 25% plume):
    #    energy balance, grid convergence, zero-stagnation effect & rough vs smooth bracket
    lip_c    = solve_cowl_lip_2d(a; dr_mm = 0.15, dz_mm = 0.15, film_model = :fixed_n, rough_htc = true, torus_v_mode = :min, plume_frac = 0.25)
    lip_f    = solve_cowl_lip_2d(a; dr_mm = 0.08, dz_mm = 0.08, film_model = :fixed_n, rough_htc = true, torus_v_mode = :min, plume_frac = 0.25)
    lip_base = solve_cowl_lip_2d(a; dr_mm = 0.15, dz_mm = 0.15, film_model = :none,    rough_htc = true, torus_v_mode = :min, plume_frac = 0.25)
    lip_stag = solve_cowl_lip_2d(a; dr_mm = 0.15, dz_mm = 0.15, film_model = :fixed_n, rough_htc = true, torus_v_mode = :stagnant, plume_frac = 0.25)
    @test lip_f.Q_balance_rel < 1e-9 && lip_base.Q_balance_rel < 1e-9 && lip_stag.Q_balance_rel < 1e-9
    @test abs(lip_f.Q_in_W - lip_c.Q_in_W) / lip_f.Q_in_W < 0.015
    @test abs(lip_f.T_lip_tip_K - lip_c.T_lip_tip_K) / lip_f.T_lip_tip_K < 0.03
    @test lip_f.t_min_mm >= 1.40 && lip_f.σ_hoop_MPa < 15.0
    @test lip_f.tip_to_torus_mm < 3.0                       # blunt nose brings swirled torus close to sonic corner
    @test lip_f.T_lip_tip_K < 850.0                         # passes < 900 K at v_min with 25% plume (Norris rough)
    @test lip_f.T_lip_tip_K > lip_base.T_lip_tip_K          # supercritical film deterioration raises tip T
    @test lip_stag.T_lip_tip_K > lip_f.T_lip_tip_K + 300.0  # tangential swirl is essential vs stagnation
    # Verify the 80/20 axisymmetric slot calibration against the 2D rib solver at z = 14 mm
    j14   = argmin([abs(z * 1e3 - 14.0) for z in lip_c.zs])
    i14   = findfirst(i -> lip_c.solid[i, j14], 1:length(lip_c.rs))
    T_lip14 = lip_c.T_field[i14, j14]
    st14  = a.cooling.ox.profile[argmin([abs(s.z_mm - 14.0) for s in a.cooling.ox.profile])]
    w14   = (2π * GaSdf._aerospike_cowl_in_r(a, st14.z_mm) / a.spec.n_cowl_channels) *
            cosd(GaSdf._aerospike_cowl_helix_deg(a.spec, st14.z_mm)) * 1e-3
    rib14 = solve_channel_wall_2d(w_eff_m = w14, r_ch_m = GaSdf._aerospike_cowl_ch_r(a.spec, st14.z_mm) * 1e-3,
                                  t_hot_m = a.spec.t_hot_mm * 1e-3, t_cold_m = a.spec.t_cold_mm * 1e-3,
                                  λ_wall = a.spec.λ_wall_W_mK, h_g = st14.h_g, T_aw_K = st14.T_aw_K,
                                  h_c = st14.h_c / st14.jh_factor, T_cool_K = st14.T_cool_K,
                                  fluid = :o2, p_Pa = st14.p_Pa, film_model = :fixed_n)
    @test isapprox(T_lip14, rib14.T_wall_hot_mean_K; rtol = 0.03)

    # 7. Norris (1971) rough-wall enhancement factor & smooth/rough diagnostic audits
    @test norris_roughness_factor(0.02, 0.02, 1.0) == 1.0
    @test 1.5 < norris_roughness_factor(0.06, 0.02, 1.0) < 3.0
    @test norris_roughness_factor(0.20, 0.02, 1.0) == norris_roughness_factor(0.08, 0.02, 1.0)  # capped at 4x

    aud = audit_aerospike_thermal_2d(a; verbose = false)
    @test aud.cooling_base_rough.fuel_up.T_wall_hot_max_K < aud.cooling_base.fuel_up.T_wall_hot_max_K
    @test aud.cooling_jh_rough.ox.T_wall_hot_max_K        < aud.cooling_jh_fixed.ox.T_wall_hot_max_K
    @test aud.cooling_jh_fixed.fuel_up.T_wall_hot_max_K   > aud.cooling_base.fuel_up.T_wall_hot_max_K + 200.0
    @test aud.cooling_jh_fixed.ox.T_wall_hot_max_K        > aud.cooling_base.ox.T_wall_hot_max_K + 400.0
    @test aud.cooling_jh2002.ox.film_clamped_stations == length(aud.cooling_jh2002.ox.profile)
    # 2D swept ribs & blunt lip pass < 900 K under Norris roughness, while smooth-tube JH exceeds 900 K
    @test aud.rib_up.T_2d_jh_rough_K   < 900.0 && aud.rib_up.T_2d_jh_smooth_K   > 900.0
    @test aud.rib_dn.T_2d_jh_rough_K   < 900.0 && aud.rib_dn.T_2d_jh_smooth_K   > 900.0
    @test aud.rib_cowl.T_2d_jh_rough_K < 900.0 && aud.rib_cowl.T_2d_jh_smooth_K > 900.0
    @test aud.lip_rough.T_lip_tip_K     < 850.0
    @test aud.lip_rough_lam.T_lip_tip_K < 850.0
    @test aud.lip_rough_lam.T_lip_tip_K > aud.lip_rough.T_lip_tip_K
    @test aud.lip_smooth.T_lip_tip_K    > 900.0
    @test aud.lip_stagnant.T_lip_tip_K  > 1100.0
    # Hot-wall thermal stress explicitly flags LCF plastic regime at peak heat flux
    @test aud.rib_up.thermal_stress_qmax.σ_th_MPa > 120.0
    @test aud.lip_stress.σ_th_MPa > 150.0 && aud.lip_stress.plastic_lcf_regime

    # 8. 2D axisymmetric spike throat ridge audit & legacy sharp-corner regression guard
    rg = aud.ridge_rough
    @test rg.Q_balance_rel < 1e-9
    @test rg.d_wall_min_mm >= 0.95 && rg.d_ridge_to_ch_mm <= 1.15
    @test rg.σ_hoop_MPa < 15.0 && rg.σ_bend_MPa < 15.0
    @test rg.T_ridge_max_K < 850.0 && rg.T_wall_hot_max_K < 850.0
    @test aud.ridge_rough_lam.T_ridge_max_K < 860.0
    @test aud.ridge_rough_lam.T_ridge_max_K > rg.T_ridge_max_K
    @test aud.ridge_smooth.T_ridge_max_K > 900.0
    # Mesh convergence (0.12 mm vs 0.08 mm)
    rg_f = solve_spike_ridge_2d(a; dr_mm = 0.08, dz_mm = 0.08, film_model = :fixed_n, rough_htc = true)
    @test rg_f.Q_balance_rel < 1e-9
    @test abs(rg_f.Q_in_W - rg.Q_in_W) / rg_f.Q_in_W < 0.015
    @test abs(rg_f.T_ridge_max_K - rg.T_ridge_max_K) / rg_f.T_ridge_max_K < 0.025
    # Verify 85/15 slot calibration against `solve_channel_wall_2d` at z = -5.5 mm
    j_m5 = argmin([abs(z * 1e3 + 5.5) for z in rg.zs])
    i_m5 = findlast(i -> rg.solid[i, j_m5], 1:length(rg.rs))
    T_rg_m5 = rg.T_field[i_m5, j_m5]
    st_m5 = a.cooling.fuel_up.profile[argmin([abs(s.z_mm + 5.5) for s in a.cooling.fuel_up.profile])]
    w_m5  = (2π * GaSdf._aerospike_spike_r(a, st_m5.z_mm) / a.spec.n_channels) *
            cosd(GaSdf._aerospike_spike_helix_deg(a, a.spec, st_m5.z_mm)) * 1e-3
    th_m5 = GaSdf._aerospike_spike_t_hot(a, a.spec, st_m5.z_mm)
    rib_m5 = solve_channel_wall_2d(w_eff_m = w_m5, r_ch_m = GaSdf._aerospike_spike_ch_r(a, a.spec, st_m5.z_mm) * 1e-3,
                                   t_hot_m = th_m5 * 1e-3, t_cold_m = a.spec.t_cold_mm * 1e-3,
                                   λ_wall = a.spec.λ_wall_W_mK, h_g = st_m5.h_g, T_aw_K = st_m5.T_aw_K,
                                   h_c = st_m5.h_c / st_m5.jh_factor, T_cool_K = st_m5.T_cool_K,
                                   fluid = :ch4, p_Pa = st_m5.p_Pa, film_model = :fixed_n)
    @test isapprox(T_rg_m5, rib_m5.T_wall_hot_mean_K; rtol = 0.06)
    # Regression guard: the old sharp-ridge + 4-pass r_sm design MUST fail > 950 K!
    a_sharp = size_aerospike_engine(AerospikeSpec(r_spike_throat_fillet_mm = 0.0, t_hot_throat_mm = 1.35); verbose = false)
    rg_old  = solve_spike_ridge_2d(a_sharp; dr_mm = 0.12, dz_mm = 0.12, use_legacy_smoothing = true)
    @test rg_old.d_ridge_to_ch_mm > 2.0
    @test rg_old.T_ridge_max_K > 950.0

    e = size_rocket_engine(RocketEngineSpec(); verbose = false)
    raud = audit_rocket_thermal_2d(e; verbose = false)
    @test raud.cooling_base_rough.T_wall_hot_max_K < raud.cooling_base.T_wall_hot_max_K
    @test raud.cooling_jh_rough.T_wall_hot_max_K   < raud.cooling_jh_fixed.T_wall_hot_max_K
    @test raud.cooling_jh_fixed.film_clamped_stations == 0
    @test raud.rib_base.dT_2d_vs_1d_K > 20.0
end
