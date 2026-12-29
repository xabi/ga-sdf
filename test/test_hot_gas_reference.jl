using Test
using GaSdf

# Bartz against measured CH₄/O₂ wall heat flux: TUM 7-element GOX/GCH₄ chamber, water
# calorimetry (Perakis et al., SFB/TRR 40, 2017, table 1). Sources and limits:
# docs/validation_hot_gas.md. These ratios lock the model's behaviour on a round throat;
# they do not validate the aerospike.
const _TUM7 = (
    p_c_Pa = 1.83e6, m_dot_kg_s = 0.291, R_ch_m = 0.015, R_t_m = 0.0095,
    x_C_m = 0.223, x_D_m = 0.300, x_N_m = 0.341, x_t_m = 0.367, x_e_m = 0.383,
    q_C = 6.72, q_D = 5.37, q_N = 13.18,          # segment averages [MW/m²]
    # Cantera equilibrium frozen at the test's own state (O/F 2.6375, O₂ 259.4 K, CH₄ 237.6 K)
    props = (T_c_K = 3262.034, M_mol = 0.0187154, gamma_frozen = 1.214487, gamma_eq = 1.144062,
             cp_frozen = 2515.522, mu_g = 9.407843e-5, Pr_frozen = 0.563584),
    # Assumptions, not measurements
    T_wall_K = 430.0, R_exit_m = 0.0115,
)

# Assumed nozzle contour: two cosine arcs through the throat radius.
function _tum7_radius(t, x)
    x <= t.x_N_m && return t.R_ch_m
    x <= t.x_t_m && return t.R_t_m + (t.R_ch_m - t.R_t_m) *
                           (1 + cos(π * (x - t.x_N_m) / (t.x_t_m - t.x_N_m))) / 2
    t.R_t_m + (t.R_exit_m - t.R_t_m) * (1 - cos(π * (x - t.x_t_m) / (t.x_e_m - t.x_t_m))) / 2
end

# Heat load [MW] and wetted area [m²] between two axial stations.
function _tum7_load(t, gas, a, b; n = 400)
    c_star = t.p_c_Pa * π * t.R_t_m^2 / t.m_dot_kg_s
    Q = A = 0.0
    dx = (b - a) / n
    for i in 1:n
        x = a + (i - 0.5) * dx
        r = _tum7_radius(t, x)
        ε = max(1.0, (r / t.R_t_m)^2)
        M = ε < 1.0001 ? 1.0 : mach_from_area_ratio(ε, gas.γ_gas; supersonic = x >= t.x_t_m)
        h, T_aw, _ = bartz_htc_local(t.p_c_Pa, 2t.R_t_m, c_star, gas.mu_g, gas.cp_g, gas.Pr_g,
                                     gas.T_c_K, gas.γ_gas; area_ratio = ε, M, T_wall_K = t.T_wall_K)
        dA = 2π * r * hypot(dx, _tum7_radius(t, x + dx / 2) - _tum7_radius(t, x - dx / 2))
        Q += h * (T_aw - t.T_wall_K) * 1e-6 * dA
        A += dA
    end
    (; Q, A)
end

# Computed / measured: segment C, then D and nozzle together (axial conduction moves heat
# from D to the nozzle, so only their sum is usable).
function _tum7_ratios(t, gas)
    C = _tum7_load(t, gas, t.x_C_m, t.x_D_m)
    D = _tum7_load(t, gas, t.x_D_m, t.x_N_m)
    N = _tum7_load(t, gas, t.x_N_m, t.x_e_m)
    (C = C.Q / C.A / t.q_C, DN = (D.Q + N.Q) / (t.q_D * D.A + t.q_N * N.A))
end

@testset "Bartz against TUM CH₄/O₂ calorimetry" begin
    s = AerospikeSpec()
    p = _TUM7.props
    sets = (
        aerospike = (; p.T_c_K, s.γ_gas, s.mu_g, s.cp_g, s.Pr_g),
        empirical = combustion_spec_kwargs(p; transport_mode = :bartz_empirical),
        cantera   = combustion_spec_kwargs(p; transport_mode = :cantera),
    )
    # T0 = T_c (ideal), then T0 = η²·T_c with the measured c* efficiency η = 0.945 (assumption)
    ideal = map(g -> _tum7_ratios(_TUM7, g), sets)
    real  = map(g -> _tum7_ratios(merge(_TUM7, (R_exit_m = 0.014,)),
                                  merge(g, (T_c_K = 0.945^2 * g.T_c_K,))), sets)
    for (k, hi, lo) in ((:aerospike, (1.71, 1.62), (1.48, 1.34)),
                        (:empirical, (1.66, 1.59), (1.44, 1.32)),
                        (:cantera,   (2.24, 2.13), (1.94, 1.76)))
        @test ideal[k].C  ≈ hi[1] rtol = 0.01
        @test ideal[k].DN ≈ hi[2] rtol = 0.01
        @test real[k].C   ≈ lo[1] rtol = 0.01
        @test real[k].DN  ≈ lo[2] rtol = 0.01
    end
end

@testset "Aerospike hot_gas_factor" begin
    @test AerospikeSpec().hot_gas_factor == 1.0
    for bad in (0.0, -1.0, NaN, Inf)
        @test_throws ErrorException AerospikeSpec(hot_gas_factor = bad)
    end

    # h_g alone is scaled, at a fixed wall temperature
    low, up = AerospikeSpec(hot_gas_factor = 0.7), AerospikeSpec(hot_gas_factor = 1.2)
    gas = (area_ratio = 1.5, M = 0.45)
    nom = AerospikeSpec()
    b1 = GaSdf._bartz_film(nom, 0.01, 1800.0, gas, 700.0)
    raw = bartz_htc_local(nom.p_c_Pa, 0.01, 1800.0, nom.mu_g, nom.cp_g, nom.Pr_g, nom.T_c_K,
                          nom.γ_gas; gas..., T_wall_K = 700.0)
    @test b1 === raw
    b2 = GaSdf._bartz_film(low, 0.01, 1800.0, gas, 700.0)
    @test b2.h_g == 0.7 * b1.h_g
    @test (b2.T_aw, b2.σ) == (b1.T_aw, b1.σ)

    # The 1D march, rib callback, lip and ridge all see the factor once
    a0 = size_aerospike_engine(nom; verbose = false)
    a1 = size_aerospike_engine(low; verbose = false)
    a2 = size_aerospike_engine(up; verbose = false)
    @test a0.feasible && !a1.feasible               # a reduced film never validates a sizing
    @test a1.T_wall_hot_K < a0.T_wall_hot_K < a2.T_wall_hot_K
    @test a1.A_throat_mm2 == a0.A_throat_mm2 && a1.Isp_s == a0.Isp_s
    # mu^0.2 scales h_g the same way without touching T_aw: an independent route to 0.7 h_g
    eq = size_aerospike_engine(AerospikeSpec(mu_g = 0.7^5 * nom.mu_g); verbose = false)
    @test a1.T_wall_hot_K ≈ eq.T_wall_hot_K rtol = 1e-9
    @test a1.T_wall_cowl_K ≈ eq.T_wall_cowl_K rtol = 1e-9
    r1, re = GaSdf._aerospike_fast_rib_2d(a1), GaSdf._aerospike_fast_rib_2d(eq)
    @test r1.T_max_K ≈ re.T_max_K rtol = 1e-9
    l1, le = solve_cowl_lip_2d(a1), solve_cowl_lip_2d(eq)
    @test l1.T_wall_hot_max_K ≈ le.T_wall_hot_max_K rtol = 1e-9
    d1, de = solve_spike_ridge_2d(a1), solve_spike_ridge_2d(eq)
    @test d1.T_ridge_max_K ≈ de.T_ridge_max_K rtol = 1e-9
    t1 = audit_aerospike_thermal_2d(a1; verbose = false)
    @test maximum(r -> r.T_2d_jh_rough_K, (t1.rib_up, t1.rib_dn, t1.rib_cowl)) ≈ r1.T_max_K rtol = 0.01
    # 3D wall laws, including the plume and tile-shielded rim
    laws(a) = GaSdf._aerospike_wall_laws(a, nothing, 0.5, 100.0, 100.0, a.cooling;
                                         smooth = false, plume = 0.25, rim_plume = 0.25,
                                         rim_tile_R = 8e-4).laws
    L0, L1, Le = laws(a0), laws(a1), laws(eq)
    @test length(L0) == length(L1) == length(Le)
    @test all(isapprox(x.h, y.h; rtol = 1e-6) for (x, y) in zip(L1, Le))
    @test L1[1].h ≈ 0.7 .* L0[1].h && L1[1].T_fluid == L0[1].T_fluid
    @test occursin("SENSITIVITY", sprint(show, a1)) && !occursin("SENSITIVITY", sprint(show, a0))
    ok, msg = GaSdf._check_aerospike_geometry(aerospike_candidate(low); resolution = 1.0, overhang_max_pct = 5.0)
    @test !ok && occursin("hot_gas_factor", msg)
end
