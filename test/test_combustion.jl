using Test
using GaSdf

@testset "Cantera CH4/O2 Combustion Properties" begin
    # 1. Exact grid reproduction (matches scripts/combustion_tables.py output)
    p20_dr = combustion_props(:methalox, 2.0e6, 3.2; inlet = :dual_regen)
    @test p20_dr.propellant === :methalox
    @test p20_dr.inlet === :dual_regen
    @test p20_dr.p_c_Pa ≈ 2.0e6
    @test p20_dr.OF_ratio ≈ 3.2
    @test isapprox(p20_dr.T_c_K, 3441.115; atol = 0.05)
    @test isapprox(p20_dr.M_mol, 0.020441; atol = 1e-5)
    @test isapprox(p20_dr.gamma_frozen, 1.20732; atol = 1e-4)
    @test isapprox(p20_dr.gamma_eq, 1.12757; atol = 1e-4)
    @test isapprox(p20_dr.cp_frozen, 2368.75; atol = 0.5)
    @test isapprox(p20_dr.cp_eq, 8679.49; atol = 2.0)
    @test isapprox(p20_dr.mu_g, 1.00482e-4; rtol = 1e-4)
    @test isapprox(p20_dr.Pr_frozen, 0.59051; atol = 1e-4)
    @test isapprox(p20_dr.c_star_eq, 1866.94; atol = 0.2)
    @test isapprox(p20_dr.c_star_frozen, 1820.27; atol = 0.2)

    # Alias :ch4_o2 gives identical results
    p20_alias = combustion_props(:ch4_o2, 2.0e6, 3.2; inlet = :dual_regen)
    @test p20_alias.T_c_K == p20_dr.T_c_K
    @test p20_alias.c_star_eq == p20_dr.c_star_eq

    # 2. Off-grid bilinear accuracy vs independent Cantera 3.2.0 --query at 25 bar, O/F = 3.3, cryo_liquid
    #    Reference values from scripts/combustion_tables.py --query --pc-bar 25 --of 3.3 --t-ox 90 --t-fuel 114 --eps 6
    off = combustion_props(:methalox, 2.5e6, 3.3; inlet = :cryo_liquid)
    @test isapprox(off.T_c_K,        3410.426; rtol = 2e-3)
    @test isapprox(off.M_mol,        0.021121; rtol = 2e-3)
    @test isapprox(off.gamma_frozen, 1.20190;  rtol = 2e-3)
    @test isapprox(off.gamma_eq,     1.12693;  rtol = 2e-3)
    @test isapprox(off.cp_frozen,    2343.41;  rtol = 2e-3)
    @test isapprox(off.cp_eq,        7980.29;  rtol = 5e-3)
    @test isapprox(off.mu_g,         1.0005e-4; rtol = 2e-3)
    @test isapprox(off.Pr_frozen,    0.60340;  rtol = 2e-3)
    @test isapprox(off.c_star_eq,    1828.71;  rtol = 2e-3)
    @test isapprox(off.c_star_frozen, 1785.60; rtol = 2e-3)
    @test isapprox(off.X_O2,         0.02256;  atol = 1.5e-3)

    # 3. Physical invariants across pressures, O/F ratios, and inlet preheat states
    for inlet in (:cryo_liquid, :bell_regen, :dual_regen)
        for p_bar in (10.0, 20.0, 30.0, 60.0, 100.0)
            for of in (2.2, 3.2, 3.8, 4.5)
                pr = combustion_props(:methalox, p_bar * 1e5, of; inlet = inlet)
                @test 2400.0 < pr.T_c_K < 3900.0
                @test 0.014 < pr.M_mol < 0.026
                @test 1.05 < pr.gamma_eq < pr.gamma_frozen < 1.35
                @test pr.cp_eq > pr.cp_frozen > 1800.0
                @test pr.c_star_eq > pr.c_star_frozen > 1500.0
                @test 0.50 < pr.p_throat_ratio < 0.62
                @test pr.T_throat_K < pr.T_c_K
                @test 0.45 < pr.Pr_frozen < 0.75
                @test pr.mu_g > 0.0 && pr.k_frozen > 0.0
                # Consistency of frozen Pr = mu * cp_frozen / k_frozen
                @test isapprox(pr.Pr_frozen, pr.mu_g * pr.cp_frozen / pr.k_frozen; rtol = 2e-3)
                # Major species sum close to 1 (trace radicals H, O, HO2, etc. make up the rest)
                major_sum = pr.X_CO2 + pr.X_CO + pr.X_H2O + pr.X_H2 + pr.X_OH + pr.X_O2
                @test 0.90 < major_sum <= 1.001
            end
        end
    end

    # Higher pressure suppresses dissociation -> higher T_c and higher c* at fixed O/F
    p10 = combustion_props(:methalox, 1.0e6, 3.2; inlet = :cryo_liquid)
    p30 = combustion_props(:methalox, 3.0e6, 3.2; inlet = :cryo_liquid)
    p100 = combustion_props(:methalox, 10.0e6, 3.2; inlet = :cryo_liquid)
    @test p10.T_c_K < p30.T_c_K < p100.T_c_K
    @test p10.c_star_eq < p30.c_star_eq < p100.c_star_eq

    # Regen preheat raises chamber enthalpy -> higher T_c and c*
    p20_cr = combustion_props(:methalox, 2.0e6, 3.2; inlet = :cryo_liquid)
    p20_br = combustion_props(:methalox, 2.0e6, 3.2; inlet = :bell_regen)
    @test p20_cr.T_c_K < p20_br.T_c_K < p20_dr.T_c_K
    @test p20_cr.c_star_eq < p20_br.c_star_eq < p20_dr.c_star_eq

    # Fuel-rich O/F=2.6 has near-zero free O2; O/F=3.8 (unregulated LOX) becomes strongly oxidizing
    p_rich = combustion_props(:methalox, 2.0e6, 2.6; inlet = :dual_regen)
    p_lean = combustion_props(:methalox, 2.0e6, 3.8; inlet = :dual_regen)
    @test p_rich.X_O2 < 0.005
    @test p_lean.X_O2 > 0.055
    @test p_lean.X_O2 > 2.5 * p20_dr.X_O2

    # 4. Out-of-range and unknown-symbol guards (no silent extrapolation)
    @test_throws ArgumentError combustion_props(:kerolox, 2.0e6, 3.2)
    @test_throws ArgumentError combustion_props(:methalox, 2.0e6, 3.2; inlet = :unknown)
    @test_throws DomainError   combustion_props(:methalox, 0.5e6, 3.2)
    @test_throws DomainError   combustion_props(:methalox, 12.0e6, 3.2)
    @test_throws DomainError   combustion_props(:methalox, 2.0e6, 1.8)
    @test_throws DomainError   combustion_props(:methalox, 2.0e6, 5.0)

    # 5. combustion_spec_kwargs helper (gamma_mode + transport_mode) and Spec integration
    kw_eq  = combustion_spec_kwargs(:methalox, 2.0e6, 3.2; inlet = :dual_regen, gamma_mode = :eq)
    kw_fr  = combustion_spec_kwargs(:methalox, 2.0e6, 3.2; inlet = :dual_regen, gamma_mode = :frozen)
    kw_emp = combustion_spec_kwargs(:methalox, 2.0e6, 3.2; inlet = :cryo_liquid,
                                    gamma_mode = :eq, transport_mode = :bartz_empirical)
    @test keys(kw_eq) == (:T_c_K, :M_mol, :γ_gas, :mu_g, :cp_g, :Pr_g)
    @test kw_eq.γ_gas == p20_dr.gamma_eq
    @test kw_fr.γ_gas == p20_dr.gamma_frozen
    @test kw_eq.cp_g  == p20_dr.cp_frozen   # Bartz always uses frozen cp_g
    @test kw_eq.Pr_g  == p20_dr.Pr_frozen
    @test isapprox(kw_emp.Pr_g, 0.825; atol = 0.005)
    @test isapprox(kw_emp.mu_g, 7.06e-5; rtol = 5e-3)
    @test kw_emp.Pr_g > kw_eq.Pr_g && kw_emp.mu_g < kw_eq.mu_g
    @test_throws ArgumentError combustion_spec_kwargs(p20_dr; gamma_mode = :bad)
    @test_throws ArgumentError combustion_spec_kwargs(p20_dr; transport_mode = :bad)

    # Direct splatting into AerospikeSpec, RocketEngineSpec, RegenNozzleSpec
    aspec = AerospikeSpec(; p_c_Pa = 2.0e6, OF_ratio = 3.2, kw_eq...)
    @test aspec.T_c_K == kw_eq.T_c_K
    @test aspec.γ_gas == kw_eq.γ_gas
    asize = size_aerospike_engine(aspec; verbose = false)
    @test isfinite(asize.Isp_s) && isfinite(asize.T_wall_hot_K) && asize.A_throat_mm2 > 0

    kw_bell = combustion_spec_kwargs(:methalox, 3.0e6, 3.2; inlet = :bell_regen)
    rspec = RocketEngineSpec(; p_c_Pa = 3.0e6, OF_ratio = 3.2, kw_bell...)
    @test rspec.T_c_K == kw_bell.T_c_K
    rsize = size_rocket_engine(rspec; verbose = false)
    @test isfinite(rsize.nozzle.Isp_s) && isfinite(rsize.nozzle.T_wall_hot_K)

    # Coherence check: ideal constant-γ c*(T_c, γ_frozen, M) == c_star_frozen, and
    # ideal constant-γ c*(T_c, γ_eq, M) agrees with shifting c_star_eq within 0.2 %
    cstar_ideal_frz = sqrt((R_univ / p20_dr.M_mol) * p20_dr.T_c_K) / vandenkerckhove(p20_dr.gamma_frozen)
    cstar_ideal_eq  = sqrt((R_univ / p20_dr.M_mol) * p20_dr.T_c_K) / vandenkerckhove(p20_dr.gamma_eq)
    @test isapprox(cstar_ideal_frz, p20_dr.c_star_frozen; rtol = 5e-4)
    @test isapprox(cstar_ideal_eq,  p20_dr.c_star_eq;     rtol = 2e-3)

    nspec = RegenNozzleSpec(; p_c_Pa = 3.0e6, OF_ratio = 3.2, kw_bell...)
    @test nspec.Pr_g == kw_bell.Pr_g
end
