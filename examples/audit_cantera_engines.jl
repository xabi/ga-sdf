# =============================================================================
# examples/audit_cantera_engines.jl — Impact of Cantera real CH₄/O₂ equilibrium
# vs current hardcoded gas constants on AerospikeSpec & RocketEngineSpec
#
# Read-only 1D/2D diagnostic (does NOT alter default engine specs, zero 3D voxel
# builds). Explicitly brackets BOTH:
#   1. First-law enthalpy bookkeeping:
#      - `:cryo_liquid` (tank 90/114 K + compression, zero regen double-count)
#        → global propulsion baseline for c* and Isp.
#      - `:dual_regen` / `:bell_regen` (injector-face stagnation enthalpy)
#        → physical inviscid core-flow state for wall heat transfer (T_aw / h_g),
#        since wall heat loss stays primarily in the boundary layer (NOT a net
#        Isp gain in a closed regenerative loop).
#   2. Bartz transport-property convention (`transport_mode`):
#      - `:cantera`         — Cantera Chapman-Enskog frozen μ_g & Pr_frozen
#      - `:bartz_empirical` — classic Eucken Pr = 4γ_f/(9γ_f-5) & empirical μ
#        paired with Bartz's 0.026 constant (shifts h_g by ~35% -> ~150 K on walls!)
#
# Caveats:
#   - 3D voxel conduction map is NOT rerun here; compare 1D/2D to 1D/2D only.
#   - Aerospike 1D sizing keeps fixed Q_ox_feed_W + Q_ox_torus_W = 145 kW
#     calibrated from the prior 3D map under the old hardcoded h_g.
#
# Pass `--live` on the CLI to also query Cantera shifting-equilibrium nozzle
# expansion (`cantera_combustion`) via `uv run` for exact Isp_vac / Isp_SL.
# =============================================================================

using Printf
using GaSdf

const RUN_LIVE = "--live" in ARGS

bartz_transport(mu_g, cp_g, Pr_g) = (mu_g^0.2) * cp_g / (Pr_g^0.6)
cstar_ideal(T_c, γ, M) = sqrt((R_univ / M) * T_c) / vandenkerckhove(γ)

function report_gas_row(label, T_c, M, γ, mu, cp, Pr, cstar_eq=NaN, x_o2=NaN)
    bt = bartz_transport(mu, cp, Pr)
    bt_base = bartz_transport(9.0e-5, 2250.0, 0.72)
    cs_id = cstar_ideal(T_c, γ, M)
    err_pct = isnan(cstar_eq) ? NaN : 100.0 * (cs_id / cstar_eq - 1.0)
    @printf("  %-30s | Tc=%6.1f K | M=%5.2f | γ=%5.3f | μ=%5.2fe-5 | cp=%6.1f | Pr=%5.3f | Bartz=%+5.1f%% | c*_id=%6.1f (vs eq %+4.2f%%) | X_O2=%5.2f%%\n",
            label, T_c, M * 1e3, γ, mu * 1e5, cp, Pr, 100.0 * (bt / bt_base - 1.0),
            cs_id, err_pct, 100.0 * x_o2)
end

function audit_aerospike_case(label::String, spec::AerospikeSpec;
                              live_t_ox::Float64 = 90.0, live_t_fuel::Float64 = 114.0,
                              show_live::Bool = false)
    a = size_aerospike_engine(spec; verbose = false)
    au = audit_aerospike_thermal_2d(a; verbose = false)
    c_star_1d = spec.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    @printf("  %-32s | feas=%-5s | c*=%6.1f | Isp_vac=%5.1f | Isp_SL=%5.1f | At=%4.0f | 1D=%3.0f/%3.0f/%3.0f K | 2D_rib=%3.0f/%3.0f/%3.0f | ridge=%5.1f | lip=%5.1f K | h_g=%4.1f\n",
            label, string(a.feasible), c_star_1d, a.Isp_s, a.Isp_sl_s, a.A_throat_mm2,
            au.cooling_jh_rough.fuel_up.T_wall_hot_max_K,
            au.cooling_jh_rough.fuel_down.T_wall_hot_max_K,
            au.cooling_jh_rough.ox.T_wall_hot_max_K,
            au.rib_up.T_2d_jh_rough_K,
            au.rib_dn.T_2d_jh_rough_K,
            au.rib_cowl.T_2d_jh_rough_K,
            au.ridge_rough.T_ridge_max_K,
            au.lip_rough.T_wall_hot_max_K,
            a.h_g_W_m2K * 1e-3)
    if RUN_LIVE && show_live
        lv = cantera_combustion(; p_c_Pa = spec.p_c_Pa, OF_ratio = spec.OF_ratio,
                                T_ox_K = live_t_ox, T_fuel_K = live_t_fuel,
                                expansion_ratio = spec.expansion_ratio)
        @printf("    ↳ Cantera shifting 1D          | c*_eq=%6.1f | Isp_vac_eq=%5.1f | Isp_SL_adapt=%5.1f | M_e_eq=%4.2f | T_e=%6.1f K | X_O2=%5.2f%%\n",
                lv.c_star_eq, lv.Isp_vac_eq_s, lv.Isp_sl_adapted_eq_s, lv.M_exit_eq, lv.T_exit_K, 100.0 * lv.X_O2)
    end
    return (; a, au)
end

function audit_rocket_case(label::String, spec::RocketEngineSpec;
                           live_t_ox::Float64 = 90.0, live_t_fuel::Float64 = 114.0,
                           show_live::Bool = false)
    e = size_rocket_engine(spec; verbose = false)
    au = audit_rocket_thermal_2d(e; verbose = false)
    @printf("  %-32s | feas=%-5s | c*=%6.1f | Isp_vac=%5.1f | At=%4.0f | 1D_base=%3.0f K | 1D_JH(r..s)=%3.0f..%4.0f | 2D_rib(r..s)=%3.0f..%4.0f | h_g=%4.1f | dp=%.2f\n",
            label, string(e.feasible), e.nozzle.c_star_m_s, e.nozzle.Isp_s,
            π * e.nozzle.R_throat_mm^2,
            e.nozzle.T_wall_hot_K,
            au.cooling_jh_rough.T_wall_hot_max_K,
            au.cooling_jh_fixed.T_wall_hot_max_K,
            au.rib_jh_rough.T_wall_hot_max_K,
            au.rib_jh_smooth.T_wall_hot_max_K,
            e.nozzle.h_g_W_m2K * 1e-3,
            e.nozzle.dp_Pa * 1e-6)
    if RUN_LIVE && show_live
        lv = cantera_combustion(; p_c_Pa = spec.p_c_Pa, OF_ratio = spec.OF_ratio,
                                T_ox_K = live_t_ox, T_fuel_K = live_t_fuel,
                                expansion_ratio = spec.expansion_ratio)
        @printf("    ↳ Cantera shifting 1D          | c*_eq=%6.1f | Isp_vac_eq=%5.1f | Isp_SL_fixed=%5.1f | M_e_eq=%4.2f | T_e=%6.1f K | X_O2=%5.2f%%\n",
                lv.c_star_eq, lv.Isp_vac_eq_s, lv.Isp_amb_eq_s, lv.M_exit_eq, lv.T_exit_K, 100.0 * lv.X_O2)
    end
    return (; e, au)
end

println("=================================================================================================================================")
println("  Cantera CH₄/O₂ Chemical Equilibrium Audit vs Hardcoded Gas Constants (ga-sdf)")
println("  • :cryo_liquid = tank enthalpy (global c*/Isp energy balance, no regen double-counting)")
println("  • :dual_regen / :bell_regen = physical core-flow stagnation enthalpy for wall T_aw/h_g (NOT a net Isp gain)")
println("  • transport_mode bracket: :bartz_empirical (Eucken Pr / empirical μ) .. :cantera (Chapman-Enskog frozen Pr/μ)")
println("  • Note: 1D/2D only (no 3D voxel map rerun); aerospike 1D keeps fixed 145 kW lip heat from old h_g.")
println("=================================================================================================================================")

println("\n1. Chamber Gas Properties, Bartz Transport Factor & c*_ideal(T_c, γ, M) Coherence")
report_gas_row("Hardcoded baseline", 3550.0, 0.020, 1.20, 9.0e-5, 2250.0, 0.72)
for (lbl, pc, of, inl) in (
        ("20 bar OF=3.2 cryo",       2.0e6, 3.2, :cryo_liquid),
        ("20 bar OF=3.2 dual_regen", 2.0e6, 3.2, :dual_regen),
        ("20 bar OF=3.8 dual_regen", 2.0e6, 3.8, :dual_regen),
        ("30 bar OF=3.2 cryo",       3.0e6, 3.2, :cryo_liquid),
        ("30 bar OF=3.2 bell_regen", 3.0e6, 3.2, :bell_regen))
    pr = combustion_props(:methalox, pc, of; inlet = inl)
    kw_c = combustion_spec_kwargs(pr; gamma_mode = :eq, transport_mode = :cantera)
    kw_b = combustion_spec_kwargs(pr; gamma_mode = :eq, transport_mode = :bartz_empirical)
    report_gas_row(lbl * " [:cantera]",    kw_c.T_c_K, kw_c.M_mol, kw_c.γ_gas, kw_c.mu_g, kw_c.cp_g, kw_c.Pr_g, pr.c_star_eq, pr.X_O2)
    report_gas_row(lbl * " [:bartz_emp]",  kw_b.T_c_K, kw_b.M_mol, kw_b.γ_gas, kw_b.mu_g, kw_b.cp_g, kw_b.Pr_g, pr.c_star_eq, pr.X_O2)
end

println("\n2. Aerospike 20 bar, O/F = 3.2 (Norris rough JH n=0.4, 25% lip plume; h_g in kW/m²K)")
kw20_cr_c = combustion_spec_kwargs(:methalox, 2.0e6, 3.2; inlet = :cryo_liquid, gamma_mode = :eq, transport_mode = :cantera)
kw20_cr_b = combustion_spec_kwargs(:methalox, 2.0e6, 3.2; inlet = :cryo_liquid, gamma_mode = :eq, transport_mode = :bartz_empirical)
kw20_dr_c = combustion_spec_kwargs(:methalox, 2.0e6, 3.2; inlet = :dual_regen,  gamma_mode = :eq, transport_mode = :cantera)
kw20_dr_b = combustion_spec_kwargs(:methalox, 2.0e6, 3.2; inlet = :dual_regen,  gamma_mode = :eq, transport_mode = :bartz_empirical)
audit_aerospike_case("Hardcoded (master)",              AerospikeSpec())
audit_aerospike_case("cryo :eq [:bartz_emp] (Isp ref)", AerospikeSpec(; kw20_cr_b...))
audit_aerospike_case("cryo :eq [:cantera]   (Isp ref)", AerospikeSpec(; kw20_cr_c...); live_t_ox = 90.0, live_t_fuel = 114.0, show_live = true)
audit_aerospike_case("dual_regen :eq [:bartz_emp]",     AerospikeSpec(; kw20_dr_b...))
audit_aerospike_case("dual_regen :eq [:cantera]",       AerospikeSpec(; kw20_dr_c...); live_t_ox = 245.0, live_t_fuel = 492.0, show_live = true)

println("\n3. Aerospike 20 bar, O/F = 3.8 (unregulated 9 MPa LOX; dual_regen core-flow)")
kw38_dr_b = combustion_spec_kwargs(:methalox, 2.0e6, 3.8; inlet = :dual_regen, gamma_mode = :eq, transport_mode = :bartz_empirical)
kw38_dr_c = combustion_spec_kwargs(:methalox, 2.0e6, 3.8; inlet = :dual_regen, gamma_mode = :eq, transport_mode = :cantera)
audit_aerospike_case("Hardcoded O/F=3.8",               AerospikeSpec(; OF_ratio = 3.8))
audit_aerospike_case("dual_reg O/F=3.8 [:bartz_emp]",   AerospikeSpec(; OF_ratio = 3.8, kw38_dr_b...))
audit_aerospike_case("dual_reg O/F=3.8 [:cantera]",     AerospikeSpec(; OF_ratio = 3.8, kw38_dr_c...); live_t_ox = 245.0, live_t_fuel = 492.0, show_live = true)

println("\n4. Classic Bell RocketEngine 30 bar, O/F = 3.2 (ε = 6; bell_regen core-flow vs cryo Isp ref)")
kwb_cr_c = combustion_spec_kwargs(:methalox, 3.0e6, 3.2; inlet = :cryo_liquid, gamma_mode = :eq, transport_mode = :cantera)
kwb_br_b = combustion_spec_kwargs(:methalox, 3.0e6, 3.2; inlet = :bell_regen,  gamma_mode = :eq, transport_mode = :bartz_empirical)
kwb_br_c = combustion_spec_kwargs(:methalox, 3.0e6, 3.2; inlet = :bell_regen,  gamma_mode = :eq, transport_mode = :cantera)
audit_rocket_case("Hardcoded (master)",                 RocketEngineSpec())
audit_rocket_case("cryo :eq [:cantera] (Isp ref)",      RocketEngineSpec(; kwb_cr_c...); live_t_ox = 90.0, live_t_fuel = 114.0, show_live = true)
audit_rocket_case("bell_regen :eq [:bartz_emp]",        RocketEngineSpec(; kwb_br_b...))
audit_rocket_case("bell_regen :eq [:cantera]",          RocketEngineSpec(; kwb_br_c...); live_t_ox = 90.0, live_t_fuel = 340.0, show_live = true)

println("\nDone. (Defaults in AerospikeSpec / RocketEngineSpec were NOT modified.)")
