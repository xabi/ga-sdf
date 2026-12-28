# ============================================================
#  demo_aerospike_design_loop.jl
#
#  End-to-end demonstration of `src/design_loop.jl` on the
#  toroidal aerospike:
#    1. Automatic multi-constraint repair from a failing baseline
#       (sharp throat corner + un-oversized O₂ trims) at 0.80 mm
#       with paired 0.50 mm confirmation (baseline vs winner +
#       smooth-tube upper bound)
#    2. Paired equal-budget control ablation at 0.50 mm:
#       local −0.35 mm wall thinning at the 3D hotspot vs
#       same −0.35 mm thinning away from the throat arc
#
#  Run: julia -t auto --project=. examples/demo_aerospike_design_loop.jl
# ============================================================

using GaSdf, Printf

function print_eval(tag, ev)
    m = ev.metrics
    @printf("  %-18s | feas=%-5s viol=%d | T_max=%5.1f K (rim0=%5.1f [rdg %5.1f, lip %5.1f], rim25=%5.1f [lip %5.1f]) | trim=%.1f%%/%.1f%% | p_out=%.2f/%.2f MPa | 2D=%.0f K | ovh=%.2f%%/%.2f%% | dP=%.2f/%.2f MPa | m=%.1f kg",
            tag, string(ev.feasible), ev.n_violated,
            m.T_max_K, m.T_rim0_K, m.T_ridge_rim0_K, m.T_lip_rim0_K,
            m.T_rim25_K, m.T_lip_rim25_K,
            100m.trim_ratio_rim0, 100m.trim_ratio_rim25,
            m.p_out_rim0_MPa, m.p_out_rim25_MPa,
            m.rib_2d_max_K, m.overhang_pct, m.severe_overhang_pct,
            m.dp_ch4_MPa, m.dp_lox_MPa, m.mass_kg)
    if hasproperty(m, :T_smooth_rim0_K) && isfinite(m.T_smooth_rim0_K)
        @printf(" | smooth=%.0f K", m.T_smooth_rim0_K)
    end
    println()
    flush(stdout)
end

println("==================================================================")
println("1. 3D-Guided Aerospike Design Loop (geometry-only + 0.50 mm confirm)")
println("==================================================================")

failing = aerospike_candidate(
    AerospikeSpec(r_spike_throat_fillet_mm = 0.0, t_hot_throat_mm = 1.35, ox_trim_oversize = 1.00);
    throat_geometry = :sharp, rim_protection = :none,
)

res = solve_aerospike_design(failing;
                             resolution = 0.80f0,
                             confirm_resolution = 0.50f0,
                             min_improvement = 15.0,
                             max_iterations = 4,
                             max_evaluations = 6,
                             allow_simulation_only = false,
                             confirm = true,
                             verbose = true)

println("\nSummary (0.80 mm loop):")
print_eval("Initial (0.80)", res.initial)
print_eval("Best    (0.80)", res.best)
println("\nSummary (0.50 mm paired confirmation + smooth control):")
print_eval("Initial (0.50)", res.confirmation.initial)
print_eval("Best    (0.50)", res.confirmation.best)
@printf("  0.50 mm ΔT_max = %+.1f K (improved beyond noise floor: %s)\n",
        res.confirmation.delta_objective, string(res.confirmation.improved))

println("\n==================================================================")
println("2. Paired Equal-Budget Control Ablation at 0.50 mm")
println("==================================================================")
cmp = aerospike_control_comparison(; resolution = 0.50f0, verbose = true)
print_eval("Baseline (0.50)", cmp.baseline)
print_eval("Guided   (0.50)", cmp.guided)
print_eval("Control  (0.50)", cmp.control)
@printf("  T_ridge_rim0: Δ_guided = %+.1f K  vs  Δ_control = %+.1f K  (guided beats control beyond %.0f K noise floor: %s)\n",
        cmp.delta_guided, cmp.delta_control, cmp.min_improvement, string(cmp.guided_beats_control))
