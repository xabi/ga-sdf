module PeriodicSpecimen

using GaSdf
include("benchmark.jl")
const D = Dutkowski2025

# Keep the published specimen fixed. Each side is simulated at its own mass flow,
# independently of the opposite circuit. No measured heat or pressure enters the solver.
function compare(; n=24, warmup=12, periods=16, samples_per_axis=128)
    cell = GaSdf._measured_hx_cell(measure_tpms_cell(:gyroid;
        L_cell_mm=D.PITCH_MM, wall_t_mm=D.WALL_MM, samples_per_axis))
    function transport(spec, side)
        t = GaSdf._hx_periodic_side(spec, cell, D.PITCH_MM, D.FRONT_M2, side;
                                  n, warmup, periods, lattice_speed=0.014, heat=true)
        t.settled && t.heat.converged || error("Unresolved specimen at $n³: $t")
        t
    end
    hot = map(m -> transport(D.conditions(m, 7.94), :hot), D.HOT_KG_H)
    map(D.benchmark(; samples_per_axis).flows) do f
        cold = transport(D.conditions(first(D.HOT_KG_H), f.cold_kg_h), :cold)
        low, high = map(hot, D.HOT_KG_H) do h, m
            c = GaSdf._with_transport(cell, h.k, cold.k, h.heat.h_ratio, cold.heat.h_ratio)
            D.performance(c, m, f.cold_kg_h)
        end
        # The pressure taps include the ends. Report the core alone for comparison.
        dp_core_Pa = cold.dp_cell_lbm_Pa * D.LENGTH_M / (D.PITCH_MM * 1e-3)
        (; n, f.cold_kg_h, f.Q_read_min_W, f.Q_read_max_W,
           Q_periodic_at_8_W=low.Q_W, Q_periodic_at_25_W=high.Q_W,
           f.dp_read_Pa, dp_core_Pa, max_drift=max(cold.drift, maximum(t.drift for t in hot)),
           max_energy_error=max(cold.heat.energy_error, maximum(t.heat.energy_error for t in hot)))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    dir = normpath(@__DIR__, "../../output/dutkowski_2025")
    mkpath(dir)
    rows = compare()
    D.write_csv(joinpath(dir, "periodic.csv"), rows)
    foreach(println, rows)
end

end
