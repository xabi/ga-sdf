module Dutkowski2025

using GaSdf
using Printf
using Statistics: mean
include("plot.jl")
include("hydraulics.jl")

# Article §§2–3. Assume all 2×2×10 cells are active. Never optimize the specimen.
const PITCH_MM = 20.0
const WALL_MM = 0.5
const FRONT_M2 = (2 * PITCH_MM / 1000)^2
const LENGTH_M = 10 * PITCH_MM / 1000
const CAD_M2 = 0.0495
const DH_MM = 11.3
const HOT_KG_H = (8.0, 25.0)

function conditions(hot_kg_h, cold_kg_h)
    CompactHXSpec(tpms=:gyroid, wall_t_mm=WALL_MM, k_wall_W_mK=15.0,
        fluid_hot=fluid(:water_40C), fluid_cold=fluid(:water_20C),
        T_hot_in_K=273.15+49.5, T_cold_in_K=273.15+8.8,
        m_dot_hot_kg_s=hot_kg_h/3600, m_dot_cold_kg_s=cold_kg_h/3600)
end

# Manual marker centers in original PNGs, (0,0) at upper left. See README.
pixels(name) = [parse.(Float64, split(line, ',')) for line in readlines(joinpath(@__DIR__, name))[2:end]]

function thermal_points()
    map(pixels("thermal_pixels.csv")) do row
        cold, Re_cold, x5, y5, x6, y6 = row
        Re5 = 400 + 900*(x5-157)/(2416-157)
        Re6 = 400 + 900*(x6-161)/(2529-161)
        abs(Re5-Re6) <= 2 || error("Mismatched markers in figures 5 and 6: $row")
        Q = 550 - 400*(y5-37)/(1600-37)
        U = 500 - 350*(y6-42)/(1646-42)
        (; cold_kg_h=cold, Re_cold, Re_hot=Re6, Q_read_W=Q, U_read_W_m2K=U)
    end
end

function pressure_points()
    map(pixels("pressure_pixels.csv")) do row
        cold, Re_cold, x7, y7, x8, y8 = row
        Re7 = 200 + 1200*(x7-155)/(2535-155)
        Re8 = 1500*(x8-210)/(2534-210)
        abs(Re7-Re_cold) <= 2 || error("Mismatched cold flow in figure 7: $row")
        abs(Re8-Re_cold) <= 2 || error("Mismatched cold flow in figure 8: $row")
        (; cold_kg_h=cold, Re_cold, dp_read_Pa=1800*(1573-y7)/(1573-47),
           f_read=30*(1500-y8)/(1500-42))
    end
end

performance(cell, hot, cold) = GaSdf._hx_performance(
    conditions(hot, cold), cell, FRONT_M2, LENGTH_M, LENGTH_M, LENGTH_M)

function benchmark(; samples_per_axis=128)
    m = measure_tpms_cell(:gyroid; L_cell_mm=PITCH_MM, wall_t_mm=WALL_MM, samples_per_axis)
    cell = GaSdf._measured_hx_cell(m)
    D = GaSdf._hx_diameter_m(cell)
    A = cell.mid * FRONT_M2 * LENGTH_M
    tc = GaSdf._tpms_constants(:gyroid)
    # Conditional comparison only. No mass flow inferred from experimental Q or U.
    thermal = map(thermal_points()) do p
        spec = conditions(first(HOT_KG_H), p.cold_kg_h)
        hh = GaSdf._hx_htc(tc, spec.fluid_hot, p.Re_hot, D)
        hc = GaSdf._hx_htc(tc, spec.fluid_cold, p.Re_cold, D)
        U = GaSdf._hx_overall_U(spec, cell, hh, hc) * A / CAD_M2
        (; p..., U_at_Re_W_m2K=U, U_error_pct=100*(U/p.U_read_W_m2K - 1))
    end
    # Hot flow is only given as an interval. Keep the two endpoint calculations
    # separate from the digitized extrema. Δp_cold depends only on cold flow.
    flows = map(pressure_points()) do p
        measured = filter(t -> t.cold_kg_h == p.cold_kg_h && t.Re_cold == p.Re_cold, thermal)
        lo, hi = extrema(t.Q_read_W for t in measured)
        low, high = map(h -> performance(cell, h, p.cold_kg_h), HOT_KG_H)
        (; p..., Re_model=low.cold.Re, dp_model_Pa=low.cold.dp,
           dp_error_pct=100*(low.cold.dp/p.dp_read_Pa - 1),
           Q_read_min_W=lo, Q_read_max_W=hi, Q_at_8_W=low.Q_W, Q_at_25_W=high.Q_W)
    end
    errors = [t.U_error_pct for t in thermal]
    hydraulics = hydraulic_checks(flows, cell, samples_per_axis)
    (; samples_per_axis, A_m2=A, Dh_mm=D*1000, thermal, flows, hydraulics,
       U_bias_pct=mean(errors), U_MAPE_pct=mean(abs, errors))
end

function write_csv(path, rows)
    open(path, "w") do io
        println(io, join(keys(first(rows)), ','))
        for row in rows
            println(io, join((@sprintf("%.6g", x) for x in row), ','))
        end
    end
end

function report(result, dir)
    mkpath(dir)
    plot_comparison(result, joinpath(dir, "comparison.svg"))
    write_csv(joinpath(dir, "thermal.csv"), result.thermal)
    write_csv(joinpath(dir, "flows.csv"), result.flows)
    write_csv(joinpath(dir, "hydraulics.csv"), result.hydraulics)
    @printf("Gyroid %d³   A = %.5f vs %.5f m²   Dh = %.3f vs %.1f mm\n",
            result.samples_per_axis, result.A_m2, CAD_M2, result.Dh_mm, DH_MM)
    @printf("U at reported Re (%d points): bias %+.1f%%, MAPE %.1f%%\n",
            length(result.thermal), result.U_bias_pct, result.U_MAPE_pct)
    println("Cold kg/h   Re paper/model   Δp paper/model (Pa)   Q read (W)   Q model at 8/25 kg/h (W)")
    for f in result.flows
        @printf("%9.2f   %5d / %5.1f      %5.0f / %6.3f       %3.0f–%3.0f         %3.0f / %3.0f\n",
            f.cold_kg_h, f.Re_cold, f.Re_model, f.dp_read_Pa, f.dp_model_Pa,
            f.Q_read_min_W, f.Q_read_max_W, f.Q_at_8_W, f.Q_at_25_W)
    end
    println("Δp includes real connectors in the experiment. The model uses a lumped loss. See README.")
    println("Sensitivity checks only. Circle = 11.3 mm reference, port = 6 mm inner diameter.")
    println("Cold kg/h   Re circle   Implied L (m)   Δp circle (Pa)   Δp core + port (Pa)")
    for h in result.hydraulics
        @printf("%9.2f   %9.1f   %13.3f   %14.2f   %19.2f\n",
                h.cold_kg_h, h.Re_circle, h.L_circle_m, h.dp_circle_Pa, h.dp_with_port_Pa)
    end
    println("Results: ", dir)
end

if abspath(PROGRAM_FILE) == @__FILE__
    report(benchmark(), normpath(@__DIR__, "../../output/dutkowski_2025"))
end

end
