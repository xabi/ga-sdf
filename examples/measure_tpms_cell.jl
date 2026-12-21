# julia --project=. examples/measure_tpms_cell.jl
using GaSdf
using Printf

function compare_tpms_cells(; samples_per_axis=256, wall_t_mm=1.2)
    for tpms in (:schwartz_d, :gyroid)
        s = size_compact_hx(CompactHXSpec(; tpms, wall_t_mm); verbose=false)
        m = measure_tpms_cell(s; samples_per_axis)
        @printf("\n%s   L = %.2f mm   wall = %.2f mm   %d³ samples\n",
                tpms, s.L_cell_mm, wall_t_mm, samples_per_axis)
        @printf("%-26s %10s %10s %12s\n", "Quantity", "Sizing", "Cell", "Rel. diff.")
        for (label, predicted, measured) in (
                ("Hot porosity (%)", 100*s.porosity_fluid, 100*m.porosity_hot),
                ("Cold porosity (%)", 100*s.porosity_fluid, 100*m.porosity_cold),
                ("Mid-surface (m²/m³)", s.a_surf_m2_m3, m.a_mid_m2_m3))
            @printf("%-26s %10.3f %10.3f %+11.2f%%\n", label, predicted, measured,
                    100*(measured/predicted - 1))
        end
        @printf("Wetted area (m²/m³)     hot %.3f    cold %.3f\n", m.a_hot_m2_m3, m.a_cold_m2_m3)
        @printf("Volume fractions        fluid %.3f%%    solid %.3f%%\n",
                100*m.porosity_total, 100*m.solid_fraction)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    compare_tpms_cells()
end
