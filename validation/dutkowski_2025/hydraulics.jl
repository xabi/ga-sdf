# IAPWS liquid water at 0.1 MPa, Eq. (7), Table 5. Only for the sensitivity check.
function water_viscosity(T_K)
    253.15 <= T_K <= 383.15 || throw(DomainError(T_K))
    t = T_K / 300
    1e-6 * (280.68t^(-1.9) + 511.45t^(-7.7) + 61.131t^(-19.6) + 0.45903t^(-40.0))
end

# Independent check of the area normal to flow. One period suffices since
# the specimen has exactly two periods along each transverse direction.
function cold_sections_mm2(n)
    (; k, tau, is_sd) = GaSdf._tpms_cell_parameters(:gyroid, PITCH_MM, WALL_MM)
    axis = Float32[PITCH_MM * ((i + 0.5) / n - 0.5) for i in 0:n-1]
    map(axis) do z
        open = 0
        for y in axis, x in axis
            open += GaSdf._tpms_scalar(Vec3(x,y,z), k, is_sd) <= -tau
        end
        FRONT_M2 * 1e6 * open / n^2
    end
end

function hydraulic_checks(flows, cell, n)
    amin, amax = extrema(cold_sections_mm2(n))
    tc = GaSdf._tpms_constants(:gyroid)
    D = GaSdf._hx_diameter_m(cell)
    d = DH_MM / 1000
    # Eq. (6) gives a volume per side. V/L is the mean open area if all
    # of that volume belongs to the 200 mm specimen.
    area_from_volume = d * CAD_M2 / (4 * LENGTH_M)
    map(flows) do p
        spec = conditions(first(HOT_KG_H), p.cold_kg_h)
        (; ρ, μ, cp) = spec.fluid_cold
        m = spec.m_dot_cold_kg_s
        v = m / (ρ * cell.porosity * FRONT_M2)
        # Vary only the viscosity in the model Re using Eq. (1) and Q extrema.
        tlo, thi = map((p.Q_read_min_W, p.Q_read_max_W)) do q
            spec.T_cold_in_K + q / (2 * m * cp)
        end

        # Hypothesis A. Apply a circular reference area for both Re and f.
        # Invert Eq. (8) separately. Never feed inferred lengths back into Δp.
        w = pipe_velocity(m/ρ, d)
        Re_circle = reynolds(ρ, w, d, μ)
        L_circle_m = 2 * p.dp_read_Pa * d / (p.f_read * ρ * w^2)
        circle = GaSdf._hx_pressure_losses(tc, Re_circle, LENGTH_M, d, ρ, w)

        # Hypothesis B. Keep the actual model core and use port velocity only
        # for the lumped inlet/outlet losses. Do not add the original headers.
        port = pipe_velocity(m/ρ, 0.006)
        losses = GaSdf._hx_pressure_losses(tc, p.Re_model, LENGTH_M, D, ρ, v; v_header=port)
        (; p.cold_kg_h, p.Re_cold, p.Re_model, p.dp_read_Pa, p.f_read,
           section_min_mm2=amin, section_max_mm2=amax,
           section_mean_mm2=cell.porosity * FRONT_M2 * 1e6,
           section_volume_mm2=area_from_volume * 1e6,
           section_implied_mm2=m*d/(μ*p.Re_cold) * 1e6,
           T_mean_min_C=tlo-273.15, T_mean_max_C=thi-273.15,
           Re_core_min=m*D/(cell.porosity*FRONT_M2*water_viscosity(tlo)),
           Re_core_max=m*D/(cell.porosity*FRONT_M2*water_viscosity(thi)),
           Re_circle, L_circle_m, dp_circle_Pa=circle.core + circle.header,
           v_core_m_s=v, v_port_m_s=port, dp_core_Pa=losses.core,
           dp_with_port_Pa=losses.core + losses.header,
           K_port_required=(p.dp_read_Pa - losses.core)/(0.5 * ρ * port^2))
    end
end
