using GaSdf

const SPEC = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2)
function geometry(pitch)
    GaSdf._measured_hx_cell(measure_tpms_cell(SPEC.tpms; L_cell_mm=pitch,
                            wall_t_mm=SPEC.wall_t_mm, samples_per_axis=128))
end

function sample(pitch, radius, side)
    p = GaSdf._hx_periodic_side(SPEC, geometry(pitch), pitch, π*(radius*1e-3)^2, side;
                               n=32, warmup=16, periods=16, lattice_speed=0.008)
    (; pitch_mm=pitch, radius_mm=radius, side, p.Re, p.dp_cell_lbm_Pa,
       p.drift, p.mach, p.flow_error, p.mass_error, p.settled)
end

if abspath(PROGRAM_FILE) == @__FILE__
    for (i, arg) in enumerate(ARGS)
        pitch, radius, side = split(arg, ',')
        side in ("hot", "cold") || error("expected pitch,radius,hot or pitch,radius,cold")
        row = sample(parse(Float64,pitch), parse(Float64,radius), Symbol(side))
        i == 1 && println(join(keys(row), ','))
        println(join(values(row), ','))
        flush(stdout)
    end
end
