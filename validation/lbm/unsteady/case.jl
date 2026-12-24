using GaSdf, Statistics, Serialization, StaticArrays

const GRID = parse(Int, get(ENV, "HX_GRID", "64"))
const ROOT = normpath(@__DIR__, "../../../output/lbm/unsteady_141cm3")
grid_dir(n) = n == 64 ? ROOT : joinpath(ROOT, "n$n")
sgs_dir(n,cs) = cs == 0.17 ? grid_dir(n) : joinpath(grid_dir(n),"cs$cs")
const OUTPUT = grid_dir(GRID)
const WARMUP = 32
const PERIODS = 64
const PREHEAT = 16
const SPEED = 0.009

function operating_point(side, n=GRID)
    side in (:hot, :cold) || throw(ArgumentError("choose hot or cold"))
    p = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2)
    R, L, pitch = 22.2, 91.088, 8.0
    cell = GaSdf._measured_hx_cell(measure_tpms_cell(p.tpms; L_cell_mm=pitch,
                                    wall_t_mm=p.wall_t_mm, samples_per_axis=128))
    mask = tpms_cell_mask(p.tpms; L_cell_mm=pitch, wall_t_mm=p.wall_t_mm, n, side)
    water, mass = side === :hot ? (p.fluid_hot, p.m_dot_hot_kg_s) :
                                  (p.fluid_cold, p.m_dot_cold_kg_s)
    dx = pitch*1e-3/n
    target = mass/water.ρ * (pitch*1e-3)^2 / (π*(R*1e-3)^2)
    wet = cell.wet*(pitch*1e-3)^3
    Dh = GaSdf._hx_diameter_m(cell)
    (; p, R, L, pitch, cell, side, n, water, mask, dx, target, wet, Dh)
end

function steady_heat(op, flow)
    h = periodic_heat(op.mask, flow; water=op.water, wet_area_m2=op.wet, Dh_m=op.Dh)
    h.converged || error("heat solve failed, residual $(h.residual)")
    h
end
