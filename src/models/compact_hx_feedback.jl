# The two circuits of these periodic cells differ only by symmetry. Average
# the numerical samples to keep the common hydraulic diameter used by the HX.
_measured_hx_cell(m) = _HXCell(m.porosity_total / 2, m.a_mid_m2_m3,
                               (m.a_hot_m2_m3 + m.a_cold_m2_m3) / 2)

# Interpolate porosity and dimensionless areas (a*L) against wall thickness
# divided by pitch. At fixed wall thickness the latter is proportional to 1/L.
function _hx_interpolant(measurements)
    pitches = sort!(collect(keys(measurements)))
    cells = [_measured_hx_cell(measurements[L]) for L in pitches]
    function predict(L)
        i = searchsortedfirst(pitches, L)
        pitches[i] == L && return cells[i]
        a, b = pitches[i-1], pitches[i]
        x, y = cells[i-1], cells[i]
        w = (1/L - 1/a) / (1/b - 1/a)
        _HXCell((1-w)*x.porosity + w*y.porosity,
                ((1-w)*a*x.mid + w*b*y.mid) / L,
                ((1-w)*a*x.wet + w*b*y.wet) / L)
    end
end

# Reusing the last thermal correction everywhere can alternate between a large
# and a small core. Interpolate only between simulated radii at the same pitch.
# A new pitch gets the last estimate until its own direct check.
function _hx_transport_estimate(samples, L, R, fallback)
    points = get(samples, L, nothing)
    isnothing(points) && return fallback
    i = searchsortedfirst(points, (R, fallback); by=first)
    i == 1 && return first(points)[2]
    i > length(points) && return last(points)[2]
    r1, a = points[i-1]
    r2, b = points[i]
    R == r2 && return b
    w = (R-r1)/(r2-r1)
    map((x, y) -> (1-w)*x + w*y, a, b)
end

function _hx_residual(predicted, checked)
    checked === nothing && return Inf
    fields = (:porosity_fluid, :a_surf_m2_m3, :Dh_mm, :Q_W, :dp_hot_Pa, :dp_cold_Pa)
    maximum(fields) do key
        x, y = getproperty(predicted, key), getproperty(checked, key)
        abs(x - y) / max(abs(y), eps(Float64))
    end
end

"""
    hx_lbm_friction(s::CompactHXSizing, side; n=32, warmup=16, periods=16,
                    lattice_speed=0.009) → NamedTuple

Run the periodic LBM (`lbm_mean_flow`, TRT + shear-improved Smagorinsky) on one
labyrinth (`side = :hot` or `:cold`) of the sized cell at its operating flow:
the circuit flow per unit frontal area, applied to one `L_cell × L_cell` cell.
Returns `k = dp_cell_lbm_Pa / dp_cell_1d_Pa`, the multiplier of the 1D core friction
factor at the sizing's own velocity, hydraulic diameter and Reynolds number,
with the LBM checks (`settled`, `drift`, `mach`, `flow_error`).
"""
function hx_lbm_friction(s::CompactHXSizing, side::Symbol; n::Int=32, warmup::Int=16,
                         periods::Int=16, lattice_speed=0.009)
    side in (:hot, :cold) || throw(ArgumentError("side must be :hot or :cold (got :$side)"))
    p = s.spec
    area = π * (s.R_core_mm * 1e-3)^2
    Dh = s.Dh_mm * 1e-3
    cell = _HXCell(s.porosity_fluid, s.a_surf_m2_m3, 4 * s.porosity_fluid / Dh)
    _hx_periodic_side(p, cell, s.L_cell_mm, area, side; n, warmup, periods, lattice_speed)
end

# One flow field drives both pressure loss and heat transfer. Keep only scalar
# diagnostics in the search cache. The specimen benchmark can use a rectangular front.
function _hx_periodic_side(p, cell, L_cell_mm, area, side; n, warmup, periods,
                           lattice_speed=0.009, heat=false, wall_model=:molecular,
                           Pr_t=nothing, heat_max_iters=20000)
    fl, m_dot = side === :hot ? (p.fluid_hot, p.m_dot_hot_kg_s) :
                               (p.fluid_cold, p.m_dot_cold_kg_s)
    pitch = L_cell_mm * 1e-3
    Dh = _hx_diameter_m(cell)
    v = m_dot / (fl.ρ * cell.porosity * area)
    Re = max(reynolds(fl.ρ, v, Dh, fl.μ), 1.0)
    target = m_dot / fl.ρ * pitch^2 / area
    mask = tpms_cell_mask(p.tpms; L_cell_mm, wall_t_mm=p.wall_t_mm, n, side)
    r = lbm_mean_flow(mask; dx_m=pitch/n, target_flow_m3_s=target, water=fl,
                      warmup, periods, lattice_speed)
    tc = _tpms_constants(p.tpms)
    dp_1d = darcy_pressure_drop(_hx_friction_1d(tc, Re), pitch, Dh, fl.ρ, v)
    flow = (; side, k=r.dp_Pa / dp_1d, dp_cell_lbm_Pa=r.dp_Pa, dp_cell_1d_Pa=dp_1d, Re, n, warmup, periods, lattice_speed,
             r.settled, r.drift, r.mach, r.flow_error, r.mass_error)
    heat && r.settled || return (; flow..., heat=nothing)
    t = periodic_heat(mask, r; water=fl, wet_area_m2=cell.wet*pitch^3, Dh_m=Dh,
                      wall_model, Pr_t, max_iters=heat_max_iters)
    h_1d = _hx_htc(tc, fl, Re, Dh)
    thermal = (; t.converged, t.h_W_m2K, t.Nu, h_ratio=t.h_W_m2K/h_1d, t.residual,
                t.energy_error, t.iterations, t.wall_model, t.Pr_t, t.scheme)
    (; flow..., heat=thermal)
end

function _hx_transport_status(hot, cold, heat)
    hot.settled && cold.settled || return :flow_unsettled
    heat && !(hot.heat.converged && cold.heat.converged) && return :heat_unconverged
    :ok
end

"""
    solve_compact_hx(spec; feedback=true, thermal=:correlation, friction=:correlation,
                     wall_model=:molecular, Pr_t=nothing, heat_max_iters=20000, max_iterations=20,
                     tolerance=0.01, samples_per_axis=128, resolution=0.6f0,
                     lbm_grid=32, lbm_warmup=16, lbm_periods=16, lattice_speed=0.009, verbose=true)

Size a compact HX, measure the proposed periodic cell and re-evaluate the
same geometry. Enrich a local interpolation table until the maximum relative
error in porosity, mid-area, hydraulic diameter, duty and pressure drops is
within tolerance AND the measured design meets the original constraints.
The tolerance never relaxes the constraints. Only the final candidate is
voxelized at `resolution` mm and tested for circuit connectivity and separation.

`friction=:lbm` (requires `feedback=true`) also runs the periodic LBM on both
labyrinths of each checked cell (`hx_lbm_friction`, `lbm_grid³`) and multiplies the
1D core friction factor of each circuit by the measured ratio `k`. The search is
repeated with these multipliers until the design, and therefore the LBM operating
point, is stable. Runs are cached by pitch, radius and side.

`thermal=:periodic` selects `friction=:lbm` automatically. On each side the same
velocity field feeds `periodic_heat` (TVD, optional `wall_model=:kader` and `Pr_t`).
Measured / correlated convection ratios guide the search. Each final coefficient
comes from the checked geometry. The wall resistance, counterflow effectiveness
and header losses still use the global model. Fittings and print roughness are
outside the simulation. A fixed point on one grid is not a mesh study.

Unsettled flow (`:flow_unsettled`) or an unsuccessful energy solve
(`:heat_unconverged`) stops the search without accepting a sizing. Inspect
`history[end].lbm` for the failed side. `thermal_correction` contains both
sides' heat diagnostics in periodic mode (nothing for a skipped solve).

Returns `status` (:converged, :max_iterations, :infeasible, :topology_failed
or :analytical for feedback=false), `converged`, `iterations`, `history`,
`analytical`, `sizing`, `model`, `verification`, `friction_audit` (1D mode, see
`audit_hx_friction`, also emitted as a warning) and `friction_correction` (LBM mode:
the `hot` and `cold` results of `hx_lbm_friction` behind the final sizing). A history
entry contains the proposed sizing, cell measurement, checked sizing (nothing for
rejected geometry), residual and, in LBM mode, `lbm`. Infeasibility is limited to
the search grid. A failed or unfinished search has no final sizing or model.
"""
function solve_compact_hx(spec::CompactHXSpec; feedback::Bool=true, thermal::Symbol=:correlation,
                          friction::Symbol=thermal === :periodic ? :lbm : :correlation,
                          wall_model::Symbol=:molecular, Pr_t=nothing, heat_max_iters::Int=20000,
                          max_iterations::Int=20, tolerance::Real=0.01, samples_per_axis::Int=128,
                          resolution::Real=0.6f0, lbm_grid::Int=32, lbm_warmup::Int=16,
                          lbm_periods::Int=16, lattice_speed=0.009, verbose::Bool=true)
    max_iterations > 0 || throw(ArgumentError("max_iterations must be positive"))
    isfinite(tolerance) && tolerance >= 0 || throw(ArgumentError("invalid tolerance"))
    samples_per_axis >= 4 || throw(ArgumentError("samples_per_axis must be at least 4"))
    isfinite(resolution) && resolution > 0 || throw(ArgumentError("invalid resolution"))
    0 < spec.cell_min_mm <= spec.cell_max_mm || throw(ArgumentError("invalid cell bounds"))
    friction in (:correlation, :lbm) ||
        throw(ArgumentError("friction must be :correlation or :lbm (got :$friction)"))
    use_lbm = friction === :lbm
    use_lbm && !feedback && throw(ArgumentError("friction=:lbm requires feedback=true"))

    thermal in (:correlation, :periodic) || throw(ArgumentError("unknown thermal model"))
    heat = thermal === :periodic
    heat && !use_lbm && throw(ArgumentError("thermal=:periodic requires friction=:lbm"))
    wall_model in (:molecular, :kader) || throw(ArgumentError("invalid wall_model"))
    isnothing(Pr_t) || (Pr_t isa Real && isfinite(Pr_t) && Pr_t > 0) ||
        throw(ArgumentError("Pr_t must be finite and positive"))
    !heat && (wall_model !== :molecular || !isnothing(Pr_t)) &&
        throw(ArgumentError("wall_model and Pr_t require thermal=:periodic"))
    heat_max_iters > 0 || throw(ArgumentError("heat_max_iters must be positive"))

    analytical = _search_compact_hx(spec, (L, R) -> _analytical_hx_cell(spec, L))
    history = NamedTuple[]
    correction = nothing
    function finish(status, sizing=nothing)
        model = verification = friction_audit = nothing
        if sizing !== nothing
            use_lbm || (friction_audit = _warn_hx_friction(sizing))
            model = build_compact_hx(sizing; resolution, verbose)
            verification = verify_hx_separation(model; verbose)
            if !(verification.hot_connected && verification.cold_connected && verification.leak_free)
                status = :topology_failed
            end
        end
        verbose && println("Compact HX: $status")
        (; status, converged=status === :converged, iterations=length(history),
           history, analytical, sizing, model, verification, friction_audit,
           friction_correction=correction,
           thermal_correction=heat && correction !== nothing ?
               (; hot=correction.hot.heat, cold=correction.cold.heat) : nothing)
    end
    if !feedback
        return analytical !== nothing && analytical.feasible ?
               finish(:analytical, analytical) : finish(:infeasible)
    end

    # One cache per solve: TPMS family, thickness and sampling stay fixed.
    measurements = Dict{Float64,NamedTuple}()
    function measure(L)
        get!(measurements, L) do
            measure_tpms_cell(spec.tpms; L_cell_mm=L, wall_t_mm=spec.wall_t_mm, samples_per_axis)
        end
    end
    # At fixed pitch and frontal area the periodic flow is independent of core length.
    lbm_runs = Dict{Tuple{Float64,Float64,Symbol},NamedTuple}()
    function lbm(s, cell, side)
        get!(lbm_runs, (s.L_cell_mm, s.R_core_mm, side)) do
            _hx_periodic_side(spec, cell, s.L_cell_mm, π*(s.R_core_mm*1e-3)^2, side;
                              n=lbm_grid, warmup=lbm_warmup, periods=lbm_periods, lattice_speed,
                              heat, wall_model, Pr_t, heat_max_iters)
        end
    end
    samples = Dict{Float64,Vector{Tuple{Float64,NTuple{4,Float64}}}}()
    ratios = (1.0, 1.0, 1.0, 1.0)
    predict(c, L, R) = _with_transport(c, _hx_transport_estimate(samples, L, R, ratios)...)

    for iteration in 1:max_iterations
        if iteration == 1
            proposed = analytical
        else
            # Bracket the search interval so no extrapolation is needed.
            measure(spec.cell_min_mm)
            measure(spec.cell_max_mm)
            interp = _hx_interpolant(measurements)
            proposed = _search_compact_hx(spec, (L, R) -> predict(interp(L), L, R))
        end
        if proposed === nothing || !proposed.feasible
            # An approximate geometry may have excluded a viable pitch.
            proposed = _search_compact_hx(spec, (L, R) -> predict(_measured_hx_cell(measure(L)), L, R))
            proposed === nothing && return finish(:infeasible)
        end

        cell = measure(proposed.L_cell_mm)
        measured = _measured_hx_cell(cell)
        used = _hx_transport_estimate(samples, proposed.L_cell_mm, proposed.R_core_mm, ratios)
        evaluate(factors) = _eval_hx_candidate(spec, proposed.L_cell_mm, proposed.R_core_mm,
                                        proposed.L_core_mm, _with_transport(measured, factors...))
        checked = evaluate(used)
        lbm_step = nothing
        if use_lbm && checked !== nothing
            hot, cold = lbm(checked, measured, :hot), lbm(checked, measured, :cold)
            lbm_step = (; k_hot_used=used[1], k_cold_used=used[2], h_hot_used=used[3],
                        h_cold_used=used[4], hot, cold)
            correction = (; hot, cold)
            status = _hx_transport_status(hot, cold, heat)
            if status !== :ok
                push!(history, (; iteration, proposed, cell, checked=nothing,
                                  residual=Inf, lbm=lbm_step))
                return finish(status)
            end
            ratios = (hot.k, cold.k, heat ? hot.heat.h_ratio : 1.0, heat ? cold.heat.h_ratio : 1.0)
            if heat
                points = get!(samples, proposed.L_cell_mm) do
                    Tuple{Float64,NTuple{4,Float64}}[]
                end
                point = (proposed.R_core_mm, ratios)
                i = searchsortedfirst(points, point; by=first)
                if i > length(points) || points[i][1] != proposed.R_core_mm
                    insert!(points, i, point)
                end
            end
            checked = evaluate(ratios)
        end
        residual = _hx_residual(proposed, checked)
        entry = (; iteration, proposed, cell, checked, residual)
        push!(history, use_lbm ? merge(entry, (; lbm=lbm_step)) : entry)
        if verbose
            @printf("  %2d  cell=%.2f mm  V=%.1f cm³  residual=%.3g  ",
                    iteration, proposed.L_cell_mm, proposed.core_vol_cm3, residual)
            if checked === nothing
                println("rejected cell geometry")
            else
                @printf("Q=%.1f W  ΔP=%.0f/%.0f Pa", checked.Q_W, checked.dp_hot_Pa, checked.dp_cold_Pa)
                use_lbm ? @printf("  k_LBM=%.2f/%.2f\n", ratios[1], ratios[2]) : println()
            end
        end
        proposed.feasible || return finish(:infeasible)
        if checked !== nothing && checked.feasible && residual <= tolerance
            return finish(:converged, checked)
        end
    end
    finish(:max_iterations)
end

"""
    check_compact_hx_grid(result; n, tolerance=0.05)

Repeat both periodic solves on a finer grid at fixed geometry and operating
conditions. Report signed relative changes from the sizing grid. The check
requires both pressures and duty to stay within tolerance and all original
constraints to hold on the finer grid. Two grids only measure sensitivity.
"""
function check_compact_hx_grid(result; n::Int, tolerance::Real=0.05)
    result.converged && result.thermal_correction !== nothing ||
        throw(ArgumentError("need a converged periodic thermal sizing"))
    base = result.friction_correction.hot
    n > base.n || throw(ArgumentError("expected a finer grid"))
    isfinite(tolerance) && tolerance >= 0 || throw(ArgumentError("invalid grid tolerance"))
    s = result.sizing
    cell = _measured_hx_cell(last(result.history).cell)
    hot, cold = map((:hot, :cold)) do side
        _hx_periodic_side(s.spec, cell, s.L_cell_mm, π*(s.R_core_mm*1e-3)^2, side;
                          n, warmup=base.warmup, periods=base.periods, lattice_speed=base.lattice_speed,
                          heat=true, wall_model=base.heat.wall_model, Pr_t=base.heat.Pr_t)
    end
    status = _hx_transport_status(hot, cold, true)
    if status !== :ok
        return (; status, passed=false, hot, cold, sizing=nothing, changes=nothing)
    end
    corrected = _with_transport(cell, hot.k, cold.k, hot.heat.h_ratio, cold.heat.h_ratio)
    sizing = _eval_hx_candidate(s.spec, s.L_cell_mm, s.R_core_mm, s.L_core_mm, corrected)
    changes = (; Q=sizing.Q_W/s.Q_W-1, dp_hot=sizing.dp_hot_Pa/s.dp_hot_Pa-1,
                dp_cold=sizing.dp_cold_Pa/s.dp_cold_Pa-1)
    status = !sizing.feasible ? :constraints_failed :
             maximum(abs, changes) > tolerance ? :grid_sensitive : :within_tolerance
    (; status, passed=status === :within_tolerance, hot, cold, sizing, changes)
end
