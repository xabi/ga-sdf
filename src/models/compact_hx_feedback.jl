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

function _hx_residual(predicted, checked)
    checked === nothing && return Inf
    fields = (:porosity_fluid, :a_surf_m2_m3, :Dh_mm, :Q_W, :dp_hot_Pa, :dp_cold_Pa)
    maximum(fields) do key
        x, y = getproperty(predicted, key), getproperty(checked, key)
        abs(x - y) / max(abs(y), eps(Float64))
    end
end

"""
    solve_compact_hx(spec; feedback=true, max_iterations=20, tolerance=0.01,
                     samples_per_axis=128, resolution=0.6f0, verbose=true)

Size a compact HX, measure the proposed periodic cell and re-evaluate the
same geometry. Enrich a local interpolation table until the maximum relative
error in porosity, mid-area, hydraulic diameter, duty and pressure drops is
within tolerance AND the measured design meets the original constraints.
The tolerance never relaxes the constraints. Only the final candidate is
voxelized at `resolution` mm and tested for circuit connectivity and separation.

Returns `status` (:converged, :max_iterations, :infeasible, :topology_failed
or :analytical for feedback=false), `converged`, `iterations`, `history`,
`analytical`, `sizing`, `model` and `verification`. A history entry contains
the proposed sizing, cell measurement, checked sizing (nothing for rejected
geometry) and residual. Infeasibility is limited to the search grid. A failed
or unfinished search has no final sizing or model.
"""
function solve_compact_hx(spec::CompactHXSpec; feedback::Bool=true, max_iterations::Int=20,
                          tolerance::Real=0.01, samples_per_axis::Int=128,
                          resolution::Real=0.6f0, verbose::Bool=true)
    max_iterations > 0 || throw(ArgumentError("max_iterations must be positive"))
    isfinite(tolerance) && tolerance >= 0 || throw(ArgumentError("invalid tolerance"))
    samples_per_axis >= 4 || throw(ArgumentError("samples_per_axis must be at least 4"))
    isfinite(resolution) && resolution > 0 || throw(ArgumentError("invalid resolution"))
    0 < spec.cell_min_mm <= spec.cell_max_mm || throw(ArgumentError("invalid cell bounds"))

    analytical = _search_compact_hx(spec, L -> _analytical_hx_cell(spec, L))
    history = NamedTuple[]
    function finish(status, sizing=nothing)
        model = verification = nothing
        if sizing !== nothing
            model = build_compact_hx(sizing; resolution, verbose)
            verification = verify_hx_separation(model; verbose)
            if !(verification.hot_connected && verification.cold_connected && verification.leak_free)
                status = :topology_failed
            end
        end
        verbose && println("Compact HX: $status")
        (; status, converged=status === :converged, iterations=length(history),
           history, analytical, sizing, model, verification)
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

    for iteration in 1:max_iterations
        if iteration == 1
            proposed = analytical
        else
            # Bracket the search interval so no extrapolation is needed.
            measure(spec.cell_min_mm)
            measure(spec.cell_max_mm)
            proposed = _search_compact_hx(spec, _hx_interpolant(measurements))
        end
        if proposed === nothing || !proposed.feasible
            # An approximate geometry may have excluded a viable pitch.
            proposed = _search_compact_hx(spec, L -> _measured_hx_cell(measure(L)))
            proposed === nothing && return finish(:infeasible)
        end

        cell = measure(proposed.L_cell_mm)
        checked = _eval_hx_candidate(spec, proposed.L_cell_mm, proposed.R_core_mm,
                                     proposed.L_core_mm, _measured_hx_cell(cell))
        residual = _hx_residual(proposed, checked)
        push!(history, (; iteration, proposed, cell, checked, residual))
        if verbose
            @printf("  %2d  cell=%.2f mm  V=%.1f cm³  residual=%.3g  ",
                    iteration, proposed.L_cell_mm, proposed.core_vol_cm3, residual)
            if checked === nothing
                println("rejected cell geometry")
            else
                @printf("Q=%.1f W  ΔP=%.0f/%.0f Pa\n",
                        checked.Q_W, checked.dp_hot_Pa, checked.dp_cold_Pa)
            end
        end
        proposed.feasible || return finish(:infeasible)
        if checked !== nothing && checked.feasible && residual <= tolerance
            return finish(:converged, checked)
        end
    end
    finish(:max_iterations)
end
