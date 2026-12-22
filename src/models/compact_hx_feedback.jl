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
    fl, m_dot, v, Re = side === :hot ?
        (p.fluid_hot,  p.m_dot_hot_kg_s,  s.v_hot_m_s,  s.Re_hot) :
        (p.fluid_cold, p.m_dot_cold_kg_s, s.v_cold_m_s, s.Re_cold)
    pitch = s.L_cell_mm * 1e-3
    target = m_dot / fl.ρ * pitch^2 / (π * (s.R_core_mm * 1e-3)^2)
    mask = tpms_cell_mask(p.tpms; L_cell_mm=s.L_cell_mm, wall_t_mm=p.wall_t_mm, n, side)
    r = lbm_mean_flow(mask; dx_m=pitch/n, target_flow_m3_s=target, water=fl,
                      warmup, periods, lattice_speed)
    f_1d = _hx_friction_1d(_tpms_constants(p.tpms), Re)
    dp_1d = darcy_pressure_drop(f_1d, pitch, s.Dh_mm * 1e-3, fl.ρ, v)
    (; side, k=r.dp_Pa / dp_1d, dp_cell_lbm_Pa=r.dp_Pa, dp_cell_1d_Pa=dp_1d, Re, n,
       settled=r.settled, drift=r.drift, mach=r.mach, flow_error=r.flow_error)
end

"""
    solve_compact_hx(spec; feedback=true, friction=:correlation, max_iterations=20,
                     tolerance=0.01, samples_per_axis=128, resolution=0.6f0,
                     lbm_grid=32, lbm_warmup=16, lbm_periods=16, verbose=true)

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
point, is stable. Heat transfer keeps the 1D Nusselt correlation. Fittings, ends and
print roughness stay outside the LBM; the core drop is accurate to about ±6 % in
grid at Re 1 400–4 000 (docs/validation_hx.md). Each LBM costs tens of seconds;
runs are cached per design.

Returns `status` (:converged, :max_iterations, :infeasible, :topology_failed
or :analytical for feedback=false), `converged`, `iterations`, `history`,
`analytical`, `sizing`, `model`, `verification`, `friction_audit` (1D mode, see
`audit_hx_friction`, also emitted as a warning) and `friction_correction` (LBM mode:
the `hot` and `cold` results of `hx_lbm_friction` behind the final sizing). A history
entry contains the proposed sizing, cell measurement, checked sizing (nothing for
rejected geometry), residual and, in LBM mode, `lbm`. Infeasibility is limited to
the search grid. A failed or unfinished search has no final sizing or model.
"""
function solve_compact_hx(spec::CompactHXSpec; feedback::Bool=true, friction::Symbol=:correlation,
                          max_iterations::Int=20, tolerance::Real=0.01, samples_per_axis::Int=128,
                          resolution::Real=0.6f0, lbm_grid::Int=32, lbm_warmup::Int=16,
                          lbm_periods::Int=16, verbose::Bool=true)
    max_iterations > 0 || throw(ArgumentError("max_iterations must be positive"))
    isfinite(tolerance) && tolerance >= 0 || throw(ArgumentError("invalid tolerance"))
    samples_per_axis >= 4 || throw(ArgumentError("samples_per_axis must be at least 4"))
    isfinite(resolution) && resolution > 0 || throw(ArgumentError("invalid resolution"))
    0 < spec.cell_min_mm <= spec.cell_max_mm || throw(ArgumentError("invalid cell bounds"))
    friction in (:correlation, :lbm) ||
        throw(ArgumentError("friction must be :correlation or :lbm (got :$friction)"))
    use_lbm = friction === :lbm
    use_lbm && !feedback && throw(ArgumentError("friction=:lbm requires feedback=true"))

    analytical = _search_compact_hx(spec, L -> _analytical_hx_cell(spec, L))
    history = NamedTuple[]
    correction = nothing
    function finish(status, sizing=nothing)
        model = verification = friction_audit = nothing
        if sizing !== nothing
            if use_lbm
                for c in (correction.hot, correction.cold)
                    c.settled || @warn "LBM friction not settled; treat the pressure drop as unresolved" c.side c.drift c.flow_error
                end
            else
                friction_audit = _warn_hx_friction(sizing)
            end
            model = build_compact_hx(sizing; resolution, verbose)
            verification = verify_hx_separation(model; verbose)
            if !(verification.hot_connected && verification.cold_connected && verification.leak_free)
                status = :topology_failed
            end
        end
        verbose && println("Compact HX: $status")
        (; status, converged=status === :converged, iterations=length(history),
           history, analytical, sizing, model, verification, friction_audit,
           friction_correction=use_lbm ? correction : nothing)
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
    lbm_runs = Dict{Tuple{Float64,Float64,Float64,Symbol},NamedTuple}()
    function lbm(s, side)
        get!(lbm_runs, (s.L_cell_mm, s.R_core_mm, s.L_core_mm, side)) do
            hx_lbm_friction(s, side; n=lbm_grid, warmup=lbm_warmup, periods=lbm_periods)
        end
    end
    k_hot = k_cold = 1.0
    with_k(c) = _with_friction(c, k_hot, k_cold)

    for iteration in 1:max_iterations
        if iteration == 1
            proposed = analytical
        else
            # Bracket the search interval so no extrapolation is needed.
            measure(spec.cell_min_mm)
            measure(spec.cell_max_mm)
            interp = _hx_interpolant(measurements)
            proposed = _search_compact_hx(spec, L -> with_k(interp(L)))
        end
        if proposed === nothing || !proposed.feasible
            # An approximate geometry may have excluded a viable pitch.
            proposed = _search_compact_hx(spec, L -> with_k(_measured_hx_cell(measure(L))))
            proposed === nothing && return finish(:infeasible)
        end

        cell = measure(proposed.L_cell_mm)
        eval_k(kh, kc) = _eval_hx_candidate(spec, proposed.L_cell_mm, proposed.R_core_mm,
                                            proposed.L_core_mm,
                                            _with_friction(_measured_hx_cell(cell), kh, kc))
        checked = eval_k(k_hot, k_cold)
        lbm_step = nothing
        if use_lbm && checked !== nothing
            # The LBM point uses the measured cell at its own flow; re-check with the new k.
            hot, cold = lbm(checked, :hot), lbm(checked, :cold)
            lbm_step = (; k_hot_used=k_hot, k_cold_used=k_cold, hot, cold)
            k_hot, k_cold = hot.k, cold.k
            correction = (; hot, cold)
            checked = eval_k(k_hot, k_cold)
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
                use_lbm ? @printf("  k_LBM=%.2f/%.2f\n", k_hot, k_cold) : println()
            end
        end
        proposed.feasible || return finish(:infeasible)
        if checked !== nothing && checked.feasible && residual <= tolerance
            return finish(:converged, checked)
        end
    end
    finish(:max_iterations)
end
