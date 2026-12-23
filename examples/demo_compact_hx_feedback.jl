# julia -t auto --project=. examples/demo_compact_hx_feedback.jl
using GaSdf
using Printf

function demo_compact_hx_feedback(tpms; samples_per_axis=128, resolution=0.6, kwargs...)
    spec = CompactHXSpec(; tpms, wall_t_mm=1.2, Q_target_W=5000.0)
    result = solve_compact_hx(spec; samples_per_axis, resolution, verbose=false, kwargs...)
    @printf("\n%s   target %.0f W   %d³ cell samples   %.2f mm voxels\n",
            tpms, spec.Q_target_W, samples_per_axis, resolution)
    println("Step  Cell(mm)  Core(cm³)  Q predicted→checked(W)  ΔP hot/cold(Pa)   Residual")
    for step in result.history
        p, c = step.proposed, step.checked
        @printf("%4d %9.2f %10.2f %13.1f → ", step.iteration, p.L_cell_mm, p.core_vol_cm3, p.Q_W)
        if c === nothing
            println("no checked sizing (", result.status, ")")
        else
            @printf("%7.1f     %6.0f / %5.0f     %6.2f%%\n",
                    c.Q_W, c.dp_hot_Pa, c.dp_cold_Pa, 100*step.residual)
        end
    end
    println("Status: ", result.status)
    if result.verification !== nothing
        v = result.verification
        println("Voxel connectivity: hot=$(v.hot_connected), cold=$(v.cold_connected), isolated=$(v.leak_free)")
    end
    result
end

if abspath(PROGRAM_FILE) == @__FILE__
    if "--periodic" in ARGS
        result = demo_compact_hx_feedback(:gyroid; thermal=:periodic, lbm_grid=20, lattice_speed=0.0075)
        result.converged || error("Periodic sizing stopped at $(result.status)")
        println(result.sizing)
        if "--refine" in ARGS
            check = check_compact_hx_grid(result; n=24)
            println("Fixed geometry, 20³ → 24³: ", check.status)
            println("Relative changes: ", check.changes)
            check.passed || @warn "Grid check did not pass" check.status
        end
    else
        for tpms in (:schwartz_d, :gyroid)
            demo_compact_hx_feedback(tpms)
        end
    end
end
