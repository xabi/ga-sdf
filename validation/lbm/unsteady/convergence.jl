include("compare.jl")

# Use all recorded fields at every resolution. Check that the heat calculation
# and the pressure samples belong to the same grid and sampling protocol.
function transient_side(side,n)
    r = recorded_flow(side,n)
    base = joinpath(grid_dir(n),string(side))
    timing = deserialize(base*"_timing.jls")
    @assert timing.checks == r.flow.checks_per_period
    @assert timing.interval_s ≈ 2n*r.flow.dt_s
    result = base*"_stride1_cfl0.4.jls"
    mtime(result) >= mtime(base*"_timing.jls") || error("stale replay for $side at n=$n")
    heat = deserialize(result)
    @assert heat.stride == 1 && heat.cfl == 0.4
    for w in (heat.full, heat.early, heat.late)
        @assert w.balance_error < 1e-8 && w.h_W_m2K > 0
    end
    (; r..., heat)
end

function grid_result(n)
    hot, cold = transient_side(:hot,n), transient_side(:cold,n)
    duty(h,c) = performance(hot,cold,h.h_W_m2K,c.h_W_m2K)
    full = duty(hot.heat.full,cold.heat.full)
    early = duty(hot.heat.early,cold.heat.early)
    late = duty(hot.heat.late,cold.heat.late)
    (; n, dx_mm=1000hot.op.dx, samples=hot.flow.checks_per_period, full...,
       Q_early_W=early.Q_W, Q_late_W=late.Q_W,
       drift_hot=hot.flow.drift, drift_cold=cold.flow.drift,
       mach_hot=hot.flow.mach, mach_cold=cold.flow.mach,
       storage_hot=hot.heat.full.storage, storage_cold=cold.heat.full.storage,
       storage_late_hot=hot.heat.late.storage, storage_late_cold=cold.heat.late.storage)
end

# Same acceptance test as check_compact_hx_grid. Report each h independently
# since the two convection resistances can partially compensate each other.
function grid_change(a,b; tolerance=0.05)
    b.n > a.n || throw(ArgumentError("expected increasing resolutions"))
    changes = (; Q=b.Q_W/a.Q_W-1, dp_hot=b.dp_hot_Pa/a.dp_hot_Pa-1,
                 dp_cold=b.dp_cold_Pa/a.dp_cold_Pa-1)
    status = !b.feasible ? :constraints_failed :
             maximum(abs,changes) > tolerance ? :grid_sensitive : :within_tolerance
    (; coarse=a.n, fine=b.n, changes..., h_hot=b.h_hot_W_m2K/a.h_hot_W_m2K-1,
       h_cold=b.h_cold_W_m2K/a.h_cold_W_m2K-1, status)
end

function convergence(grids=(48,64,80))
    rows = map(grid_result,grids)
    for row in rows
        println(row)
    end
    for i in 2:length(rows)
        println(grid_change(rows[i-1],rows[i]))
    end
    open(joinpath(ROOT,"convergence.csv"),"w") do io
        println(io,join(keys(first(rows)),','))
        for row in rows
            println(io,join(values(row),','))
        end
    end
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) ? convergence() : convergence(parse.(Int,ARGS))
end
