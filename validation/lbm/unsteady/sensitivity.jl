include("compare.jl")

function sensitivity_side(side; n=48, cs=0.17, mac=false, match_area=false)
    dir = mac ? joinpath(grid_dir(n),"mac") : sgs_dir(n,cs)
    base = joinpath(dir,string(side))
    result = base*"_stride1_cfl0.4" * (match_area ? "_area" : "") * ".jls"
    isfile(base*".bin") && mtime(result) >= mtime(base*".bin") ||
        error("missing trace or stale replay at $base")
    timing = deserialize(base*"_timing.jls")
    heat = deserialize(result)
    @assert heat.stride == 1 && heat.cfl == 0.4
    @assert timing.checks == round(Int,1/(2SPEED))
    @assert all(w->w.balance_error < 1e-8 && w.h_W_m2K > 0, (heat.full,heat.early,heat.late))
    if mac
        op = operating_point(side,n)
        flow = deserialize(base*"_flow.jls")
        @assert abs(flow.flow_error) < 0.005 && flow.drift < 0.05
        @assert timing.wet == heat.wet == op.wet && timing.dx == op.dx
        @assert timing.interval_s * timing.checks ≈ count(op.mask)*op.dx^3/op.target
        @assert length(heat.stats) == (PREHEAT+PERIODS)*timing.checks+1
        stats = last(heat.stats, PERIODS*timing.checks)
        scale = mean(r.scale for r in stats)
        correction = mean(r.correction for r in stats)
        mach = viscosity_ratio = ""
    else
        (; op, flow) = recorded_flow(side,n; path=base*"_flow.jls")
        @assert timing.interval_s ≈ 2n*flow.dt_s
        mach = flow.mach
        viscosity_ratio = mean(flow.nu_sgs_m2_s)*op.water.ρ/op.water.μ
        scale = correction = ""
    end
    # For a 1 K/m wall gradient the integrated source is ρ cp Q_v L.
    # Infer the replayed flow independently from heat and thermal storage.
    f = heat.full
    rate = f.heat_W / ((1-f.storage)*op.water.ρ*op.water.cp*n*op.dx)
    replay_error = rate/op.target-1
    @assert abs(replay_error) < 0.005
    (; op, flow, heat, scale, correction, mach, viscosity_ratio, replay_error)
end

function sensitivity_case(name; cs=0.17, mac=false, match_area=false)
    hot = sensitivity_side(:hot; cs, mac, match_area)
    cold = sensitivity_side(:cold; mac, match_area)
    if match_area
        @assert hot.heat.voxel_area == cold.heat.voxel_area
        @assert hot.heat.wet == cold.heat.wet == hot.op.wet
    end
    function duty(window)
        h = getproperty(hot.heat,window)
        c = getproperty(cold.heat,window)
        performance(hot,cold,h.h_W_m2K,c.h_W_m2K)
    end
    (; name, n=hot.op.n, wall_weight=match_area ? hot.op.wet/hot.heat.voxel_area : 1.,
       dp_cell_hot_Pa=hot.flow.dp_Pa, dp_cell_cold_Pa=cold.flow.dp_Pa,
       drift_hot=hot.flow.drift, drift_cold=cold.flow.drift,
       flow_error_hot=hot.flow.flow_error, flow_error_cold=cold.flow.flow_error,
       replay_error_hot=hot.replay_error, replay_error_cold=cold.replay_error,
       mach_hot=hot.mach, nu_sgs_over_nu_hot=hot.viscosity_ratio,
       nu_sgs_over_nu_cold=cold.viscosity_ratio,
       scale_hot=hot.scale, scale_cold=cold.scale,
       correction_hot=hot.correction, correction_cold=cold.correction,
       duty(:full)..., Q_early_W=duty(:early).Q_W, Q_late_W=duty(:late).Q_W,
       storage_hot=hot.heat.full.storage, storage_cold=cold.heat.full.storage,
       storage_late_hot=hot.heat.late.storage, storage_late_cold=cold.heat.late.storage)
end

function sensitivity()
    rows = (sensitivity_case("LBM"),
            sensitivity_case("LBM_Cs_hot_0.15"; cs=0.15),
            sensitivity_case("LBM_area"; match_area=true),
            sensitivity_case("WaterLily_MAC"; mac=true),
            sensitivity_case("WaterLily_MAC_area"; mac=true, match_area=true))
    open(joinpath(grid_dir(48),"sensitivity.csv"),"w") do io
        println(io,join(keys(first(rows)),','))
        for row in rows
            println(io,join(values(row),','))
            println(row)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    sensitivity()
end
