include("case.jl")

# Preserve the original Float64 average. Only the replay file is rounded to Float32.
function capture(side; cs=0.17)
    op = operating_point(side)
    dir = sgs_dir(GRID,cs)
    mkpath(dir)
    base = joinpath(dir, string(side))
    buf = Vector{SVector{3,Float32}}(undef, count(op.mask))
    println("Starting $side on $(op.n)³, Cs=$cs, $(length(buf)) fluid voxels, $(op.target) m³/s")
    flush(stdout)
    t0 = time()
    flow = open(base*".bin", "w") do io
        function record(s)
            i, checks = s.index, s.checks_per_period
            if i == 0
                serialize(base*"_timing.jls", (; checks, s.interval_s))
            end
            if i >= -PREHEAT*checks
                @. buf = s.velocity_lattice * s.velocity_scale
                write(io, buf)
            end
            if i % (4*checks) == 0
                flush(io)
                println(side, " ", WARMUP+i÷checks, "/", WARMUP+PERIODS, " periods, ", round(time()-t0; digits=1), " s")
                flush(stdout)
            end
        end
        lbm_mean_flow(op.mask; dx_m=op.dx, target_flow_m3_s=op.target, water=op.water,
                      lattice_speed=SPEED, smagorinsky=cs, warmup=WARMUP,
                      periods=PERIODS, on_sample=record)
    end
    serialize(base*"_flow.jls", flow)
    @assert filesize(base*".bin") == sizeof(buf)*(1+(PREHEAT+PERIODS)*flow.checks_per_period)
    @show flow.settled flow.dp_Pa flow.drift flow.mach flow.mass_error flow.flow_error
    open(base*"_history.csv","w") do io
        println(io,"period_after_warmup,dp_cell_Pa,flow_m3_s")
        for (i,(dp,q)) in enumerate(zip(flow.pressure_samples_Pa,flow.flow_samples_m3_s))
            println(io,join((i/flow.checks_per_period,dp,q),','))
        end
    end
    flow.settled || error("flow checks failed")
    h = steady_heat(op, flow)
    @show h.h_W_m2K h.Nu h.residual h.energy_error
    flush(stdout)
end
if abspath(PROGRAM_FILE) == @__FILE__
    cs = parse(Float64,get(ENV,"HX_CS","0.17"))
    foreach(side -> capture(side; cs), Symbol.(ARGS))
end
