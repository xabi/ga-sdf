include("hydraulics.jl")
using .GyroidFlow: GaSdf, operating_point, gyroid, simulation, run_flow, WARMUP, PERIODS

const OUT = normpath(@__DIR__, "../../output/waterlily")

# Compare whole-device drops using the same path lengths and header allowance
# as validation/lbm/unsteady/compare.jl. Only the core gradient is simulated.
function pressure_model(op)
    (; side, p, pitch, R, L, cell, water) = op
    ref = GaSdf._eval_hx_candidate(p,pitch,R,L,cell)
    path_mm = side === :hot ? L : ref.L_active_mm+R/2
    v = side === :hot ? ref.v_hot_m_s : ref.v_cold_m_s
    (; pitches=path_mm/pitch, header=1.25water.ρ*v^2)
end

function benchmark(side; n=48, warmup=WARMUP, periods=PERIODS, mem=Array,
                   dir=OUT, synchronize=()->nothing)
    op = operating_point(side,n)
    (; water, dx, target, mask) = op
    # One unit of velocity is the mean pore speed of the LBM reference.
    area = count(mask)/n
    U = target/(area*dx^2)
    ν = water.μ/(water.ρ*U*dx)
    sim = simulation((n,n,n),gyroid(op),ν; mem)
    scale = water.ρ*U^2
    mkpath(dir)
    path = joinpath(dir,"$(side)_$(n)_$(warmup)_$(periods).csv")
    println("Starting $side n=$n, U=$U m/s, target=$target m³/s, array=",typeof(sim.flow.u))
    flush(stdout)
    synchronize()
    start = time_ns()
    r = open(path,"w") do io
        println(io,"period,dp_cell_Pa,flow_m3_s,steps,elapsed_s")
        function report(row)
            synchronize()
            elapsed = (time_ns()-start)*1e-9
            dp = row.gradient*scale
            println(io,join((row.period,dp,row.flow_ratio*target,row.steps,elapsed),','))
            flush(io)
            if row.period % 4 == 0 || row.period == 1-warmup
                println(side," ",row.period,"/",periods," dp=",round(dp;digits=2),
                        " Pa, flow ratio=",round(row.flow_ratio;digits=5),
                        ", steps=",row.steps,", seconds=",round(elapsed;digits=1))
                flush(stdout)
            end
        end
        run_flow(sim,area; warmup, periods, report)
    end
    dp_cell_Pa = r.gradient*scale
    (; pitches, header) = pressure_model(op)
    dp_Pa = dp_cell_Pa*pitches + header
    (; side, n, warmup, periods, target_m3_s=target, dp_cell_Pa, dp_Pa,
       r.flow_error, r.drift, r.steps, r.max_iterations)
end

if abspath(PROGRAM_FILE) == @__FILE__
    n = parse(Int,get(ENV,"HX_GRID","48"))
    sides = isempty(ARGS) ? (:hot,:cold) : Symbol.(ARGS)
    for side in sides
        r = benchmark(side; n)
        @show r
        flush(stdout)
    end
end
