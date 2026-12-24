include("../../waterlily/hydraulics.jl")
using .GyroidFlow: operating_point, gyroid, simulation, run_flow, WARMUP, PERIODS,
                   PREHEAT, SPEED, OUTPUT, WaterLily
using Serialization, LinearAlgebra
include("transport.jl")
include("mac.jl")

function capture_mac(side)
    op = operating_point(side)
    (; n, water, dx, target, mask) = op
    area = count(mask)/n
    U = target/(area*dx^2)
    body = gyroid(op)
    # Check every cell, including the periodic seam, before starting the run.
    for i in CartesianIndices(mask)
        x = WaterLily.loc(0, i+CartesianIndex(1,1,1))
        (WaterLily.sdf(body,x) >= 0) == mask[i] || error("mask mismatch at $i")
    end
    sim = simulation(size(mask),body,water.μ/(water.ρ*U*dx))
    g = TransientHeat.geometry(mask,dx,water,op.wet)
    indices = mac_indices(g,size(mask))
    buf = Vector{Float32}(undef,length(indices)+1)
    checks = round(Int,1/(2SPEED))
    interval_s = n*dx/(U*checks)
    base = joinpath(OUTPUT,"mac",string(side))
    mkpath(dirname(base))
    total = (PREHEAT+PERIODS)*checks
    println("Starting $side $(n)³, $(length(indices)) faces, wet=$(op.wet), voxel=$(g.voxel_area)")
    flush(stdout)
    start = time()
    r = open(base*".bin","w") do io
        index = 0
        previous = 0.0
        function sample(sim)
            t = Float64(sim.clock.t)
            while index <= total
                at = (WARMUP-PREHEAT)*n + index*n/checks
                at > t && break
                w = (at-previous)/(t-previous)
                mac_frame!(buf,indices,sim.flow.u⁰,sim.flow.u,w,U)
                write(io,buf)
                index += 1
            end
            previous = t
        end
        function report(row)
            if row.period % 4 == 0
                flush(io)
                println(side," ",row.period,"/",PERIODS," frames=",index," seconds=",round(time()-start;digits=1))
                flush(stdout)
            end
            if row.period == 0
                serialize(base*"_timing.jls",(; checks, interval_s, op.wet, op.dx, indices))
            end
        end
        run_flow(sim,area; report, on_step=sample)
    end
    @assert filesize(base*".bin") == (total+1)*sizeof(buf)
    dp_Pa = r.gradient*water.ρ*U^2
    @show dp_Pa r
    @assert abs(r.flow_error) < 0.005 && r.drift < 0.05 && dp_Pa > 0
    serialize(base*"_flow.jls",(; dp_Pa, r...))
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    foreach(capture_mac,Symbol.(ARGS))
end
