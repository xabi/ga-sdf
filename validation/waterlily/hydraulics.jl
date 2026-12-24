module GyroidFlow

using WaterLily
include("../lbm/unsteady/case.jl")

# AutoBody differentiates the level set to normalize distances near the wall.
# Keep the trig functions generic so that they also work on ForwardDiff duals.
function gyroid(op)
    (; tau, g_base) = GaSdf._tpms_cell_parameters(:gyroid, op.pitch, op.p.wall_t_mm)
    sign = op.side === :hot ? 1f0 : -1f0
    half = Float32(op.n/2)
    k = Float32(2π/op.n)
    scale = Float32(g_base*op.pitch/op.n)
    AutoBody() do x,t
        a,b,c = (x .- half) .* k
        ψ = (sin(a)*cos(b) + sin(b)*cos(c) + sin(c)*cos(a))/1.5f0
        (sign*ψ - tau)/scale
    end
end

# The pressure is periodic. Its missing mean gradient is supplied as a
# spatially uniform acceleration at both stages of the momentum step.
function drive!(flow,u,t; acceleration)
    # Bind the slice once so GPU broadcast sees identical lhs/rhs and avoids a copy.
    v = @view flow.f[:,:,:,3]
    v .+= acceleration
end

function simulation(dims,body,ν; mem=Array)
    Simulation(dims,(0,0,0),dims[3]; U=1, ν, body, perdir=(1,2,3),
               Δt=0.1, T=Float32, mem)
end

# Integrate all axial faces, including the BDIM transition band exactly once.
# Dividing by the number of z planes gives area-integrated flow in grid units.
function flux(sim)
    u = sim.flow.u
    sum(@view u[2:end-1,2:end-1,2:end-1,3]) / (size(u,3)-2)
end

function run_flow(sim,target; warmup=WARMUP, periods=PERIODS, report=identity,
                  on_step=nothing)
    target > 0 && warmup >= 1 && periods >= 2 && iseven(periods) ||
        throw(ArgumentError("need a positive flux, warmup and two equal windows"))
    n = sim.L
    rows = NamedTuple[]
    integral = 0.0
    ratio = flux(sim)/target
    for period in 1:(warmup+periods)
        stop = period*n
        pressure = flow = 0.0
        start = sim.clock.t
        while sim.clock.t < stop-1e-6
            c = sim.clock
            # Cap the initial acceleration step and finish each crossing exactly.
            isfinite(c.Δt) && c.Δt > 1e-5 || error("unstable time step at t=$(c.t)")
            dt = Float32(min(c.Δt, 0.5, stop-c.t))
            sim.clock = WaterLily.Clock(c.t,c.it,dt,c.Δt⁰)
            # PI in crossing-time units. Neither gain uses the LBM result.
            err = 1-ratio
            integral += 40*err*dt/n
            acceleration = Float32((12*err + integral)/n)
            sim_step!(sim; remeasure=false, udf=drive!, acceleration,
                      poisson_kwargs=(;tol=1e-4,itmx=48))
            isnothing(on_step) || on_step(sim)
            next = flux(sim)/target
            isfinite(next) && abs(next)<4 || error("unstable flux at t=$(c.t)")
            pressure += Float64(dt)*acceleration*n
            flow += dt*(next+ratio)/2
            ratio = next
        end
        elapsed = sim.clock.t-start
        row = (; period=period-warmup, gradient=pressure/elapsed,
                 flow_ratio=flow/elapsed, steps=sim.clock.it)
        report(row)
        period > warmup && push!(rows,row)
    end
    dp = [r.gradient for r in rows]
    mid = periods÷2
    drift = abs(mean(dp[1:mid])-mean(dp[mid+1:end]))/abs(mean(dp))
    flow_error = mean(r.flow_ratio for r in rows)-1
    (; gradient=mean(dp), drift, flow_error, steps=sim.clock.it,
       max_iterations=maximum(sim.pois.n))
end

function plates(width)
    # Plane Poiseuille, Re based on mean speed and full gap kept at 40.
    length_z, ν = width÷2, width/40
    half = Float32(width/2)
    body = AutoBody((x,t)->half-abs(x[1]-(half+8f0)))
    sim = simulation((width+16,8,length_z),body,ν)
    r = run_flow(sim,width*8; warmup=16, periods=8)
    exact = 12ν*length_z/width^2
    (; r..., exact, error=r.gradient/exact-1)
end

end
