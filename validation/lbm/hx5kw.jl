module HX5kW

using GaSdf
using Printf
using Statistics
using StaticArrays
include("benchmark.jl")

const OUTPUT = normpath(@__DIR__, "../../output/lbm/hx5kw")

function pipe_check(n; collision::Symbol=:trt)
    water = fluid(:water_20C)
    diameter = 0.010
    speed = 8*water.μ/(water.ρ*diameter)
    mask = [(i-(n+3)/2)^2+(j-(n+3)/2)^2 < (n/2)^2
            for i=1:n+2, j=1:n+2, k=1:1]
    r = lbm_mean_flow(mask; dx_m=diameter/n, water, warmup=32, periods=24,
                      collision, target_flow_m3_s=speed*π*diameter^2/4)
    h = periodic_heat(mask,r; water,wet_area_m2=π*diameter*r.dx_m,Dh_m=diameter)
    exact = 32*water.μ*speed*r.dx_m/diameter^2
    (; r,h,pressure_error=r.dp_Pa/exact-1,Nu_error=h.Nu/(48/11)-1)
end

function design()
    result = solve_compact_hx(CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2,
                              Q_target_W=5000.0); verbose=false)
    result.converged || error("sizing failed: $(result.status)")
    result.sizing
end

# Check the boundary of the earlier TRT dataset before interpreting new runs.
function overlap_check(; lattice_speed=0.009, smagorinsky=0.17, sgs::Symbol=:shear_improved,
                       collision::Symbol=:trt)
    lines = readlines(joinpath(@__DIR__, "friction_samples.csv"))
    names = Tuple(Symbol.(split(first(lines), ',')))
    rows = [NamedTuple{names}(Tuple(parse.(Float64,split(line,',')))) for line in lines[2:end]]
    ref = only(filter(r -> r.pitch_mm == 8 && r.wall_mm == 1.2 && r.Re == 105 && r.n == 32, rows))
    mask = LBMValidation.gyroid_mask(Int(ref.n); pitch_mm=ref.pitch_mm,wall_mm=ref.wall_mm)
    r = lbm_mean_flow(mask; dx_m=ref.pitch_mm*1e-3/ref.n,target_flow_m3_s=ref.target,
                      lattice_speed, smagorinsky, sgs, collision)
    r.settled || error("unstable overlap point")
    (; trt_Pa=ref.dp_lbm, transport_Pa=r.dp_Pa, collision, sgs=r.sgs, relative_change=r.dp_Pa/ref.dp_lbm-1)
end

function operating_point(s, side)
    R = s.R_core_mm/1000
    pitch = s.L_cell_mm/1000
    if side == :hot
        water, mass, Re = s.spec.fluid_hot, s.spec.m_dot_hot_kg_s, s.Re_hot
        path = s.L_core_mm/1000
    elseif side == :cold
        water, mass, Re = s.spec.fluid_cold, s.spec.m_dot_cold_kg_s, s.Re_cold
        path = s.L_active_mm/1000 + R/2
    else
        throw(ArgumentError("unknown side"))
    end
    # Equal flow per unit frontal area. Symmetric passages share a mask.
    target = mass/water.ρ * pitch^2/(π*R^2)
    (; water, target, Re, path, pitch)
end

function hydraulics(s, dir=OUTPUT; grids=(24,32,40), collision::Symbol=:trt)
    mkpath(dir)
    open(joinpath(dir,"hydraulics.csv"), "w") do io
        println(io,"n,side,Re_reference,Re_grid,dp_cell_Pa,dp_core_Pa,flow_error,drift,Ma,mass_error,density_error,settled")
        for n in grids, side in (:cold,:hot)
            (; water,target,Re,path,pitch) = operating_point(s,side)
            mask = LBMValidation.gyroid_mask(n; pitch_mm=s.L_cell_mm, wall_mm=s.spec.wall_t_mm)
            # TRT + shear-improved Smagorinsky has less artificial damping than regularized
            # LBM, so 32³+ needs a 32-period warmup to let the unsteady gyroid flow settle.
            warmup, periods = n >= 32 ? (32,32) : (12,16)
            r = lbm_mean_flow(mask; dx_m=pitch/n, target_flow_m3_s=target, water,
                              collision, warmup, periods)
            Re_grid = reynolds(water.ρ, mean(v->v[3], r.velocity_m_s),s.Dh_mm/1000,water.μ)
            dp_core = r.dp_Pa * path/pitch
            r.settled || @warn "Sampling checks failed. Treat this point as unresolved." n side r.drift
            row = (n,side,Re,Re_grid,r.dp_Pa,dp_core,r.flow_error,r.drift,r.mach,
                   r.mass_error,r.density_error,r.settled)
            println(io,join(row,','))
            flush(io)
            println(join(row,','))
            flush(stdout)
            open(joinpath(dir,"$(side)_$(n)_history.csv"),"w") do out
                println(out,"period,dp_cell_Pa,flow_m3_s")
                for i in eachindex(r.pressure_samples_Pa)
                    println(out,join((i/r.checks_per_period,r.pressure_samples_Pa[i],
                                      r.flow_samples_m3_s[i]),','))
                end
            end
            open(joinpath(dir,"$(side)_$(n)_field.csv"),"w") do out
                println(out,"i,j,k,vx_m_s,vy_m_s,vz_m_s,nu_sgs_m2_s")
                for (p,v,ν) in zip(r.sites,r.velocity_m_s,r.nu_sgs_m2_s)
                    println(out, join((Tuple(p)...,v...,ν),','))
                end
            end
        end
    end
end

function thermal_case(s, cell, dir, n, side; scheme::Symbol=:tvd, Pr_t=nothing,
                      wall_model::Symbol=:molecular)
    (; water,pitch,target) = operating_point(s,side)
    mask = LBMValidation.gyroid_mask(n; pitch_mm=s.L_cell_mm, wall_mm=s.spec.wall_t_mm)
    sites = findall(mask)
    lines = readlines(joinpath(dir,"$(side)_$(n)_field.csv"))[2:end]
    length(lines) == length(sites) || error("incomplete velocity field")
    velocity = Vector{SVector{3,Float64}}(undef, length(sites))
    nu_sgs = Vector{Float64}(undef, length(sites))
    has_nu = false
    for (idx, (p, line)) in enumerate(zip(sites, lines))
        data = split(line, ',')
        Tuple(parse.(Int, data[1:3])) == Tuple(p) || error("grid mismatch")
        velocity[idx] = SVector{3,Float64}(parse.(Float64, data[4:6]))
        if length(data) >= 7
            nu_sgs[idx] = parse(Float64, data[7])
            has_nu = true
        else
            nu_sgs[idx] = 0.0
        end
    end
    flow = has_nu ? (; sites, velocity_m_s=velocity, nu_sgs_m2_s=nu_sgs, dx_m=pitch/n) :
                    (; sites, velocity_m_s=velocity, dx_m=pitch/n)
    h = periodic_heat(mask,flow; water,wet_area_m2=cell.wet*pitch^3,Dh_m=s.Dh_mm/1000,
                      scheme, Pr_t, wall_model)
    h.converged || error("heat solve failed at $n $side, residual $(h.residual)")
    (; h, flow_error=h.flow_m3_s/target-1)
end

function thermal(s, dir=OUTPUT; grids=(24,32,40), scheme::Symbol=:tvd, Pr_t=nothing,
                 wall_model::Symbol=:molecular)
    cell = GaSdf._measured_hx_cell(measure_tpms_cell(s))
    # Keep unresolved cases visible even when the thermal solve converges.
    settled = Dict{Tuple{Int,Symbol},Bool}()
    for line in readlines(joinpath(dir,"hydraulics.csv"))[2:end]
        fields = split(line, ',')
        settled[(parse(Int,fields[1]),Symbol(fields[2]))] = parse(Bool,last(fields))
    end
    results = NamedTuple[]
    open(joinpath(dir,"heat.csv"), "w") do io
        println(io,"n,side,Nu,h_W_m2K,flow_error,energy_error,residual,max_cell_Pe,iterations,flux_correction,flow_settled")
        for n in grids
            cold, hot = map((:cold,:hot)) do side
                (; h,flow_error) = thermal_case(s,cell,dir,n,side; scheme, Pr_t, wall_model)
                row = (n,side,h.Nu,h.h_W_m2K,flow_error,h.energy_error,h.residual,
                       h.max_cell_Pe,h.iterations,h.flux_correction,settled[(n,side)])
                println(io,join(row,','))
                println(join(row,','))
                h.h_W_m2K
            end
            U = GaSdf._hx_overall_U(s.spec, cell, hot, cold)
            duty = GaSdf._hx_thermal_duty(s.spec, U, s.A_heat_m2)
            flow_settled = settled[(n,:hot)] && settled[(n,:cold)]
            push!(results,(; n,U,duty.Q_W,flow_settled))
            @printf("%d³   U %.1f W/(m² K)   Q %.1f W   flow settled: %s\n",
                    n,U,duty.Q_W,string(flow_settled))
        end
    end
    open(joinpath(dir,"duty.csv"), "w") do io
        println(io,"n,U_W_m2K,Q_diagnostic_W,Q_design_W,Q_target_W,flow_settled")
        for r in results
            println(io,join((r.n,r.U,r.Q_W,s.Q_W,s.spec.Q_target_W,r.flow_settled),','))
        end
    end
    results
end

if abspath(PROGRAM_FILE) == @__FILE__
    check = pipe_check(64)
    check.r.settled && check.h.converged &&
        max(abs(check.pressure_error),abs(check.Nu_error)) < 0.05 || error("tube check failed")
    @printf("Tube Re 8: Δp error %+.2f%%, Nu %.4f\n",100check.pressure_error,check.h.Nu)
    overlap = overlap_check()
    @printf("Gyroid Re 105 (%s, %s): TRT ref %.3f Pa, transport %.3f Pa (%+.1f%%)\n",
            overlap.collision, overlap.sgs, overlap.trt_Pa, overlap.transport_Pa, 100overlap.relative_change)
    s = design()
    println(s)
    hydraulics(s)
    thermal(s)
    println("Exploratory results only. The model discrepancy prevents sizing validation.")
end

end
