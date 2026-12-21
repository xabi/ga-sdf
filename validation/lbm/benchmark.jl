module LBMValidation

using GaSdf
using Printf
using WriteVTK
include("plot.jl")

const WATER = fluid(:water_20C)

# Fully developed tube. One periodic axial layer suffices by translation
# symmetry. A one-voxel solid rim isolates the cylinder from periodic copies.
function pipe(n; diameter_m=0.010, gradient_Pa_m=0.04, layers=1, controlled=false, kwargs...)
    n >= 4 && layers > 0 || throw(ArgumentError("invalid tube resolution"))
    dx = diameter_m / n
    r2 = [dx^2 * ((i-(n+3)/2)^2 + (j-(n+3)/2)^2)
          for i in 1:n+2, j in 1:n+2, k in 1:layers]
    radius = diameter_m / 2
    # Evaluate the continuum solution on the exact diameter, without replacing
    # it by a radius fitted to the number of open voxels.
    exact = π * gradient_Pa_m * radius^4 / (8 * WATER.μ)
    drive = controlled ? (; target_flow_m3_s=exact) : (; gradient_Pa_m)
    result = lbm_flow(r2 .< radius^2; dx_m=dx, water=WATER, drive..., kwargs...)
    profile = [gradient_Pa_m * (radius^2-r2[p]) / (4 * WATER.μ) for p in result.sites]
    err2 = sum((v[3]-ref)^2 for (v,ref) in zip(result.velocity_m_s, profile))
    (; result, exact, profile, radii_m=sqrt.(r2[result.sites]),
       flow_error=result.flow_m3_s/exact - 1, pressure_error=result.dp_Pa/(gradient_Pa_m*dx*layers)-1,
       profile_error=sqrt(err2/sum(abs2, profile)))
end

function gyroid_mask(n; pitch_mm=20.0, wall_mm=0.5)
    n >= 8 && pitch_mm > 0 && wall_mm > 0 || throw(ArgumentError("invalid cell geometry"))
    (; k, tau, is_sd) = GaSdf._tpms_cell_parameters(:gyroid, pitch_mm, wall_mm)
    axis = Float32[pitch_mm * ((i+0.5)/n-0.5) for i in 0:n-1]
    # Only the cold labyrinth is fluid, even on grids coarser than the sheet.
    [GaSdf._tpms_scalar(Vec3(x,y,z), k, is_sd) <= -tau
     for x in axis, y in axis, z in axis]
end

function gyroid(n; pitch_mm=20.0, wall_mm=0.5, target_flow_m3_s=nothing,
                 gradient_Pa_m=isnothing(target_flow_m3_s) ? 0.02 : nothing, kwargs...)
    mask = gyroid_mask(n; pitch_mm, wall_mm)
    lbm_flow(mask; dx_m=pitch_mm*1e-3/n, gradient_Pa_m, target_flow_m3_s, water=WATER, kwargs...)
end

function export_cell(path, r, n)
    # Cell centres in metres. Distinguish the unmodelled domain from stagnant water.
    axis = range((0.5-n/2)*r.dx_m, step=r.dx_m, length=n)
    velocity = zeros(3,n,n,n)
    mask = zeros(UInt8,n,n,n)
    for (p,v) in zip(r.sites, r.velocity_m_s)
        velocity[:,p] .= v
        mask[p] = 1
    end
    vtk_grid(path, axis, axis, axis) do vtk
        vtk["velocity_m_s"] = velocity
        vtk["fluid"] = mask
    end
end

function check_run(r)
    r.converged || error("LBM did not converge in $(r.steps) steps")
    r.mass_error < 1e-9 || error("relative mass drift $(r.mass_error)")
end

function benchmark(dir=normpath(@__DIR__, "../../output/lbm");
                   tube_grids=(16,24,32,48,64), cell_grids=(16,24,32,48,64,80))
    mkpath(dir)
    println("Tube   flow error   profile L2   peak Ma   steps")
    finest_pipe = open(joinpath(dir, "tube.csv"), "w") do io
        println(io, "n,flow_m3_s,exact_m3_s,flow_error,profile_error,steps,residual,mach,mass_error")
        for n in tube_grids
            t = pipe(n)
            r = t.result
            check_run(r)
            @printf("%4d   %+9.3f%%   %8.3f%%   %.5f   %5d\n",
                    n, 100t.flow_error, 100t.profile_error, r.mach, r.steps)
            println(io, join((n, r.flow_m3_s, t.exact, t.flow_error, t.profile_error,
                              r.steps, r.residual, r.mach, r.mass_error), ','))
            if n == last(tube_grids)
                max(abs(t.flow_error), t.profile_error) < 0.05 || error("tube errors exceed 5%")
                open(joinpath(dir, "profile.csv"), "w") do out
                    println(out, "radius_m,axial_m_s,exact_m_s")
                    for (rad, v, ref) in zip(t.radii_m, r.velocity_m_s, t.profile)
                        println(out, join((rad, v[3], ref), ','))
                    end
                end
                return t
            end
        end
    end
    println("Cell   porosity   flow (m³/s)   Δp/Q (Pa·s/m³)   peak Ma   steps")
    open(joinpath(dir, "gyroid.csv"), "w") do io
        println(io, "n,porosity,dp_Pa,flow_m3_s,mean_z_m_s,resistance_Pa_s_m3,steps,residual,mach,density_error,mass_error")
        for n in cell_grids
            r = gyroid(n)
            check_run(r)
            @printf("%4d   %.5f    %.6e   %14.1f   %.5f   %5d\n",
                    n, r.porosity, r.flow_m3_s, r.resistance_Pa_s_m3, r.mach, r.steps)
            println(io, join((n, r.porosity, r.dp_Pa, r.flow_m3_s, r.mean_z_m_s,
                              r.resistance_Pa_s_m3, r.steps, r.residual, r.mach,
                              r.density_error, r.mass_error), ','))
            if n == last(cell_grids)
                export_cell(joinpath(dir, "gyroid"), r, n)
                plot_results(joinpath(dir, "flow.svg"), finest_pipe, n, r)
            end
        end
    end
    println("Results in ", dir)
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark()
end

end
