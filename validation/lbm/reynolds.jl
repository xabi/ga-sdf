module ReynoldsSweep

using GaSdf
using Printf
include("benchmark.jl")
include(joinpath(@__DIR__, "..", "dutkowski_2025", "benchmark.jl"))

const WATER = LBMValidation.WATER
const PITCH_M = Dutkowski2025.PITCH_MM / 1000
const PARALLEL = Dutkowski2025.FRONT_M2 / PITCH_M^2
const SERIES = Dutkowski2025.LENGTH_M / PITCH_M
const U_LATTICE = 0.014

# Choose a time step from the reference mean speed, not the measured pressure.
function relaxation(n, speed, length_m; u_lattice=U_LATTICE)
    0.5 + 3 * (WATER.μ/WATER.ρ) * u_lattice / (speed * length_m/n)
end

function check_pipe(n, Re)
    diameter = 0.010
    speed = Re * WATER.μ / (WATER.ρ * diameter)
    gradient = 32 * WATER.μ * speed / diameter^2
    τ = relaxation(n, speed, diameter)
    t = LBMValidation.pipe(n; diameter_m=diameter, gradient_Pa_m=gradient,
        controlled=true, trt_tau=τ, check_every=2n, max_steps=150000)
    LBMValidation.check_run(t.result)
    max(abs(t.pressure_error), t.profile_error) < 0.05 ||
        error("tube pressure or profile error exceeds 5% at n=$n")
    (; n, Re, tau=τ, t.pressure_error, t.profile_error, t.flow_error,
       t.result.steps, t.result.mach, t.result.mass_error)
end

function simulate(n, ref; u_lattice=U_LATTICE)
    target = ref.cold_kg_h / (3600 * WATER.ρ * PARALLEL)
    τ = relaxation(n, ref.v_core_m_s, PITCH_M; u_lattice)
    r = LBMValidation.gyroid(n; pitch_mm=Dutkowski2025.PITCH_MM,
        wall_mm=Dutkowski2025.WALL_MM, target_flow_m3_s=target,
        trt_tau=τ, check_every=2n, max_steps=100000)
    LBMValidation.check_run(r)
    flow_error = r.flow_m3_s/target - 1
    abs(flow_error) < 1e-6 || error("target flow missed")
    dp = r.dp_Pa * SERIES
    row = (; n, ref.cold_kg_h, Re_core=ref.Re_model, tau=τ, r.porosity, r.mean_z_m_s,
             r.flow_m3_s, flow_error, dp_cell_Pa=r.dp_Pa, dp_lbm_core_Pa=dp,
             dp_1d_core_Pa=ref.dp_core_Pa, ratio=dp/ref.dp_core_Pa,
             r.steps, r.residual, r.mach, r.density_error, r.mass_error)
    row, r
end

function run_sweep(dir=normpath(@__DIR__, "../../output/lbm/reynolds");
                   grids=(24,32,48))
    mkpath(dir)
    # Keep one geometric definition of Re across grids. Only flow, water
    # properties and geometry enter the LBM. Exclude both sets of fittings.
    refs = Dutkowski2025.benchmark(; samples_per_axis=128).hydraulics
    pipes = [check_pipe(n, last(refs).Re_model) for n in grids]
    Dutkowski2025.write_csv(joinpath(dir, "tube.csv"), pipes)
    rows = NamedTuple[]
    println("Grid   kg/h   Re core   LBM (Pa)   1D (Pa)   ratio   Mach    steps")
    for n in grids, ref in refs
        h, r = simulate(n, ref)
        push!(rows, h)
        @printf("%4d %6.2f %9.2f %10.4f %9.4f %7.2f %7.4f %7d\n",
                n, h.cold_kg_h, h.Re_core, h.dp_lbm_core_Pa, h.dp_1d_core_Pa,
                h.ratio, h.mach, h.steps)
        flush(stdout)
        if n == last(grids) && ref == last(refs)
            LBMValidation.export_cell(joinpath(dir, "gyroid"), r, n)
        end
    end
    Dutkowski2025.write_csv(joinpath(dir, "gyroid.csv"), rows)
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_sweep()
end

end
