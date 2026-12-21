module GyroidFriction

using GaSdf
using LinearAlgebra
using Printf
using Statistics: mean
include("reynolds.jl")
using .ReynoldsSweep: LBMValidation, WATER, relaxation

# Split by dimensionless shape, not by individual simulations or grid size.
const TRAIN = ((20.0, 0.5), (16.0, 1.2), (8.0, 1.2))
const HOLDOUT = ((18.0, 0.9), (10.0, 1.2))
const TRAIN_RE = (35, 50, 80, 105)
const HOLDOUT_RE = (40, 65, 95)
const OUTPUT = normpath(@__DIR__, "../../output/lbm/friction")
const SNAPSHOT = joinpath(@__DIR__, "friction_samples.csv")

function geometry(pitch_mm, wall_mm)
    m = measure_tpms_cell(:gyroid; L_cell_mm=pitch_mm, wall_t_mm=wall_mm,
                          samples_per_axis=128)
    cell = GaSdf._measured_hx_cell(m)
    (; pitch_mm, wall_mm, porosity=cell.porosity, Dh_m=GaSdf._hx_diameter_m(cell))
end

function simulate(g, Re, n)
    (; pitch_mm, wall_mm, porosity, Dh_m) = g
    length_m = pitch_mm / 1000
    speed = Re * WATER.μ / (WATER.ρ * Dh_m)
    target = speed * porosity * length_m^2
    τ = relaxation(n, speed, length_m; u_lattice=0.011)
    r = LBMValidation.gyroid(n; pitch_mm, wall_mm, target_flow_m3_s=target,
                            trt_tau=τ, check_every=2n, max_steps=100000)
    LBMValidation.check_run(r)
    flow_error = r.flow_m3_s/target - 1
    abs(flow_error) < 1e-6 || error("target flow missed")
    # One period, one passage. Use the same reference speed and Dh in every
    # Darcy factor. The voxel fraction of a coarser LBM grid may differ.
    unit_drop = darcy_pressure_drop(1.0, length_m, Dh_m, WATER.ρ, speed)
    baseline = GaSdf._hx_pressure_losses(GaSdf._tpms_constants(:gyroid), Re,
                                       length_m, Dh_m, WATER.ρ, speed).core
    (; g..., Re, n, speed, target, flow_error, tau=τ, dp_lbm=r.dp_Pa,
       f_lbm=r.dp_Pa/unit_drop, f_1d=baseline/unit_drop, r.steps, r.residual,
       r.mach, r.density_error, r.mass_error)
end

# Fix the architecture before evaluating the two held-out wall ratios.
# Minimize the squared *relative* error of the Darcy factor.
features(Re, ratio) = (1/Re, ratio/Re, 1.0, ratio)

function fit(rows)
    all(r -> r.n == 32 && (r.pitch_mm, r.wall_mm) in TRAIN && r.Re in TRAIN_RE, rows) ||
        throw(ArgumentError("unexpected calibration case"))
    keys = Set((r.pitch_mm, r.wall_mm, r.Re) for r in rows)
    length(rows) == length(keys) == length(TRAIN)*length(TRAIN_RE) ||
        throw(ArgumentError("incomplete or duplicated calibration cases"))
    all(r -> isfinite(r.f_lbm) && r.f_lbm > 0, rows) ||
        throw(ArgumentError("invalid Darcy factor"))
    X = [features(r.Re, r.wall_mm/r.pitch_mm)[j] / r.f_lbm for r in rows, j in 1:4]
    X \ ones(length(rows))
end

function sample_group(io, geometries, reynolds, n)
    rows = NamedTuple[]
    for (pitch, wall) in geometries
        g = geometry(pitch, wall)
        for Re in reynolds
            r = simulate(g, Re, n)
            push!(rows, r)
            position(io) == 0 && println(io, join(keys(r), ','))
            println(io, join(values(r), ','))
            flush(io)
            @printf("%2d³   t/L %.3f   Re %3d   f %.5f   Ma %.4f   %d steps\n",
                    n, wall/pitch, Re, r.f_lbm, r.mach, r.steps)
            flush(stdout)
        end
    end
    rows
end

function generate(dir=OUTPUT)
    mkpath(dir)
    open(joinpath(dir, "samples.csv"), "w") do io
        calibration = sample_group(io, TRAIN, TRAIN_RE, 32)
        coefficients = fit(calibration)
        println("Training coefficients ", coefficients)
        for n in (32, 48)
            sample_group(io, HOLDOUT, HOLDOUT_RE, n)
        end
    end
    joinpath(dir, "samples.csv")
end

function read_samples(path)
    header, data... = readlines(path)
    names = Tuple(Symbol.(split(header, ',')))
    map(data) do line
        NamedTuple{names}(Tuple(parse.(Float64, split(line, ','))))
    end
end

function compare(rows)
    calibration = filter(r -> (r.pitch_mm, r.wall_mm) in TRAIN, rows)
    coefficients = fit(calibration)
    # Give a single multiplier the same training cases and relative loss.
    ratios = [r.f_1d/r.f_lbm for r in calibration]
    multiplier = sum(ratios)/sum(abs2, ratios)
    heldout = filter(r -> (r.pitch_mm, r.wall_mm) in HOLDOUT, rows)
    cases = Set((r.pitch_mm, r.wall_mm, r.Re, r.n) for r in heldout)
    expected = Set((p, w, Re, n) for (p,w) in HOLDOUT for Re in HOLDOUT_RE for n in (32,48))
    cases == expected && length(heldout) == length(expected) &&
        length(rows) == length(calibration) + length(heldout) ||
        throw(ArgumentError("unexpected, incomplete or duplicated evaluation cases"))
    predictions = map(rows) do r
        r.mach < 0.1 && r.density_error < 0.05 && r.mass_error < 1e-9 &&
            r.residual < 1e-6 && abs(r.flow_error) < 1e-6 ||
            throw(ArgumentError("unconverged or unstable sample"))
        unit_drop = darcy_pressure_drop(1.0, r.pitch_mm/1000, r.Dh_m, WATER.ρ, r.speed)
        r.dp_lbm > 0 && r.f_lbm * unit_drop ≈ r.dp_lbm ||
            throw(ArgumentError("invalid reference pressure"))
        ratio = r.wall_mm / r.pitch_mm
        f = dot(coefficients, features(r.Re, ratio))
        err(factor) = 100 * (factor/r.f_lbm - 1)
        group = (r.pitch_mm, r.wall_mm) in TRAIN ? :train : :holdout
        (; group, r.pitch_mm, r.wall_mm, ratio, Re=Int(r.Re), n=Int(r.n), r.f_lbm,
           r.f_1d, f_fit=f, dp_lbm_Pa=r.dp_lbm, dp_fit_Pa=f*unit_drop,
           err_1d_pct=err(r.f_1d), err_scaled_pct=err(3.5*r.f_1d),
           err_multiplier_pct=err(multiplier*r.f_1d), err_fit_pct=err(f))
    end
    (; coefficients, multiplier, predictions)
end

function metrics(rows)
    (; count=length(rows), mape_1d=mean(abs(r.err_1d_pct) for r in rows),
       mape_scaled=mean(abs(r.err_scaled_pct) for r in rows),
       mape_multiplier=mean(abs(r.err_multiplier_pct) for r in rows),
       mape_fit=mean(abs(r.err_fit_pct) for r in rows),
       worst_fit=maximum(abs(r.err_fit_pct) for r in rows))
end

function report(path=SNAPSHOT, dir=OUTPUT)
    (; coefficients, multiplier, predictions) = compare(read_samples(path))
    mkpath(dir)
    open(joinpath(dir, "predictions.csv"), "w") do io
        println(io, join(keys(first(predictions)), ','))
        for r in predictions
            println(io, join(values(r), ','))
        end
    end
    println("f = (a + b t/L)/Re + c + d t/L")
    println("a, b, c, d = ", coefficients)
    println("Best single multiplier on the training set = ", multiplier)
    for (group, n) in ((:train,32), (:holdout,32), (:holdout,48))
        subset = filter(r -> r.group == group && r.n == n, predictions)
        println(group, " ", n, "³, errors in % ", metrics(subset))
    end
    (; coefficients, multiplier, predictions)
end

if abspath(PROGRAM_FILE) == @__FILE__
    report("--simulate" in ARGS ? generate() : SNAPSHOT)
end

end
