include("restrained_cycles.jl")

# Throat slice of step 9 with the measured cyclic laws of wrought CuCrZr.
# CCX must point to the solver built from validation/calculix/copper_af.
module CopperThroat
using GaSdf, LinearAlgebra, Printf
using ..HotCycles: throat
using ..RestrainedCycles: samples, reference, loading, check_planes, plane_strains, _gauss_location
using ..ThroatSlice: T0

# Kinematic modulus C(T) of tables 2 and 3, only to audit what the solver used.
const C_KNOTS = [20., 200., 400., 550.]
const C_MPa = (PH=[148575., 140000., 117500., 110000.], AS=[55074., 51206., 43335., 36913.])
const LIMIT_K = 823.15 # last temperature of You & Miskiewicz (550 C)
celsius(T) = round(T - 273.15; digits=9) # 293.15 K is exactly 20 C
material_knots() = [T0; 298.:25.:LIMIT_K; LIMIT_K]

"""Rewrite a GaSdf cyclic deck (kelvin, isotropic) for the copper user
material (Celsius, 14 state variables). Mesh, supports and loads are kept."""
function copper_deck(io, text, phase, alloy)
    phase in (:PH, :AS) || throw(ArgumentError("unknown copper state $phase"))
    name = "ABAQUSCOPPER$phase"
    knots = material_knots()
    card = ""
    for line in eachsplit(chomp(text), '\n')
        if startswith(line, '*')
            card = uppercase(first(split(line, ',')))
            if startswith(line, "*MATERIAL")
                println(io, "*MATERIAL,NAME=$name\n*DEPVAR\n14\n*USER MATERIAL,CONSTANTS=2")
                foreach(T -> @printf(io, "%.10g, %.10g, %.10g\n", alloy.E_MPa(T), alloy.nu, celsius(T)), knots)
                println(io, "*EXPANSION,ZERO=", celsius(T0))
                foreach(T -> @printf(io, "%.10g, %.10g\n", alloy.alpha_mean(T), celsius(T)), knots)
            elseif !(card in ("*ELASTIC", "*PLASTIC", "*EXPANSION"))
                println(io, replace(line, "MATERIAL=SOLIDMAT" => "MATERIAL=$name"))
            end
        elseif card in ("*ELASTIC", "*PLASTIC", "*EXPANSION")
            continue
        elseif card in ("*TEMPERATURE", "*INITIAL CONDITIONS")
            id, T = split(line, ',')
            @printf(io, "%s, %.12g\n", id, celsius(parse(Float64, T)))
        else
            println(io, card == "*EL PRINT" ? replace(line, "PEEQ" => "SDV") : line)
        end
    end
end

"""Split the state variables from the .dat file, then give the existing reader
the PEEQ block it expects. Returns the steps and the plastic strain tensors
ep[component,point,element,step] in the Mandel basis, back stress likewise."""
function read_states(mesh, path; n_steps)
    ne = length(mesh.elements)
    sdv = fill(NaN, 14, 4, ne, n_steps)
    buffer = IOBuffer()
    step, inside = 0, false
    for line in eachline(path)
        text = strip(line)
        if startswith(text, "internal state variables")
            step += 1
            inside = true
            println(buffer, " equivalent plastic strain (elem, integ.pnt.,pe) for set SOLID and time  ", last(split(text)))
        elseif inside && !isempty(text) && isdigit(first(text))
            f = split(text)
            length(f) == 16 || error("expected 14 state variables")
            e, g = parse(Int, f[1]), parse(Int, f[2])
            sdv[:, g, e, step] .= GaSdf._ccx_number.(@view f[3:16])
            println(buffer, f[1], " ", f[2], " ", f[3])
        else
            isempty(text) || (inside = false)
            println(buffer, line)
        end
    end
    step == n_steps && all(isfinite, sdv) || error("incomplete state variables")
    states = GaSdf.read_calculix_cycles(mesh, seekstart(buffer); n_steps, mechanical_strain=true)
    (; states, ep=sdv[3:8, :, :, :], back=sdv[9:14, :, :, :], C=sdv[2, :, :, :])
end

function history(c, phase, hot; cycles, substeps, output_base=nothing)
    T0 <= minimum(c.T) && maximum(c.T) <= LIMIT_K || error("wall outside 20-550 C, the range of the measured laws")
    alloy = copper_alloy(:cucrzr)
    function write_input(io)
        text = sprint() do b
            GaSdf.export_calculix_cycles(c.mesh, b; alloy.E_MPa, alloy.nu, alpha_per_K=alloy.alpha_mean,
                reference_K=T0, plastic_curve=[(1e6, 0.)], material_temperatures_K=[T0, 900.],
                c.supports(:cucrzr, hot)..., temperatures_K=repeat(Any[c.T, T0], cycles),
                pressure_MPa=c.pressure, substeps, mechanical_strain=true)
        end
        copper_deck(io, text, phase, alloy)
        c.mesh
    end
    save(ext) = isnothing(output_base) ? nothing : output_base * ext
    r = GaSdf._run_calculix(write_input, (m, p) -> read_states(m, p; n_steps=2cycles);
                            save_inp=save(".inp"), save_dat=save(".dat"))
    check_planes(c, r.states, hot)
    r
end

"""Check the coupling from printed results: the law must have used the expected
temperature (through C) and stress must equal D(T)(mechanical - plastic strain)."""
function audit(c, r, phase; steps=unique((1, 2, length(r.states) - 1, length(r.states))))
    alloy = copper_alloy(:cucrzr)
    knots = material_knots()
    E_at(T) = GaSdf._lin(knots, alloy.E_MPa.(knots), T)
    C_gap = stress_gap = 0.
    for i in steps, e in eachindex(c.mesh.elements), g in 1:4
        T = isodd(i) ? _gauss_location(c, g, e).inc_T_K : T0
        C_gap = max(C_gap, abs(r.C[g, e, i] - GaSdf._lin(C_KNOTS, C_MPa[phase], celsius(T))))
        plastic = r.ep[:, g, e, i] .* [1, 1, 1, sqrt(.5), sqrt(.5), sqrt(.5)]
        elastic = r.states[i].mechanical_strain[:, g, e] .- plastic
        G, K = E_at(T) / (2 * (1 + alloy.nu)), E_at(T) / (3 * (1 - 2alloy.nu))
        σ = 2G .* elastic
        σ[1:3] .+= (K - 2G / 3) * sum(elastic[1:3])
        stress_gap = max(stress_gap, maximum(abs, σ .- r.states[i].mechanics.stress_MPa[:, g, e]))
    end
    C_gap < 0.06 && stress_gap < 0.002 || error("inconsistent coupling: C $C_gap, stress $stress_gap MPa")
    (; C_gap, stress_gap)
end

equivalent(e) = sqrt(2/3) * norm(e) # Mandel basis

"""Two different answers per cycle, point by point.
drift: net change of plastic strain between two cold states (ratcheting).
swing: plastic strain going out and back between hot and cold (fatigue)."""
function report(c, r, i)
    hot, cold = 2i - 1, 2i
    ep = r.ep
    zero6 = zeros(6)
    before(g, e) = i == 1 ? zero6 : @view ep[:, g, e, cold-2]
    I = CartesianIndices((4, length(c.mesh.elements)))
    drift = [equivalent(ep[:, g[1], g[2], cold] .- before(g[1], g[2])) for g in I]
    swing = [equivalent(ep[:, g[1], g[2], cold] .- ep[:, g[1], g[2], hot]) for g in I]
    dp = i == 1 ? r.states[cold].peeq : r.states[cold].peeq .- r.states[cold-2].peeq
    range = [maximum(abs, r.states[cold].mechanical_strain[1:3, g] .- r.states[hot].mechanical_strain[1:3, g]) for g in I]
    k = argmax(drift)
    j = argmax(swing)
    V = sum(c.w)
    at(g) = _gauss_location(c, g[1], g[2])
    (; cycle=i, drift=drift[k], swing=swing[j], drift_at_swing=drift[j], dp=maximum(dp), peeq=maximum(r.states[cold].peeq),
       normal_range=maximum(range), drift_mean=sum(drift .* c.w) / V,
       drift_share=sum(c.w[drift .> 1e-4]; init=0.) / V, swing_share=sum(c.w[swing .> 1e-4]; init=0.) / V,
       vm_hot=maximum(r.states[hot].mechanics.von_mises_MPa), vm_cold=maximum(r.states[cold].mechanics.von_mises_MPa),
       drift_x=at(k).inc_x_mm, drift_y=at(k).inc_y_mm, drift_T_K=at(k).inc_T_K,
       swing_x=at(j).inc_x_mm, swing_y=at(j).inc_y_mm, swing_T_K=at(j).inc_T_K)
end

function setup(; n=8, nr=7, hot_scale=1.0)
    engine = redirect_stdout(() -> size_aerospike_engine(AerospikeSpec()), devnull)
    c = throat(engine; n, nr, hot_scale)
    (; c, ref=reference(c), n, nr, hot_scale)
end

function run(out, s, zone, phase; cycles, substeps, append=true)
    mkpath(out)
    sample = only(filter(q -> q.name == zone, samples()))
    load = loading(s.c, s.ref.base, sample)
    key = "$(zone)_$(phase)_$(round(Int, maximum(s.c.T)))K_n$(s.n)_s$(substeps)_c$(cycles)"
    seconds = @elapsed r = history(s.c, phase, load.hot; cycles, substeps, output_base=joinpath(out, key))
    file = joinpath(out, "copper_throat.csv")
    fresh = !append || !isfile(file)
    open(file, fresh ? "w" : "a") do io
        for i in 1:cycles
            row = (; zone, phase, Tmax_K=maximum(s.c.T), elements=length(s.c.mesh.elements), substeps, report(s.c, r, i)...)
            fresh && i == 1 && println(io, join(keys(row), ","))
            println(io, join(values(row), ","))
        end
    end
    export_vtk(last(r.states), joinpath(out, key * "_cold.vtu"); temperature_K=fill(T0, length(s.c.T)))
    println(key, " ", round(seconds; digits=1), " s ", audit(s.c, r, phase))
    for i in unique((1, 2, 3, 5, 10, 15, 20, 30, cycles))
        i <= cycles || continue
        q = report(s.c, r, i)
        println("  cycle ", i, ": drift ", round(100q.drift; sigdigits=3), " % swing ", round(100q.swing; sigdigits=3),
                " % dp ", round(100q.dp; sigdigits=3), " % range ", round(100q.normal_range; sigdigits=3),
                " % share drift/swing ", round(100q.drift_share; digits=2), "/", round(100q.swing_share; digits=1),
                " % vm ", round(q.vm_hot), "/", round(q.vm_cold))
    end
    flush(stdout)
    r
end

function study(out="output/calculix/copper_throat"; zone="nervure30")
    s = setup()
    run(out, s, zone, :PH; cycles=30, substeps=10, append=false)
    foreach(n -> run(out, s, zone, :AS; cycles=30, substeps=n), (10, 20, 40))
    run(out, s, zone, :PH; cycles=3, substeps=40)
    fine = setup(; n=16, nr=14)
    run(out, fine, zone, :PH; cycles=10, substeps=10)
    run(out, fine, zone, :AS; cycles=10, substeps=20)
end

"""Same rib with the hot film multiplied by 1.15 (788 K skin)."""
function study_hot(out="output/calculix/copper_throat"; zone="nervure30", hot_scale=1.15)
    s = setup(; hot_scale)
    foreach(((ph, n),) -> run(out, s, zone, ph; cycles=30, substeps=n), Iterators.product((:PH, :AS), (10, 40)))
    fine = setup(; n=16, nr=14, hot_scale)
    foreach(ph -> run(out, fine, zone, ph; cycles=10, substeps=20), (:PH, :AS))
end

if abspath(PROGRAM_FILE) == @__FILE__
    study()
    study_hot()
end
end
