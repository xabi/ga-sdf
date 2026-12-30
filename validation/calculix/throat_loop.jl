include("copper_throat.jl")
include("throat_restraint.jl")

# Fire/cool cycles of the throat shapes found by `solve_throat_cooling`, with the
# measured copper laws. Each shape gets its own restraint, from its own spike.
# CCX must point to the solver built from validation/calculix/copper_af.
module ThroatLoop
using GaSdf, Printf
using ..ThroatRestraint: conduction, blocks, block_mesh, strains, wall_strain, wall_thermal
using ..CopperThroat
using ..HotCycles: throat
using ..RestrainedCycles: reference

"""Engine with the channel shape stored in a CSV of `solve_throat_cooling`."""
function engine(path)
    rows = [parse.(Float64, split(l, ",")) for l in readlines(path)[2:end]]
    q = (; z_mm=getindex.(rows, 1), t_hot_mm=getindex.(rows, 2), r_ch_mm=getindex.(rows, 3), helix_deg=getindex.(rows, 4))
    size_aerospike_engine(AerospikeSpec(spike_profile=q); verbose=false)
end

"""Strain imposed by the rest of the spike in front of rib 30°, retained case of
step 7: 2 mm blocks and 2 MPa of chamber gas."""
function restraint(a; window=(26, 34), h=2.0, p_gas=2.0)
    alloy = copper_alloy(:cucrzr)
    model = build_aerospike_engine(a; resolution=0.4f0, verbose=false)
    r = conduction(model)
    r.converged || error("conduction did not converge")
    free = wall_thermal(a, model.solid, r.T, alloy; window)
    b = blocks(model.solid, r.T; h)
    mesh = block_mesh(b)
    function wet(q)
        x, y, z = q.center_mm
        a.z_throat_in_mm < z < a.z_face_mm - 2 && abs(hypot(x, y) - GaSdf._aerospike_spike_r(a, z)) < 1.8h
    end
    w = wall_strain(a, mesh, strains(b, mesh, alloy; m=1, p_gas, wet); window)
    (; hoop=w.hoop - free.free, meridian=w.meridian - free.free)
end

"""Film factor that brings the plane slice to the peak of the 3D map."""
function film_scale(a, T_K; n=8, nr=7, z_mm=3.875)
    lo, hi = 1.0, 2.0
    for _ in 1:10
        s = (lo + hi) / 2
        maximum(throat(a; n, nr, hot_scale=s, z_mm).T) < T_K ? (lo = s) : (hi = s)
    end
    (lo + hi) / 2
end

# Peak skin temperature of `throat_sector_map` at 0.18 mm, before its wall distance was
# fixed (now 806, 744 and 722 K). The current engine then peaked at 843 K, above the 823 K limit of the copper data: it is run at 820 K, in its favour.
const DESIGNS = (("nominal_820K", nothing, 820.0), ("wall_1.0", "wall_1.0.csv", 764.0), ("wall_0.9", "wall_0.9.csv", 741.0))

"""Cycles of the three shapes. `CCX` runs the copper law; `CCX_STOCK` the elastic spike."""
function study(out="output/calculix/throat_loop")
    copper_ccx = ENV["CCX"]
    for (name, file, T_K) in DESIGNS
        a = isnothing(file) ? size_aerospike_engine(AerospikeSpec(); verbose=false) : engine(joinpath(@__DIR__, "throat_loop", file))
        r = withenv(() -> restraint(a), "CCX" => get(ENV, "CCX_STOCK", copper_ccx))
        s = film_scale(a, T_K)
        println(name, " ", r, " film x", round(s; digits=3))
        for (n, nr, cycles, substeps) in ((8, 7, 30, 10), (16, 14, 10, 20))
            isnothing(file) && n == 16 && continue
            c = throat(a; n, nr, hot_scale=s)
            load = CopperThroat.loading(c, reference(c).base, (; name, r...))
            for phase in (:PH, :AS)
                x = CopperThroat.history(c, phase, load.hot; cycles, substeps, output_base=joinpath(mkpath(out), "$(name)_$(phase)_n$n"))
                CopperThroat.audit(c, x, phase)
                for i in unique((1, 3, 10, 20, cycles))
                    i <= cycles || continue
                    q = CopperThroat.report(c, x, i)
                    @printf("  %s n%d c%d drift %.4f swing %.4f %%\n", phase, n, i, 100q.drift, 100q.swing)
                end
            end
        end
    end
end

"""Control: the restraint of the current engine on every shape, at the usual station and
where the channels are narrowest. Separates cooling from the change of restraint."""
function control(out="output/calculix/throat_loop")
    r = (hoop=-0.0012686565, meridian=-0.0001039186)
    for z_mm in (3.875, 5.0), (name, file, T_K) in DESIGNS
        a = isnothing(file) ? size_aerospike_engine(AerospikeSpec(); verbose=false) : engine(joinpath(@__DIR__, "throat_loop", file))
        c = throat(a; z_mm, hot_scale=film_scale(a, T_K; z_mm))
        load = CopperThroat.loading(c, reference(c).base, (; name, r...))
        for phase in (:PH, :AS)
            x = CopperThroat.history(c, phase, load.hot; cycles=30, substeps=10, output_base=joinpath(mkpath(out), "fixed_$(name)_z$(z_mm)_$phase"))
            CopperThroat.audit(c, x, phase)
            q = CopperThroat.report(c, x, 30)
            @printf("%s z%.2f %s drift %.4f swing %.4f %%\n", name, z_mm, phase, 100q.drift, 100q.swing)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    "control" in ARGS ? control() : study()
end
end
