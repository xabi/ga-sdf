# ============================================================
#  demo_rocket_engine.jl — Monolithic 10 kN Methalox Thruster
#  (Regeneratively-Cooled Rao Nozzle + Coaxial Swirl Injector)
#
#  Usage:
#      julia -t auto --project=. examples/demo_rocket_engine.jl
#  Or in REPL:
#      include("examples/demo_rocket_engine.jl")
#      demo_rocket_engine(resolution=0.40)   # fast prototype (~2s)
#      demo_rocket_engine(resolution=0.25)   # high-res LPBF export
# ============================================================

using GaSdf

function demo_rocket_engine(;
        thrust_N       = 10_000.0,
        p_c_Pa         = 3.0e6,
        OF_ratio       = 3.2,
        n_elements     = 7,
        spiral_turns   = 0.45,
        resolution     = 0.35f0,
        add_dome_truss = true,
        output_dir     = joinpath(@__DIR__, "..", "output"),
        prefix         = "rocket_engine",
        formats        = (:stl,),
        cutaway        = true,
        decimate_faces = nothing)

    spec = RocketEngineSpec(
        thrust_N     = thrust_N,
        p_c_Pa       = p_c_Pa,
        OF_ratio     = OF_ratio,
        n_elements   = n_elements,
        spiral_turns = spiral_turns,
    )

    sizing = size_rocket_engine(spec; verbose=true)
    model  = build_rocket_engine(sizing; resolution=Float32(resolution),
                                 add_dome_truss=add_dome_truss, verbose=true)
    safety = verify_rocket_engine(model; verbose=true)
    export_rocket_engine(model; prefix=prefix, output_dir=output_dir,
                         formats=formats, cutaway=cutaway)

    if decimate_faces !== nothing
        decimate_stl(joinpath(output_dir, "$(prefix).stl"); target_faces=decimate_faces)
        if cutaway
            decimate_stl(joinpath(output_dir, "$(prefix)_cutaway.stl");
                         target_faces=min(decimate_faces, 180_000))
        end
    end

    (sizing = sizing, model = model, safety = safety)
end

if abspath(PROGRAM_FILE) == @__FILE__
    demo_rocket_engine()
end
