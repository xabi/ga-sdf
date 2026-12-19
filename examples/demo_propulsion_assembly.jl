# ============================================================
#  examples/demo_propulsion_assembly.jl — 10 kN Methalox
#  Electric-Pump-Fed Rocket Propulsion System Assembly (PGA)
# ============================================================
#
#  Usage:
#      julia -t auto --project=. examples/demo_propulsion_assembly.jl

using GaSdf

function run_propulsion_assembly_demo(; resolution::Float32 = 0.40f0,
                                        prefix::String = "propulsion_assembly_0p40",
                                        decimate_faces::Int = 180_000)
    spec   = PropulsionAssemblySpec()
    sizing = size_propulsion_assembly(spec; verbose = true)
    model  = build_propulsion_assembly(sizing; resolution = resolution, verbose = true)
    verif  = verify_propulsion_assembly(model; verbose = true)

    @assert verif.lox_end_to_end           "LOX pump → duct → dome → chamber path blocked!"
    @assert verif.fuel_end_to_end          "CH4 pump → duct → regen → chamber path blocked!"
    @assert verif.channels_open_throat == verif.n_channels "Blocked regen channel at throat!"
    @assert verif.zero_internal_cross_leak "Internal LOX ↔ CH4 cross-leak detected!"
    @assert verif.zero_exterior_leak       "Exterior pressure wall leak detected!"
    @assert verif.zero_wall_burn_through   "Hot combustion liner breach detected!"
    @assert verif.zero_rotor_stator_clash  "Rotor-stator interference detected!"
    @assert verif.no_bbox_clipping         "Assembly clipped against domain bounding box!"

    exports = export_propulsion_assembly(model;
                                         prefix = prefix,
                                         output_dir = "output",
                                         formats = (:stl,),
                                         cutaway = true)

    if decimate_faces > 0
        for tag in ("", "_cutaway")
            raw_stl = joinpath("output", prefix * tag * ".stl")
            dec_stl = joinpath("output", prefix * tag * "_decimated.stl")
            decimate_stl(raw_stl; output = dec_stl, target_faces = decimate_faces)
        end
    end

    (sizing = sizing, model = model, verif = verif, exports = exports)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_propulsion_assembly_demo()
end
