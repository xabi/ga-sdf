# ============================================================
#  demo_centrifugal_pump.jl — Electric Cryogenic LOX e-Pump
#  (Helical Inducer + 7+7 Impeller + Spiral Volute + Motor Mount)
#
#  Usage:
#      julia -t auto --project=. examples/demo_centrifugal_pump.jl
#  Or in REPL:
#      include("examples/demo_centrifugal_pump.jl")
#      demo_centrifugal_pump(resolution=0.35)
#      demo_centrifugal_pump(resolution=0.20, decimate_faces=180_000)
# ============================================================

using GaSdf

function demo_centrifugal_pump(;
        fluid          = fluid(:lox),
        m_dot_kg_s     = 2.43,
        dp_Pa          = 4.0e6,
        rpm            = 32_000.0,
        resolution     = 0.30f0,
        output_dir     = joinpath(@__DIR__, "..", "output"),
        prefix         = "centrifugal_pump",
        formats        = (:stl,),
        cutaway        = true,
        decimate_faces = nothing)

    spec = CentrifugalPumpSpec(
        fluid      = fluid,
        m_dot_kg_s = m_dot_kg_s,
        dp_Pa      = dp_Pa,
        rpm        = rpm,
    )

    sizing = size_centrifugal_pump(spec; verbose=true)
    model  = build_centrifugal_pump(sizing; resolution=Float32(resolution), verbose=true)
    check  = verify_centrifugal_pump(model; verbose=true)
    export_centrifugal_pump(model; prefix=prefix, output_dir=output_dir,
                            formats=formats, cutaway=cutaway)

    if decimate_faces !== nothing
        decimate_stl(joinpath(output_dir, "$(prefix)_impeller.stl");
                     target_faces=min(decimate_faces, 150_000))
        decimate_stl(joinpath(output_dir, "$(prefix)_casing.stl");
                     target_faces=min(decimate_faces, 180_000))
        if cutaway
            decimate_stl(joinpath(output_dir, "$(prefix)_assembly_cutaway.stl");
                         target_faces=min(decimate_faces, 180_000))
        end
    end

    (sizing = sizing, model = model, check = check)
end

if abspath(PROGRAM_FILE) == @__FILE__
    demo_centrifugal_pump()
end
