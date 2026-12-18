# ============================================================
#  demo_swirl_injector.jl — Bi-Propellant Coaxial Swirl Injector
#
#  Usage:
#      julia -t auto --project=. examples/demo_swirl_injector.jl
#  Or in REPL:
#      include("examples/demo_swirl_injector.jl")
#      demo_swirl_injector(resolution=0.45)   # fast prototype (~2s)
#      demo_swirl_injector(resolution=0.20)   # high-res LPBF export
# ============================================================

using GaSdf

function demo_swirl_injector(;
        thrust_N       = 25_000.0,
        p_c_Pa         = 3.0e6,
        OF_ratio       = 2.4,
        n_elements     = 7,
        n_swirl_slots  = 3,
        resolution     = 0.45f0,
        add_dome_truss = true,
        output_dir     = joinpath(@__DIR__, "..", "output"),
        prefix         = "swirl_injector",
        formats        = (:stl,),
        cutaway        = true)

    spec = SwirlInjectorSpec(
        thrust_N      = thrust_N,
        p_c_Pa        = p_c_Pa,
        OF_ratio      = OF_ratio,
        fluid_ox      = fluid(:lox),
        fluid_fuel    = fluid(:rp1),
        n_elements    = n_elements,
        n_swirl_slots = n_swirl_slots,
    )

    sizing = size_swirl_injector(spec; verbose=true)
    model  = build_swirl_injector(sizing; resolution=Float32(resolution),
                                  add_dome_truss=add_dome_truss, verbose=true)
    safety = verify_injector_integrity(model; verbose=true)
    export_swirl_injector(model; prefix=prefix, output_dir=output_dir,
                          formats=formats, cutaway=cutaway)

    (sizing = sizing, model = model, safety = safety)
end

if abspath(PROGRAM_FILE) == @__FILE__
    demo_swirl_injector()
end
