# ============================================================
#  demo_regen_nozzle.jl — Regeneratively-Cooled Bell Nozzle
#
#  Usage:
#      julia -t auto --project=. examples/demo_regen_nozzle.jl
#  Or in REPL:
#      include("examples/demo_regen_nozzle.jl")
#      demo_regen_nozzle(resolution=0.4f0)   # fast prototype (~2s)
#      demo_regen_nozzle(resolution=0.2f0)   # high-res LPBF export
# ============================================================

using GaSdf

function demo_regen_nozzle(;
        thrust_N        = 10_000.0,
        p_c_Pa          = 3.0e6,
        expansion_ratio = 6.0,
        spiral_turns    = 0.45,
        resolution      = 0.35f0,
        output_dir      = joinpath(@__DIR__, "..", "output"),
        prefix          = "regen_nozzle",
        formats         = (:stl,),
        cutaway         = true)

    spec = RegenNozzleSpec(
        thrust_N        = thrust_N,
        p_c_Pa          = p_c_Pa,
        expansion_ratio = expansion_ratio,
        spiral_turns    = spiral_turns,
        coolant         = :ch4,          # real methane properties (Methalox)
        λ_wall_W_mK     = 320.0,         # CuCrZr
    )

    sizing = size_regen_nozzle(spec; verbose=true)
    model  = build_regen_nozzle(sizing; resolution=Float32(resolution), verbose=true)
    topo   = verify_nozzle_cooling(model; verbose=true)
    export_regen_nozzle(model; prefix=prefix, output_dir=output_dir,
                        formats=formats, cutaway=cutaway)

    (sizing = sizing, model = model, topo = topo)
end

if abspath(PROGRAM_FILE) == @__FILE__
    demo_regen_nozzle()
end
