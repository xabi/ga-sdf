# ============================================================
#  demo_compact_hx.jl — Coupled Compact TPMS Heat Exchanger
#
#  Usage:
#      julia -t auto --project=. examples/demo_compact_hx.jl
#  Or in REPL:
#      include("examples/demo_compact_hx.jl")
#      demo_compact_hx(resolution=0.6)    # fast prototype (~3s)
#      demo_compact_hx(resolution=0.35)   # high-res export
# ============================================================

using GaSdf

function demo_compact_hx(;
        Q_target_W      = 5_000.0,
        tpms            = :schwartz_d,
        wall_t_mm       = 1.0,
        shell_t_mm      = 2.5,
        resolution      = 0.6f0,
        output_dir      = joinpath(@__DIR__, "..", "output"),
        formats         = (:vtk, :stl),
        cutaway         = true)

    spec = CompactHXSpec(
        Q_target_W      = Q_target_W,
        fluid_hot       = fluid(:water_80C),
        T_hot_in_K      = 353.15,
        m_dot_hot_kg_s  = 0.12,
        dp_max_hot_Pa   = 25_000.0,
        fluid_cold      = fluid(:water_20C),
        T_cold_in_K     = 293.15,
        m_dot_cold_kg_s = 0.12,
        dp_max_cold_Pa  = 25_000.0,
        k_wall_W_mK     = 167.0,     # AlSi10Mg
        tpms            = tpms,
        wall_t_mm       = wall_t_mm,
        shell_t_mm      = shell_t_mm,
    )

    sizing = size_compact_hx(spec; verbose=true)
    model  = build_compact_hx(sizing; resolution=Float32(resolution), verbose=true)
    topo   = verify_hx_separation(model; verbose=true)
    export_compact_hx(model; prefix="compact_hx_$(tpms)", output_dir=output_dir,
                      formats=formats, cutaway=cutaway)

    (sizing = sizing, model = model, topo = topo)
end

if abspath(PROGRAM_FILE) == @__FILE__
    demo_compact_hx()
end
