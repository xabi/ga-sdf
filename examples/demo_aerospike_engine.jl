# ============================================================
#  examples/demo_aerospike_engine.jl — 10 kN Methalox
#  Regeneratively-Cooled Toroidal Aerospike Rocket Engine
# ============================================================
#
#  Usage:
#      julia -t auto --project=. examples/demo_aerospike_engine.jl [wall_1mm]
#
#  `wall_1mm` builds the optional throat channels (validation/calculix/THROAT_LOOP.md).

using GaSdf

function run_aerospike_demo(; resolution::Float32 = 0.35f0,
                              spike_profile = nothing,
                              prefix::String = "aerospike_engine_0p35" * (spike_profile === nothing ? "" : "_$spike_profile"),
                              decimate_faces::Int = 180_000)
    spec   = AerospikeSpec(; spike_profile)
    sizing = size_aerospike_engine(spec; verbose = true)
    model  = build_aerospike_engine(sizing; resolution = resolution, verbose = true)
    verif  = verify_aerospike_engine(model; verbose = true)

    @assert verif.throat_unpinched          "Sonic throat pinched upstream of Angelino lip!"
    @assert verif.fuel_spike_loop_to_plenum "CH4 central core → spokes → split → base → plenum blocked!"
    @assert verif.channels_open_throat == verif.n_channels "Blocked upper spike cooling channel at throat!"
    @assert verif.lower_channels_open  == verif.n_lower_channels "Blocked lower spike cooling channel!"
    @assert verif.return_risers_open   == 6 "Blocked CH4 return riser in structural ribs!"
    @assert verif.ox_cowl_loop_to_plenum    "LOX ports → lip collector → lip → $(verif.n_cowl_channels) ch → plenum blocked!"
    @assert verif.cowl_channels_open == verif.n_cowl_channels "Blocked LOX outer cowl cooling channel!"
    @assert verif.lip_jets_open      == verif.n_lip_jets      "Blocked tangential cowl-lip jet!"
    @assert verif.ox_elements_open == verif.fuel_elements_open == spec.n_elements "Blocked injector element!"
    @assert verif.zero_lox_bypass           "LOX bypassed outer cowl jacket directly into Upper LOX Plenum!"
    @assert verif.fuel_reaches_chamber      "CH4 cannot reach toroidal chamber & throat!"
    @assert verif.ox_reaches_chamber        "LOX cannot reach toroidal chamber & throat!"
    @assert verif.zero_internal_cross_leak  "Internal LOX ↔ CH4 cross-leak detected!"
    @assert verif.zero_wall_burn_through    "Hot spike skin or cowl burn-through detected!"
    @assert verif.zero_exterior_leak        "Outer pressure shell or pocket leak detected!"
    @assert verif.zero_pocket_leak          "Coolant leaked into vented weight-saving core bays!"
    @assert verif.pockets_depowderable      "Vented core bays have trapped LPBF powder!"
    @assert verif.no_bbox_clipping          "Aerospike clipped against domain bounding box!"

    # LPBF additive manufacturing DFM audit (inverted build: manifold flat on plate, spike tip UP!)
    # 20 bar Ø_flange ≈ 244 mm, ±Y LOX ports ≈ 259 mm: exceeds EOS M290 (250 mm), fits SLM 280
    # (2.3 mm/side, no practical margin) → recommended: Velo3D Sapphire / EOS M400
    dfm = analyze_overhang(model.solid; build_dir = Vec3(0f0, 0f0, -1f0), max_pct = 2.0, verbose = true)
    for mach in (:velo3d_sapphire, :eos_m400, :slm_280)
        chk = check_build_volume(dfm; machine = mach)
        println("  $(mach) fit : $(chk.fits)  margins=$(round.(chk.margin_mm, digits=1)) mm")
    end

    exports = export_aerospike_engine(model;
                                      prefix = prefix,
                                      output_dir = "output",
                                      formats = (:stl,),
                                      cutaway = true)
    export_overhang_vtk(model.solid, joinpath("output", prefix * "_dfm.vtu");
                        build_dir = Vec3(0f0, 0f0, -1f0))

    if decimate_faces > 0
        for tag in ("", "_cutaway")
            raw_stl = joinpath("output", prefix * tag * ".stl")
            dec_stl = joinpath("output", prefix * tag * "_decimated.stl")
            decimate_stl(raw_stl; output = dec_stl, target_faces = decimate_faces)
        end
    end

    (sizing = sizing, model = model, verif = verif, dfm = dfm, exports = exports)
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_aerospike_demo(; spike_profile = isempty(ARGS) ? nothing : Symbol(ARGS[1]))
end
