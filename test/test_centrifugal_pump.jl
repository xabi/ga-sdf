using Test
using GaSdf

@testset "Electric Cryogenic Centrifugal Pump (Inducer + Impeller + Spiral Volute)" begin
    spec = CentrifugalPumpSpec(
        fluid      = fluid(:lox),
        m_dot_kg_s = 2.43,
        dp_Pa      = 4.0e6,
        rpm        = 32_000.0,
    )

    # 1. Coupled Euler turbomachinery + electric motor drive sizing
    sizing = size_centrifugal_pump(spec; verbose=true)
    @test sizing.head_m > 300.0
    @test 0.15 < sizing.Ω_s < 1.2
    @test 5.0 < sizing.P_shaft_kW < 25.0
    @test sizing.P_elec_kW > sizing.P_shaft_kW > sizing.P_hyd_kW
    @test sizing.R_tip_mm > sizing.R_eye_mm > sizing.R_hub_mm > sizing.r_shaft_mm
    @test sizing.r_vol_throat_mm > sizing.r_vol_start_mm
    @test sizing.NPSHa_m > 10.0

    # 2. Build 2-part SparseGrid geometry (rotor + spiral volute casing)
    model = build_centrifugal_pump(sizing; resolution=0.40f0, verbose=true)
    @test length(model.bolt_centers) == spec.n_motor_bolts
    @test sparse_volume_mm3(model.impeller) > 5_000.0
    @test sparse_volume_mm3(model.casing)   > 20_000.0

    # Non-clipping check: neither casing nor impeller may touch the 6 voxel box boundaries
    dom_lo = Vec3(model.casing.xs[1],   model.casing.ys[1],   model.casing.zs[1])
    dom_hi = Vec3(model.casing.xs[end], model.casing.ys[end], model.casing.zs[end])
    cas_lo, cas_hi = sparse_bbox(model.casing)
    imp_lo, imp_hi = sparse_bbox(model.impeller)
    @test all(cas_lo .> dom_lo .+ model.resolution_mm)
    @test all(cas_hi .< dom_hi .- model.resolution_mm)
    @test all(imp_lo .> dom_lo .+ model.resolution_mm)
    @test all(imp_hi .< dom_hi .- model.resolution_mm)

    # Drawn blades follow the sized angles: metal on the camber line, room in between
    @test GaSdf._blade_camber(sizing, sizing.R_eye_mm)[2] ≈ cotd(sizing.β1_deg)
    @test GaSdf._blade_camber(sizing, sizing.R_tip_mm)[2] ≈ cotd(spec.β2_deg)
    @test rad2deg(GaSdf._blade_camber(sizing, sizing.R_tip_mm)[1]) ≈ sizing.blade_wrap_deg
    function blades_ok(m)
        s = m.sizing; N = s.spec.n_blades
        at(r, θ, z) = m.impeller[GaSdf._world_to_idx(m.impeller, Vec3(r * cos(θ), r * sin(θ), z))...]
        # `free` = fraction of the pitch expected open (a splitter stands at one half);
        # heights stay above the root fillets
        follows(r, z, free) = all(0:N-1) do k
            θ = 2π * k / N - GaSdf._blade_camber(s, r)[1]
            at(r, θ, s.t_shroud_mm + z) < 0 && at(r, θ + 2π * free / N, s.t_shroud_mm + z) > 0
        end
        follows(1.1 * s.R_eye_mm, 0.8 * s.b1_mm, 0.5) &&
            all(f -> follows(f * s.R_tip_mm, 0.85 * s.b2_mm, 0.25), range(0.75, 0.95, 6))
    end
    @test blades_ok(model)

    # 3. 3D verification: flow continuity + zero casing leak + ZERO rotor-stator clash!
    chk = verify_centrifugal_pump(model; verbose=true)
    @test chk.flow_connected
    @test chk.zero_casing_leak
    @test chk.zero_rotor_stator_clash
    @test chk.clash_vol_mm3 == 0.0
    @test chk.fluid_voxels > 10_000

    # 4. Efficiency estimate, stages, and warnings
    @test sizing.feasible && isempty(sizing.issues)
    @test 0.3 < sizing.η_pump < 0.55
    @test sizing.b2_mm == sizing.b2_hyd_mm > spec.passage_min_mm        # drawn as computed
    @test GaSdf.pump_efficiency(0.5, 45) > 0.85                         # large industrial pump
    @test GaSdf.pump_efficiency(2e-3, 25) > GaSdf.pump_efficiency(2e-3, 10)
    pump(; kw...) = size_centrifugal_pump(CentrifugalPumpSpec(; kw...); verbose = false)
    fixed = pump(η_total = 0.65)
    @test fixed.η_pump == 0.65 && fixed.P_shaft_kW ≈ fixed.P_hyd_kW / 0.65

    # Aerospike duty (9 MPa delivery + 0.2 MPa line)
    lox(; kw...) = pump(; m_dot_kg_s = 2.334, dp_Pa = 8.85e6, n_blades = 7, n_splitters = 0,
                        blade_t_mm = 1.2, kw...)
    ch4(; kw...) = lox(; fluid = fluid(:lch4), m_dot_kg_s = 0.730, p_vapor_Pa = 1.33e5, kw...)
    two = lox(n_stages = 2, rpm = 50_000)
    four = ch4(n_stages = 4, rpm = 60_000)
    @test two.feasible && four.feasible
    @test 38 < two.P_elec_kW < 50 && 38 < four.P_elec_kW < 50
    @test two.η_pump ≈ GaSdf.pump_efficiency(two.Q_m3s, two.n_q) - 0.04   # inter-stage losses
    one = lox(rpm = 50_000)
    @test two.U2_tip_m_s ≈ one.U2_tip_m_s / sqrt(2)                      # equal head split
    @test two.P_hyd_kW ≈ one.P_hyd_kW && two.P_elec_kW < one.P_elec_kW
    @test any(contains("too thin"), one.issues)
    @test any(contains("n_q below 10"), ch4(rpm = 40_000).issues)
    @test any(contains("cavitation"), lox(n_stages = 2, rpm = 80_000).issues)
    @test any(contains("too close"), lox(n_stages = 2, rpm = 50_000, n_splitters = 7, blade_t_mm = 1.8).issues)
    @test_throws ArgumentError build_centrifugal_pump(two; verbose = false)

    # One LOX stage of the aerospike pump, 5+5 thin blades, drawn and verified
    stage = lox(dp_Pa = 8.85e6 / 2, rpm = 50_000, n_blades = 5, n_splitters = 5)
    drawn = build_centrifugal_pump(stage; resolution = 0.30f0, verbose = false)
    ok = verify_centrifugal_pump(drawn; verbose = false)
    @test ok.flow_connected && ok.zero_casing_leak && ok.zero_rotor_stator_clash && blades_ok(drawn)

    # 5. Room between the blades at the eye, behind the inducer
    @test sizing.w1_mm >= spec.passage_min_mm && 10 < sizing.β1_deg < 35
    @test sizing.inducer_turns ≈ sizing.L_inducer_mm / (2π * sizing.R_eye_mm * tand(sizing.β1_deg))
    # Thick or numerous blades force a smaller eye with faster flow, hence more NPSH
    thin, thick = ch4(n_stages = 4, rpm = 60_000), ch4(n_stages = 4, rpm = 60_000, blade_t_mm = 1.8)
    @test thick.R_eye_mm < thin.R_eye_mm && thick.c_eye_m_s > thin.c_eye_m_s && thick.NPSHr_m > thin.NPSHr_m
    crowded = lox(n_stages = 2, rpm = 40_000, n_blades = 14, blade_t_mm = 1.8)
    @test !crowded.feasible && any(contains("cavitation"), crowded.issues)
    # Retained aerospike pumps: 5 long + 5 short blades leave > 2 mm everywhere
    for s in (lox(n_stages = 2, rpm = 50_000, n_blades = 5, n_splitters = 5),
              ch4(n_stages = 4, rpm = 60_000, n_blades = 5, n_splitters = 5))
        @test s.feasible && min(s.w1_mm, s.w2_mm, s.b2_hyd_mm) > 2.0
    end
    @test_throws ErrorException CentrifugalPumpSpec(n_stages = 0)
    @test_throws ErrorException CentrifugalPumpSpec(η_total = 1.2)
end
