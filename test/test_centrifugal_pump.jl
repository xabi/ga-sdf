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

    # 3. 3D verification: flow continuity + zero casing leak + ZERO rotor-stator clash!
    chk = verify_centrifugal_pump(model; verbose=true)
    @test chk.flow_connected
    @test chk.zero_casing_leak
    @test chk.zero_rotor_stator_clash
    @test chk.clash_vol_mm3 == 0.0
    @test chk.fluid_voxels > 10_000
end
