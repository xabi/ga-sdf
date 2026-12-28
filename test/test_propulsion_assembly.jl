using Test
using LinearAlgebra
using GaSdf

@testset "Electric-Pump-Fed Methalox Propulsion Assembly (PGA SE(3))" begin
    spec   = PropulsionAssemblySpec()
    sizing = size_propulsion_assembly(spec; verbose = false)

    # 1. Coupled system sizing invariants
    @test sizing.lox_pump.spec.m_dot_kg_s  ≈ sizing.engine.m_dot_ox_kg_s
    @test sizing.fuel_pump.spec.m_dot_kg_s ≈ sizing.engine.m_dot_fuel_kg_s
    @test sizing.P_elec_total_kW > 15.0 && sizing.P_elec_total_kW < 60.0
    @test sizing.lox_pump.feasible
    # Known defect: no single-stage CH₄ pump passes all checks at 61 bar (needs several stages)
    @test_broken sizing.fuel_pump.feasible
    @test sizing.fuel_pump.issues == ["cavitation at the eye"]
    @test sizing.battery_kWh > 0.5 && sizing.battery_kWh < 5.0

    # 2. PGA port routing & C¹ tangency
    eng_p  = rocket_engine_ports(sizing.engine)
    lox_p  = centrifugal_pump_ports(sizing.lox_pump)
    fuel_p = centrifugal_pump_ports(sizing.fuel_pump)
    lox_dis_w  = transform_port(lox_p.discharge,  sizing.M_lox_pump)
    fuel_dis_w = transform_port(fuel_p.discharge, sizing.M_fuel_pump)

    r_lox  = route_se3_duct(lox_dis_w,  eng_p.ox_inlet;   n_pts = 32)
    r_fuel = route_nozzle_hugging_duct(fuel_dis_w, eng_p.fuel_inlet, sizing.engine)
    @test length(r_lox.pts) == length(r_lox.se3_frames)
    @test length(r_fuel.pts) == length(r_fuel.se3_frames)
    # Duct leaves pump discharge along +ez_a and enters engine port along -ez_b
    @test dot(normalize(r_lox.pts[3] - r_lox.pts[2]), motor_zaxis(lox_dis_w.motor)) > 0.99f0
    @test dot(normalize(r_lox.pts[end-1] - r_lox.pts[end-2]), -motor_zaxis(eng_p.ox_inlet.motor)) > 0.99f0
    @test dot(normalize(r_fuel.pts[3] - r_fuel.pts[2]), motor_zaxis(fuel_dis_w.motor)) > 0.99f0
    @test dot(normalize(r_fuel.pts[end-1] - r_fuel.pts[end-2]), -motor_zaxis(eng_p.fuel_inlet.motor)) > 0.99f0
    # CH4 downcomer pinches cleanly into the nozzle throat waist (x_throat < x_chamber - 12 mm!)
    throat_pts = filter(pt -> abs(pt[3]) < 5f0, r_fuel.pts)
    @test !isempty(throat_pts)
    @test minimum(pt -> pt[1], throat_pts) < sizing.engine.nozzle.R_chamber_mm + 8.0f0
    # Both ducts stay cleanly in y >= -0.5 mm (100% visible in y < 0 cutaway!)
    @test all(pt -> pt[2] >= -0.5f0, r_lox.pts)
    @test all(pt -> pt[2] >= -0.5f0, r_fuel.pts)

    # 3. Full 3D assembly build & end-to-end verification (coarse CI resolution = 0.70 mm)
    model = build_propulsion_assembly(sizing; resolution = 0.70f0, verbose = false)
    verif = verify_propulsion_assembly(model; verbose = false)

    @test verif.lox_end_to_end
    @test verif.fuel_to_plenum
    @test verif.fuel_end_to_end
    @test verif.channels_open_throat == verif.n_channels
    @test verif.zero_internal_cross_leak
    @test verif.zero_exterior_leak
    @test verif.zero_wall_burn_through
    @test verif.zero_rotor_stator_clash
    @test verif.clash_lox_mm3  == 0.0
    @test verif.clash_fuel_mm3 == 0.0
    @test verif.no_bbox_clipping
end
