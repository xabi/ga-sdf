using Test
using LinearAlgebra
using GaSdf

@testset "Bi-Propellant Coaxial Swirl Rocket Injector (PGA + Lattice + Zero Cross-Leak)" begin
    spec = SwirlInjectorSpec(
        thrust_N      = 25_000.0,
        p_c_Pa        = 3.0e6,
        OF_ratio      = 2.4,
        fluid_ox      = fluid(:lox),
        fluid_fuel    = fluid(:rp1),
        n_elements    = 7,
        n_swirl_slots = 3,
    )

    # 1. Coupled propulsion + hydraulic + structural sizing
    sizing = size_swirl_injector(spec; verbose=false)
    @test sizing.Isp_s > 250.0
    @test isapprox(sizing.m_dot_ox_kg_s / sizing.m_dot_fuel_kg_s, spec.OF_ratio; rtol=1e-6)
    @test isapprox(sizing.m_dot_ox_kg_s + sizing.m_dot_fuel_kg_s, sizing.m_dot_tot_kg_s; rtol=1e-6)
    @test sizing.r_ox_mm >= 2.0
    @test sizing.gap_fuel_mm >= spec.gap_min_mm
    @test sizing.swirl_number > 0.3
    @test sizing.t_shell_mm >= spec.shell_t_min_mm

    # 2. Build 3D SparseGrid geometry with PGA placement & Lattice dome truss
    model = build_swirl_injector(sizing; resolution=0.5f0, verbose=false)
    @test length(model.element_centers) == 7
    @test length(model.bolt_centers) == spec.n_bolts
    # Verify PGA radial symmetry of outer ring (6 elements at identical radius)
    r_outer = [hypot(c[1], c[2]) for c in model.element_centers[2:end]]
    @test all(r -> isapprox(r, sizing.element_rings[2][1]; atol=1e-2), r_outer)
    @test sparse_volume_mm3(model.solid) > 30_000.0

    # 3. Rocket-safety topological flood-fill verification (ZERO INTERNAL CROSS-LEAK!)
    safety = verify_injector_integrity(model; verbose=true)
    @test safety.ox_reaches_chamber
    @test safety.fuel_reaches_chamber
    @test safety.zero_internal_cross_leak
    @test safety.ox_internal_voxels > 5_000
    @test safety.fuel_internal_voxels > 5_000
end
