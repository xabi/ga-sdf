@testset "Copper alloys against temperature" begin
    cu, gr = copper_alloy(:cucrzr), copper_alloy(:grcop42)
    @test_throws ArgumentError copper_alloy(:copper)

    # Handbook fits evaluated by hand at 20 °C and 500 °C.
    @test cu.yield_MPa(293.15) ≈ 289.31 atol=0.02
    @test cu.yield_MPa(773.15) ≈ 165.42 atol=0.02
    @test cu.yield_MPa(773.15) - cu.yield_min_MPa(773.15) ≈ 48.34 atol=0.01
    @test cu.yield_MPa(200.0) == cu.yield_MPa(293.15) # no data below 20 °C

    # Strain from the mean coefficient gives back A T² + B T from 293.15 K.
    strain(a, T) = a.alpha_mean(T) * (T - 293.15)
    q(T) = 4.947e-9 * T^2 + 1.289e-5 * T
    @test strain(cu, 873.15) ≈ q(873.15) - q(293.15) rtol=1e-12
    # Source fit with its own zero: 0.75 % at 700 K and 1.16 % at 900 K.
    source(T) = strain(cu, T) + q(293.15) - 3.968e-3
    @test source(700.0) ≈ 0.0075 atol=1e-4
    @test source(900.0) ≈ 0.0116 atol=1e-4
    @test isnan(gr.yield_min_MPa(800.0))        # no published scatter

    for a in (cu, gr)
        Ts = 293.15:20:950
        @test issorted(a.yield_MPa.(Ts); rev=true)
        @test issorted(a.E_MPa.(Ts); rev=true)
        @test all(>(0), a.yield_MPa.(Ts))
    end
end
