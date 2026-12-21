using Test
using GaSdf
include(joinpath(@__DIR__, "..", "validation", "dutkowski_2025", "benchmark.jl"))

@testset "Dutkowski 2025 — fixed gyroid specimen" begin
    r = Dutkowski2025.benchmark()
    @test length(r.thermal) == 49
    @test length(r.flows) == 4
    @test r.A_m2 ≈ 0.0495 rtol=0.005
    @test r.Dh_mm ≈ 12.13 atol=0.05
    @test first(r.thermal).Q_read_W ≈ 256 atol=1
    @test last(r.thermal).U_read_W_m2K ≈ 447 atol=1
    @test all(t -> 400 < t.Re_hot < 1300 && 0 < t.U_at_Re_W_m2K, r.thermal)
    @test r.U_MAPE_pct ≈ sum(abs(t.U_error_pct) for t in r.thermal)/49
    @test first(r.flows).dp_read_Pa ≈ 316 atol=2
    @test last(r.flows).dp_read_Pa ≈ 1592 atol=2
    @test issorted([f.dp_model_Pa for f in r.flows])
    @test issorted([f.Re_model for f in r.flows])
    for f in r.flows
        @test f.Q_at_8_W < f.Q_at_25_W
        @test f.Q_read_min_W < f.Q_read_max_W
        @test 0 < f.dp_model_Pa
        @test f.Re_model > 0
    end
    # Check SI conversion and energy balance independently of the plotted Re.
    spec = Dutkowski2025.conditions(8, 7.94)
    @test spec.m_dot_cold_kg_s * 3600 ≈ 7.94
    cell = GaSdf._measured_hx_cell(measure_tpms_cell(:gyroid; L_cell_mm=20, wall_t_mm=0.5))
    low = Dutkowski2025.performance(cell, 8, 7.94)
    @test low.cold.v ≈ (7.94/3600) / (spec.fluid_cold.ρ * cell.porosity * 0.04^2)
    @test low.Q_W ≈ spec.m_dot_cold_kg_s * spec.fluid_cold.cp * (low.T_cold_out - spec.T_cold_in_K)
    @test low.Q_W ≈ spec.m_dot_hot_kg_s * spec.fluid_hot.cp * (spec.T_hot_in_K - low.T_hot_out)
    @test low.Q_W ≈ first(r.flows).Q_at_8_W
    @testset "Velocity references and pressure taps" begin
        @test Dutkowski2025.water_viscosity(293.15) ≈ 1.002e-3 rtol=0.001
        @test_throws DomainError Dutkowski2025.water_viscosity(400.0)
        @test first(r.hydraulics).f_read ≈ 24.65 atol=0.03
        @test r.hydraulics[2].f_read ≈ 19.76 atol=0.03
        sections = Dutkowski2025.cold_sections_mm2(128)
        @test sum(sections)/length(sections) ≈ cell.porosity * 1600
        @test minimum(sections) > 700
        @test maximum(sections) < 800
        (; ρ, μ) = spec.fluid_cold
        for (f, h) in zip(r.flows, r.hydraulics)
            m = f.cold_kg_h / 3600
            @test h.Re_model ≈ m * r.Dh_mm * 1e3 / (μ * h.section_mean_mm2)
            @test h.Re_circle ≈ 4m / (π * μ * 0.0113)
            @test h.Re_core_min < h.Re_core_max < f.Re_cold/5
            @test h.L_circle_m ≈ 0.6 atol=0.005
            @test f.dp_model_Pa ≈ h.dp_core_Pa + 1.25ρ * h.v_core_m_s^2
            @test h.dp_with_port_Pa ≈ h.dp_core_Pa + 1.25ρ * h.v_port_m_s^2
            @test h.dp_core_Pa + h.K_port_required * ρ * h.v_port_m_s^2/2 ≈ f.dp_read_Pa
        end
    end
    mktempdir() do dir
        Dutkowski2025.report(r, dir)
        @test length(readlines(joinpath(dir, "thermal.csv"))) == 50
        @test length(readlines(joinpath(dir, "flows.csv"))) == 5
        @test length(readlines(joinpath(dir, "hydraulics.csv"))) == 5
        @test occursin("</svg>", read(joinpath(dir, "comparison.svg"), String))
    end
end
