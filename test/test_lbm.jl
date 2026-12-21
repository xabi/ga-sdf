using Test
using GaSdf
include(joinpath(@__DIR__, "..", "validation", "lbm", "reynolds.jl"))
using .ReynoldsSweep: LBMValidation

@testset "Periodic D3Q19 flow" begin
    @testset "Links and flow paths" begin
        mask = falses(6,5,4)
        mask[2:4,2:3,:] .= true
        links = GaSdf._lbm_links(mask, findall(mask))
        @test sort(vec(links)) == collect(1:length(links))
        @test links[3,1] == 2  # -x hits the wall and becomes +x
        @test links[7,1] == 19*18 + 7  # -z wraps to the last layer
        solve(m; dx=1e-3, g=0.01, kw...) = lbm_flow(m; dx_m=dx, gradient_Pa_m=g, kw...)
        @test_throws ArgumentError solve(mask; dx=0)
        @test_throws ArgumentError solve(mask; g=NaN)
        @test_throws ArgumentError solve(mask; g=1e6)
        @test_throws ArgumentError solve(mask; check_every=0)
        @test_throws ArgumentError solve(mask; trt_tau=0.5)
        @test_throws ArgumentError solve(mask; target_flow_m3_s=1e-8)
        @test_throws ArgumentError lbm_flow(mask; dx_m=0.001)
        @test_throws ArgumentError lbm_flow(mask; dx_m=0.001, target_flow_m3_s=-1e-8)
        @test_throws ArgumentError lbm_flow(mask; dx_m=0.001, target_flow_m3_s=1.0)
        @test_throws ArgumentError solve(trues(3,3,3))
        @test_throws ArgumentError solve(falses(3,3,3))
        blocked = copy(mask)
        blocked[:,:,2] .= false
        @test_throws ArgumentError solve(blocked)
        isolated = copy(mask)
        isolated[6,5,1] = true
        @test_throws ArgumentError solve(isolated)
        early = solve(mask; max_steps=1)
        @test !early.converged && early.steps == 1
        @test ismissing(early.resistance_Pa_s_m3)
    end
    @testset "TRT and prescribed flow" begin
        tube = ReynoldsSweep.check_pipe(24, 103.4)
        @test abs(tube.pressure_error) < 0.05
        @test tube.profile_error < 0.05
        @test abs(tube.flow_error) < 1e-6
        @test tube.tau ≈ 0.5 + 3 * 0.014 * 24/103.4
        ref = first(ReynoldsSweep.Dutkowski2025.benchmark().hydraulics)
        h, r = ReynoldsSweep.simulate(24, ref)
        @test r.converged && r.mach < 0.1
        @test r.flow_m3_s * 4 * 998.2 * 3600 ≈ ref.cold_kg_h rtol=1e-6
        @test h.dp_lbm_core_Pa ≈ r.dp_Pa * 10
        @test h.dp_1d_core_Pa ≈ 0.15844 atol=1e-4
        @test h.Re_core ≈ 35.66 atol=0.01
        # Replay the inferred gradient with no controller and a smaller time step.
        replay = LBMValidation.gyroid(24; gradient_Pa_m=r.dp_Pa/0.02,
            trt_tau=0.5+0.8*(h.tau-0.5), check_every=48, max_steps=40000)
        @test replay.converged
        @test replay.dt_s ≈ 0.8r.dt_s
        @test replay.flow_m3_s ≈ r.flow_m3_s rtol=0.005
    end
    @testset "Hagen–Poiseuille" begin
        coarse = LBMValidation.pipe(16)
        fine = LBMValidation.pipe(32)
        @test coarse.result.converged && fine.result.converged
        @test abs(fine.flow_error) < 0.05
        @test fine.profile_error < 0.05
        @test abs(fine.flow_error) < abs(coarse.flow_error)
        @test fine.profile_error < coarse.profile_error
        @test fine.result.mass_error < 1e-10
        @test fine.result.mach < 0.1
        @test fine.result.residual < 1e-6
        # A longer periodic tube doubles pressure drop for two layers,
        # while halving the gradient halves the volume flow.
        half = LBMValidation.pipe(16; layers=2, gradient_Pa_m=0.02).result
        @test half.converged
        @test half.dp_Pa ≈ coarse.result.dp_Pa
        @test 2 * half.flow_m3_s ≈ coarse.result.flow_m3_s rtol=0.001
        @test_throws ErrorException LBMValidation.pipe(16; gradient_Pa_m=0.2)
    end
    @testset "Single cold gyroid labyrinth" begin
        r = LBMValidation.gyroid(24)
        m = measure_tpms_cell(:gyroid; L_cell_mm=20, wall_t_mm=0.5, samples_per_axis=24)
        @test r.porosity ≈ m.porosity_cold
        @test r.converged && r.residual < 1e-6
        @test r.mass_error < 1e-10 && r.density_error < 0.01
        @test r.dp_Pa ≈ 0.02 * 0.020
        @test r.flow_m3_s ≈ r.mean_z_m_s * m.porosity_cold * 0.020^2
        @test r.flow_m3_s > 0
        @test r.resistance_Pa_s_m3 ≈ r.dp_Pa / r.flow_m3_s
        @test maximum(abs(v[1]) for v in r.velocity_m_s) > 0.1 * r.mean_z_m_s
        @test maximum(abs(v[2]) for v in r.velocity_m_s) > 0.1 * r.mean_z_m_s
        mktempdir() do dir
            LBMValidation.export_cell(joinpath(dir, "gyroid"), r, 24)
            @test filesize(joinpath(dir, "gyroid.vti")) > 0
            plot = joinpath(dir, "flow.svg")
            LBMValidation.plot_results(plot, LBMValidation.pipe(24), 24, r)
            @test occursin("</svg>", read(plot, String))
        end
    end
end
