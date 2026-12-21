using Test
using GaSdf
include(joinpath(@__DIR__, "..", "validation", "lbm", "hx5kw.jl"))

@testset "Periodic hydraulic and thermal transport" begin
    c = HX5kW.pipe_check(32)
    @test c.r.settled
    @test c.r.mass_error < 1e-9
    @test c.r.mach < 0.1
    @test abs(c.pressure_error) < 0.05
    @test c.h.converged
    @test c.h.residual < 1e-6
    @test c.h.energy_error < 1e-6
    @test abs(c.Nu_error) < 0.01
    @test c.h.flow_m3_s ≈ c.r.flow_m3_s
    @test length(c.r.pressure_samples_Pa) == 24*c.r.checks_per_period
    water = fluid(:water_20C)
    @test c.h.heat_W ≈ water.ρ * water.cp * c.r.flow_m3_s * c.r.dx_m rtol=1e-6

    # A periodic passage between parallel plates with a parabolic profile
    # has Nu = 140/17 for a uniform heat flux on both walls.
    n = 32
    dx = 1e-4
    mask = falses(n+2,2,2)
    mask[2:end-1,:,:] .= true
    sites = findall(mask)
    vz(p) = 1.5e-3*(1 - ((2p[1]-n-3)/n)^2)
    flow = (; sites, dx_m=dx, velocity_m_s=[(0.0,0.0,vz(p)) for p in sites])
    heat(m; kwargs...) = periodic_heat(m,flow; water,wet_area_m2=8dx^2,Dh_m=2n*dx,kwargs...)
    plates = heat(mask)
    @test plates.converged
    @test plates.Nu ≈ 140/17 rtol=0.01
    @test plates.heat_W ≈ water.ρ*water.cp*plates.flow_m3_s*2dx rtol=1e-6
    @test ismissing(heat(mask; max_iters=1).Nu)
    @test_throws ArgumentError heat(.!mask)
    @test_throws ArgumentError lbm_mean_flow(mask; dx_m=dx,target_flow_m3_s=1e-9,periods=3)
    @test_throws ArgumentError lbm_mean_flow(mask; dx_m=dx,target_flow_m3_s=-1e-9)
    @test_throws ArgumentError lbm_mean_flow(trues(3,3,3); dx_m=dx,target_flow_m3_s=1e-9)
    # A real non-axial flow exercises face projection and heat conservation.
    g = HX5kW.LBMValidation.gyroid(16)
    gm = HX5kW.LBMValidation.gyroid_mask(16)
    h = periodic_heat(gm,g; water,wet_area_m2=0.0012,Dh_m=0.012)
    @test h.converged && h.Nu > 0
    @test h.flow_m3_s ≈ g.flow_m3_s
    @test h.heat_W ≈ water.ρ * water.cp * g.flow_m3_s * 0.020 rtol=1e-6
end
