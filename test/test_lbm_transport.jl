using Test
using GaSdf
using Statistics: mean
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
    @test_throws ArgumentError lbm_mean_flow(mask; dx_m=dx,target_flow_m3_s=1e-9,collision=:unknown)
    @test_throws ArgumentError lbm_mean_flow(trues(3,3,3); dx_m=dx,target_flow_m3_s=1e-9)

    # Regularized option remains available and accurate on Poiseuille
    c_reg = HX5kW.pipe_check(32; collision=:regularized)
    @test c_reg.r.settled && c_reg.r.collision === :regularized
    @test abs(c_reg.pressure_error) < 0.05 && abs(c_reg.Nu_error) < 0.01

    # Default TRT+Smagorinsky (Λ=3/16) matches steady TRT at Cs=0 and is timestep-invariant on a gyroid
    gm = HX5kW.LBMValidation.gyroid_mask(24; pitch_mm=8.0, wall_mm=1.2)
    dx_g = 8e-3 / 24
    q_g = 6.0e-7
    r_trt0 = lbm_mean_flow(gm; dx_m=dx_g, target_flow_m3_s=q_g, smagorinsky=0.0,
                           lattice_speed=0.008, warmup=10, periods=12)
    r_ref  = lbm_flow(gm; dx_m=dx_g, target_flow_m3_s=q_g, trt_tau=r_trt0.tau,
                      check_every=48, max_steps=40000)
    @test r_trt0.settled && r_trt0.collision === :trt
    @test r_ref.converged
    @test isapprox(r_trt0.dp_Pa, r_ref.dp_Pa; rtol=5e-3)
    r_u1 = lbm_mean_flow(gm; dx_m=dx_g, target_flow_m3_s=q_g, smagorinsky=0.17, sgs=:smagorinsky,
                         lattice_speed=0.005, warmup=10, periods=12)
    r_u2 = lbm_mean_flow(gm; dx_m=dx_g, target_flow_m3_s=q_g, smagorinsky=0.17, sgs=:smagorinsky,
                         lattice_speed=0.009, warmup=10, periods=12)
    @test r_u1.settled && r_u2.settled && r_u2.sgs === :smagorinsky
    @test isapprox(r_u1.dp_Pa, r_u2.dp_Pa; rtol=5e-3)
    @test length(r_u2.nu_sgs_m2_s) == length(r_u2.sites)
    @test all(>=(0.0), r_u2.nu_sgs_m2_s)
    @test maximum(r_u2.nu_sgs_m2_s) > 0.0
    @test all(==(0.0), r_trt0.nu_sgs_m2_s)
    @test r_trt0.sgs === :none

    # Laminar steady flow: the default shear-improved Smagorinsky (Lévêque et al. 2007)
    # subtracts the mean shear, so it switches off and recovers Cs = 0, while plain
    # Smagorinsky adds a spurious eddy viscosity and pressure drop.
    r_sism = lbm_mean_flow(gm; dx_m=dx_g, target_flow_m3_s=q_g,
                           lattice_speed=0.008, warmup=10, periods=12)
    ν_w = water.μ / water.ρ
    @test r_sism.settled && r_sism.sgs === :shear_improved
    @test isapprox(r_sism.dp_Pa, r_trt0.dp_Pa; rtol=2e-3)
    @test r_u2.dp_Pa > 1.05 * r_trt0.dp_Pa
    @test all(>=(0.0), r_sism.nu_sgs_m2_s)
    @test maximum(r_sism.nu_sgs_m2_s) < 1e-2 * ν_w
    @test mean(r_u2.nu_sgs_m2_s) > 0.05 * ν_w
    @test_throws ArgumentError lbm_mean_flow(gm; dx_m=dx_g, target_flow_m3_s=q_g, sgs=:wale)

    # 2nd-order TVD vs 1st-order upwind, turbulent Pr_t & Kader wall model on gyroid
    h_upw   = periodic_heat(gm, r_u2; water, wet_area_m2=2.0e-4, Dh_m=3.4e-3, scheme=:upwind)
    h_tvd   = periodic_heat(gm, r_u2; water, wet_area_m2=2.0e-4, Dh_m=3.4e-3, scheme=:tvd)
    h_turb  = periodic_heat(gm, r_u2; water, wet_area_m2=2.0e-4, Dh_m=3.4e-3, scheme=:tvd, Pr_t=0.85)
    h_kader = periodic_heat(gm, r_u2; water, wet_area_m2=2.0e-4, Dh_m=3.4e-3, scheme=:tvd, Pr_t=0.85, wall_model=:kader)
    @test h_upw.converged && h_upw.scheme === :upwind && h_upw.energy_error < 1e-6
    @test h_tvd.converged && h_tvd.scheme === :tvd && h_tvd.energy_error < 1e-6
    @test h_turb.converged && h_turb.Pr_t == 0.85 && h_turb.energy_error < 1e-6
    @test h_kader.converged && h_kader.wall_model === :kader && h_kader.energy_error < 1e-6
    @test h_tvd.Nu < h_upw.Nu                # TVD eliminates 1st-order upwind numerical diffusion
    @test h_turb.max_cell_Pe < h_tvd.max_cell_Pe
    @test h_turb.Nu > h_tvd.Nu               # turbulent interior mixing increases bulk Nu
    @test h_kader.Nu >= h_turb.Nu            # Kader factor E >= 1
    # Laminar Poiseuille (y+ << 1): Kader reduces identically to molecular wall conduction
    mask_p = [(i - 35/2)^2 + (j - 35/2)^2 < 16^2 for i=1:34, j=1:34, k=1:1]
    h_pk = periodic_heat(mask_p, c.r; water, wet_area_m2=π*0.010*c.r.dx_m, Dh_m=0.010, wall_model=:kader)
    @test h_pk.converged && h_pk.max_yplus < 1.0
    @test isapprox(h_pk.Nu, c.h.Nu; rtol=1e-4)
    @test_throws ArgumentError periodic_heat(gm, r_u2; water, wet_area_m2=2.0e-4, Dh_m=3.4e-3, scheme=:invalid)
    @test_throws ArgumentError periodic_heat(gm, r_u2; water, wet_area_m2=2.0e-4, Dh_m=3.4e-3, wall_model=:invalid)
    @test_throws ArgumentError periodic_heat(gm, r_u2; water, wet_area_m2=2.0e-4, Dh_m=3.4e-3, Pr_t=-0.5)
    @test_throws ArgumentError heat(mask; Pr_t=0.85)  # missing nu_sgs_m2_s

    # A real non-axial flow exercises face projection and heat conservation.
    g = HX5kW.LBMValidation.gyroid(16)
    gm20 = HX5kW.LBMValidation.gyroid_mask(16)
    h = periodic_heat(gm20,g; water,wet_area_m2=0.0012,Dh_m=0.012)
    @test h.converged && h.Nu > 0
    @test h.flow_m3_s ≈ g.flow_m3_s
    @test h.heat_W ≈ water.ρ * water.cp * g.flow_m3_s * 0.020 rtol=1e-6
end
