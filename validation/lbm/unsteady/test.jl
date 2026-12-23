using Test, LinearAlgebra, GaSdf, StaticArrays
include("transport.jl")
include("convergence.jl")
const TH = TransientHeat

@testset "Grid comparison at fixed geometry" begin
    a = (; n=48, Q_W=6000., dp_hot_Pa=3000., dp_cold_Pa=2500.,
           h_hot_W_m2K=10000., h_cold_W_m2K=9000., feasible=true)
    b = (; a..., n=64, Q_W=6120., h_hot_W_m2K=11000., h_cold_W_m2K=8100.)
    change = grid_change(a,b)
    @test change.status == :within_tolerance
    @test change.Q ≈ 0.02
    @test change.h_hot ≈ 0.1
    @test change.h_cold ≈ -0.1
    @test grid_change(a,(; b..., Q_W=6400.)).status == :grid_sensitive
    @test grid_change(a,(; b..., dp_hot_Pa=2800.)).status == :grid_sensitive
    @test grid_change(a,(; b..., dp_cold_Pa=2700.)).status == :grid_sensitive
    @test grid_change(a,(; b..., feasible=false)).status == :constraints_failed
    @test_throws ArgumentError grid_change(b,a)
end

@testset "Velocity capture" begin
    mask = falses(10,4,4)
    mask[2:9,:,:] .= true
    opts = (; dx_m=0.001, target_flow_m3_s=1e-7, warmup=2, periods=4)
    plain = lbm_mean_flow(mask; opts...)
    average = zero(plain.velocity_m_s)
    samples = Int[]
    function capture(s)
        push!(samples, s.index)
        s.index > 0 && (average .+= s.velocity_scale .* s.velocity_lattice)
    end
    saved = lbm_mean_flow(mask; opts..., on_sample=capture)
    @test saved == plain
    @test samples == (1-2plain.checks_per_period):4plain.checks_per_period
    @test average / (4plain.checks_per_period) ≈ saved.velocity_m_s
end

@testset "Constant flow and energy storage" begin
    water = fluid(:water_20C)
    n = 24
    dx = 1e-4
    mask = falses(n+2,2,2)
    mask[2:end-1,:,:] .= true
    sites = findall(mask)
    vz(p) = 1.5e-3*(1 - ((2p[1]-n-3)/n)^2)
    u = [SVector(0.,0.,vz(p)) for p in sites]
    wet = 8dx^2
    g = TH.geometry(mask, dx, water, wet)
    a = TH.project(g,u)
    b = TH.project(g,1.5 .* u)
    steady = periodic_heat(mask,(; sites,velocity_m_s=u,dx_m=dx);
                           water,wet_area_m2=wet,Dh_m=2n*dx,tolerance=1e-10)
    θ = copy(steady.deficit_K)
    tmp, rhs = similar(θ),similar(θ)
    dt = 0.02
    it = TH.advance!(θ,tmp,rhs,g,a,a,dt)
    s = TH.summary(g,it.integrals,dt,sum(θ)-sum(steady.deficit_K))
    @test s.h_W_m2K ≈ steady.h_W_m2K rtol=1e-8
    @test s.h_W_m2K*2n*dx/water.k ≈ 140/17 rtol=0.01
    @test θ ≈ steady.deficit_K rtol=1e-8
    @test s.balance_error < 1e-10
    # Positive transient storage when flow increases by 50%.
    θ0 = sum(θ)
    pulse = TH.advance!(θ,tmp,rhs,g,a,b,dt)
    s = TH.summary(g,pulse.integrals,dt,sum(θ)-θ0)
    @test s.storage > 0
    @test s.balance_error < 1e-10
    @test pulse.integrals[1] ≈ dt*1.25*sum(a.vz)
    @test_throws ArgumentError TH.advance!(θ,tmp,rhs,g,a,b,dt; cfl=0.7)
end

@testset "Gyroid under frozen and fluctuating velocities" begin
    mask = tpms_cell_mask(:gyroid; L_cell_mm=8.,wall_t_mm=1.2,n=16,side=:cold)
    dx = 0.008/16
    water = fluid(:water_20C)
    sites = findall(mask)
    u = [SVector(0.01sin(p[2]),0.01cos(p[1]),0.06) for p in sites]
    v = [SVector(-w[1],-w[2],w[3]) for w in u]
    wet = 1.8e-4
    g = TH.geometry(mask,dx,water,wet)
    a,b = TH.project(g,u),TH.project(g,v)
    nbr, flux = GaSdf._heat_faces(mask,sites,u)
    expected = (flux[5,:] .- flux[6,:]) ./ 2
    @test a.vz ≈ expected .* (sum(last,u)/sum(expected)) rtol=1e-9
    @test sum(b.vz) ≈ sum(a.vz)
    steady = periodic_heat(mask,(; sites,velocity_m_s=u,dx_m=dx);
                           water,wet_area_m2=wet,Dh_m=0.0034)
    @test steady.converged
    θ = copy(steady.deficit_K)
    tmp, rhs = similar(θ), similar(θ)
    TH.rhs!(rhs,θ,g,a,a,0.5)
    @test norm(rhs) / (dx*norm(a.vz)) < 1.01e-6
    function step(cfl)
        x = copy(θ)
        t = 0.02
        r = TH.advance!(x,tmp,rhs,g,a,b,t; cfl)
        s = TH.summary(g,r.integrals,t,sum(x)-sum(θ))
        @test s.balance_error < 1e-10
        x
    end
    coarse, fine, finer = step(0.4),step(0.2),step(0.1)
    @test norm(fine-finer) < norm(coarse-fine)
    @test norm(finer-θ) > 10norm(fine-finer)
end
