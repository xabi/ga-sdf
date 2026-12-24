using Test, LinearAlgebra, GaSdf, StaticArrays
include("transport.jl")
include("channel.jl")
include("mac.jl")
include("convergence.jl")
const TH = TransientHeat

@testset "Oblique channel references and distance floors" begin
    c = ObliqueChannel
    @test c.reference(:plug) == 12
    @test c.reference(:poiseuille) ≈ 140/17
    @test c.reference(:layer,0.02) ≈ c.reference(:layer,0.02; intervals=8192) rtol=1e-8
    @test TH.cut_weight(0.5,-0.5,0.0) == 2
    @test TH.cut_weight(0.01,-0.99,0.1) == 10
    @test TH.cut_weight(0.0,-1.0,0.05) == 20
    @test_throws ArgumentError TH.cut_weight(0.0,-1.0,0.0)
    @test_throws ArgumentError TH.cut_weight(1.0,0.1,0.1)
    for profile in (:poiseuille,:plug), normal in c.NORMALS
        worst(m) = maximum(abs(c.solve(normal,m,s; profile,mode=:cut).error) for s in c.PHASES)
        m = round(Int,16norm(normal))
        @test worst(m) < 0.01
        @test worst(2m) < 0.30worst(m)
    end
end

@testset "Reduced oblique solution satisfies full periodic transport" begin
    normal, m, phase = (2,1,0), 12, 0.07
    layer(i) = mod(2(i[1]-1)+i[2]-1,2m)
    distance(k) = 0.5 - abs(mod((k+phase)/m + 0.5,2)-1)
    φ = [distance(layer(i)) for i in CartesianIndices((2m,2m,3))]
    mask = φ .> 0
    # Unit k, density and heat capacity. Each wall has length L*√5.
    water = (; k=1., ρ=1., cp=1.)
    dx = norm(normal)/m
    wet = 2*(2m*dx)*norm(normal)*(3dx)
    @test_throws ArgumentError TH.geometry(mask,dx,water,wet; levelset=-φ)
    @test_throws ArgumentError TH.geometry(mask,dx,water,wet; levelset=φ,match_area=true)
    for (mode,opts) in ((:stair,(;)), (:area,(;match_area=true)),
                        (:cut,(;levelset=φ)), (:cut10,(;levelset=φ,λmin=0.1)))
        r = ObliqueChannel.solve(normal,m,phase; mode)
        g = TH.geometry(mask,dx,water,wet; opts...)
        @test wet/g.voxel_area ≈ norm(normal)/sum(normal)
        θ = [r.θ[layer(i)+1] for i in g.sites]
        u = [SVector(0.,0.,r.u[layer(i)+1]) for i in g.sites]
        a = TH.project(g,u)
        rhs = similar(θ)
        integrals = TH.rhs!(rhs,θ,g,a,a,0.0)
        @test maximum(abs,rhs) < 1e-11
        @test 2TH.summary(g,integrals,1.,0.).h_W_m2K ≈ r.Nu
        @test a.rate ≈ maximum(g.diag .+ a.vz)/dx
        step = TH.advance!(θ,similar(θ),rhs,g,a,a,0.5/a.rate)
        @test step.steps == 2
        @test θ ≈ [r.θ[layer(i)+1] for i in g.sites]
    end
end

@testset "Staggered faces, periodic seam and wet area" begin
    mask = falses(6,5,4)
    mask[2:5,:,:] .= true
    dx = 0.001
    wet = 2*5*4*dx^2
    g = TH.geometry(mask,dx,fluid(:water_20C),wet)
    @test g.voxel_area ≈ wet
    m = TH.geometry(mask,dx,fluid(:water_20C),0.7wet; match_area=true)
    @test m.walls ≈ 0.7 .* g.walls
    @test m.diag-m.walls ≈ g.diag-g.walls
    indices = mac_indices(g,size(mask))
    u = zeros(Float32,8,7,6,3)
    for axis in 1:3, p in CartesianIndices(mask)
        u[p+CartesianIndex(1,1,1),axis] = 1000axis + 100p[1] + 10p[2] + p[3]
    end
    buf = zeros(Float32,length(indices)+1)
    mac_frame!(buf,indices,zero(u),u,0.25,2.0)
    for axis in 1:3
        expected = map(g.spans[axis]) do k
            p = g.sites[g.faces[k].i]
            q = Base.setindex(Tuple(p),mod1(p[axis]+1,size(mask,axis)),axis)
            (1000axis + 100q[1] + 10q[2] + q[3])/2
        end
        @test buf[g.spans[axis]] == expected
    end
    @test buf[end] == sum(u[:,:,:,3])/2
    @test_throws ArgumentError mac_frame!(buf,indices,u,u,1.1,1.)
    fill!(u,0)
    u[3:6,2:6,2:5,3] .= 2
    mac_frame!(buf,indices,u,u,0.5,1.0)
    a = TH.project_faces!(g,Float64.(buf[1:end-1]),buf[end])
    b = TH.project(g,fill(SVector(0.,0.,2.),length(g.sites)))
    @test a.f ≈ b.f
    @test a.scale ≈ 1
    @test a.vz ≈ b.vz
    @test sum(a.vz) ≈ buf[end]
    # A nonzero flux in the excluded transition band is part of the target.
    u[2,2:6,2:5,3] .= 0.25
    mac_frame!(buf,indices,u,u,0.5,1.0)
    c = TH.project_faces!(g,Float64.(buf[1:end-1]),buf[end])
    @test c.scale ≈ 1+0.25/(4*2)
    @test sum(c.vz) ≈ buf[end]
    @test c.f ≈ c.scale .* a.f
    @test_throws DimensionMismatch TH.project_faces!(g,[1.],1.)
end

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
