using Test, GaSdf
include("cycles.jl")
using .CycleCases: thermal, pressure, gradient
using .CalculixSlab: E, NU, ALPHA, H, slab_grid

@testset "Plastic cycles on C3D8 and C3D10 bars" begin
    for tetra in (false,true)
        # Uniform axial restraint. Signed plastic strain follows from
        # zero total axial strain. PEEQ instead accumulates both directions.
        for (peak,hot,cold,history) in (
                (380.,-80.,0.,zeros(6)),
                (450.,-100.,50.,fill(0.0005,6)),
                (600.,-100.,100.,0.001 .* (2:7)))
            states = thermal(peak;tetra)
            @test length(states) == 6
            for (i,s) in enumerate(states)
                stress = s.mechanics.stress_MPa
                @test maximum(abs,stress[3,:,:] .- (isodd(i) ? hot : cold)) < 1e-6
                @test maximum(abs,stress[[1,2,4,5,6],:,:]) < 1e-6
                @test maximum(abs,s.peeq .- history[i]) < 1e-9
            end
        end
        # Uniaxial load to 120 MPa. Isotropic slope 10 GPa gives
        # 0.002 permanent strain plus 0.0012 recoverable elastic strain.
        for (i,s) in enumerate(pressure(;tetra))
            m = s.mechanics
            z = getindex.(m.mesh.nodes_mm,3)
            @test maximum(abs,m.stress_MPa[3,:,:] .+ (isodd(i) ? 120. : 0.)) < 1e-6
            @test maximum(abs,s.peeq .- 0.002) < 1e-9
            @test maximum(abs,m.displacement_mm[3,:] .+ z .* (isodd(i) ? 0.0032 : 0.002)) < 1e-9
        end
    end
end

# Independent layer solution. q = σxx - σzz, σxx = σyy, σzz = -p.
# The two equal in-plane plastic strains change by sign(q) * ΔPEEQ / 2.
function layer_cycle(z)
    ep = peeq = 0.0
    map(1:6) do i
        ΔT,p = isodd(i) ? (80. + 160. * z/H,6.) : (0.,0.)
        trial = ((1-2NU)*p - E*(ALPHA*ΔT+ep))/(1-NU)
        d = max(0.,abs(trial)-100.0 - 10000*peeq)/(10000+E/(2*(1-NU)))
        ep += sign(trial)*d/2
        peeq += d
        q = trial-sign(trial)*E*d/(2*(1-NU))
        ez = ALPHA*ΔT + (-p-2NU*(q-p))/E - 2ep
        (;peeq,q,ez)
    end
end

@testset "Biaxial slab with pressure and transferred temperatures" begin
    surface = last(layer_cycle(H)).peeq
    errors = Float64[]
    for n in (4,8)
        (;steps,targets) = gradient(n)
        dx = H/n
        mesh = first(steps).mechanics.mesh
        top = findall(p -> p[3]==H,mesh.nodes_mm)
        layers = [layer_cycle((k-0.5)*dx) for k in 1:n]
        @test all(i -> abs(targets[1][i] - (380 + 160*mesh.nodes_mm[i][3]/H)) < 1e-5,eachindex(targets[1]))
        for (i,s) in enumerate(steps)
            r = s.mechanics
            @test maximum(abs,r.stress_MPa[3,:,:] .+ (isodd(i) ? 6. : 0.)) < 1e-6
            predicted = [layers[I[3]-1][i] for I in mesh.voxels]
            @test maximum(abs,s.peeq .- getproperty.(predicted,:peeq)') < 1e-9
            @test maximum(abs,r.von_mises_MPa .- abs.(getproperty.(predicted,:q))') < 1e-4
            uz = dx*sum(layer[i].ez for layer in layers)
            @test maximum(abs,r.displacement_mm[3,top] .- uz) < 1e-8
        end
        fields = calculix_fields(slab_grid(n),last(steps))
        @test fields.n_unmapped == 0
        @test fields.peeq_max[1,1,n+1] ≈ maximum(last(steps).peeq)
        push!(errors,abs(maximum(last(steps).peeq)-surface))
    end
    @test errors[2] < 0.55errors[1]
    fine = gradient(8;substeps=20)
    @test maximum(last(fine.steps).peeq) ≈ surface-errors[2] atol=1e-9
end
