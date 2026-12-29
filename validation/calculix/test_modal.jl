using Test, GaSdf, LinearAlgebra
include("modal.jl")
using .ModalCases: beam_modes, tube_modes, axial_Hz, axial_mac, bending_Hz, RHO, WIDTH, L

@testset "CalculiX longitudinal and bending eigenmodes" begin
    coarse = beam_modes(2;axial=true)
    fine = beam_modes(4;axial=true)
    heavy = beam_modes(2;axial=true,density=4RHO)
    @test 2heavy.frequencies_Hz ≈ coarse.frequencies_Hz rtol=2e-6
    @test size(fine.shapes) == (3,length(fine.mesh.nodes_mm),4)
    for k in 1:4
        exact = axial_Hz(k)
        @test abs(fine.frequencies_Hz[k]/exact-1) < 0.001
        @test abs(fine.frequencies_Hz[k]-exact) < 0.3abs(coarse.frequencies_Hz[k]-exact)
        @test axial_mac(fine,k) > 0.99999
        @test maximum(norm,eachcol(fine.shapes[:,:,k])) ≈ 1.
    end
    @test all(iszero,fine.shapes[1:2,:,:])
    mass = WIDTH^2*L*1e-9*RHO
    @test fine.effective_mass_kg[3,1]/mass ≈ 8/π^2 rtol=0.001
    @test sum(fine.effective_mass_kg[3,:]) < mass
    a,b = beam_modes(2),beam_modes(4)
    for r in (a,b)
        @test r.frequencies_Hz[1] ≈ r.frequencies_Hz[2] rtol=1e-5
        @test r.frequencies_Hz[3] ≈ r.frequencies_Hz[4] rtol=1e-5
        # The basis can rotate within a repeated pair.
        mx,my = sum(r.effective_mass_kg[1:2,1:2];dims=2)
        @test mx ≈ my rtol=1e-5
        @test 0.59 < mx/mass < 0.64
    end
    @test abs(b.frequencies_Hz[1]/bending_Hz()-1) < 0.02
    @test abs(b.frequencies_Hz[1]-bending_Hz()) < abs(a.frequencies_Hz[1]-bending_Hz())
end

@testset "Curved C3D10 tube and clustered modes" begin
    mktempdir() do dir
        base = joinpath(dir,"tube")
        coarse = tube_modes(0.4;output_base=base)
        fine = tube_modes(0.3)
        @test isfile(base*".inp")
        @test read_calculix_modes(coarse.mesh,base*".dat";n_modes=7).shapes == coarse.shapes
        @test length(fine.frequencies_Hz) == 7
        @test all(>(0),fine.frequencies_Hz)
        @test maximum(abs,fine.frequencies_Hz ./ coarse.frequencies_Hz .- 1) < 0.04
        fixed = findall(p -> p[3]<=0.0625,fine.mesh.nodes_mm)
        @test !isempty(fixed) && all(iszero,fine.shapes[:,fixed,:])
        check = ModalCases.compare_tube_shapes(coarse,fine)
        @test check.common > 18_000
        @test minimum(check.first_four) > 0.95
        @test check.mac[5,5] > 0.90
        @test minimum(check.last_pair) > 0.95
    end
end
