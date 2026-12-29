include(joinpath(@__DIR__,"..","..","examples","demo_voxel_mesh.jl"))

module ModalCases
using GaSdf, LinearAlgebra
using ..TubeMesh

const E = 100_000.0  # MPa
const RHO = 7800.0   # kg/m³
const L = 40.0       # mm
const WIDTH = 2.0    # mm
const C = sqrt(E*1e6/RHO)
const BETA = 1.875104068711961
axial_Hz(i) = (2i-1)*C/(4L*1e-3)
bending_Hz() = BETA^2*C*(WIDTH*1e-3)/(sqrt(12)*2π*(L*1e-3)^2)

function bar(n)
    dx = WIDTH/n
    xy = dx .* (0.5:1:n-0.5)
    z = dx .* (0.5:1:L/dx-0.5)
    voxel_mesh(SparseGrid((length(xy),length(xy),length(z)),xy,xy,z;bg_value=-1))
end

function beam_modes(n; axial=false,density=RHO,output_base=nothing)
    fixed(p) = axial ? (true,true,p[3]==0) : p[3]==0
    solve_calculix_modes(bar(n); E_MPa=E,nu=axial ? 0.0 : 0.25,
                         density_kg_m3=density,fixed,n_modes=4,output_base)
end

function axial_mac(r,i)
    # Sign and amplitude of an eigenvector are arbitrary.
    exact = [sinpi((2i-1)*p[3]/(2L)) for p in r.mesh.nodes_mm]
    shape = @view r.shapes[3,:,i]
    dot(exact,shape)^2 / (dot(exact,exact)*dot(shape,shape))
end

function tube_modes(h;output_base=nothing)
    g = TubeMesh.tube_grid(16;layers=8)
    m = tetra_mesh(g;size_mm=h,min_wall_mm=0.65)
    solve_calculix_modes(m;E_MPa=E,nu=0.25,density_kg_m3=RHO,
        fixed=p -> p[3] <= 0.0625,n_modes=7,output_base)
end

function report(io,out,name,r)
    export_vtk(r,joinpath(out,name*".vtu"))
    for (i,f) in enumerate(r.frequencies_Hz)
        println(io,join((name,length(r.mesh.elements),i,f,r.effective_mass_kg[:,i]...),","))
    end
    println(name,"  Hz  ",r.frequencies_Hz)
    flush(stdout)
end

# Use identical physical points on both meshes, including all three
# components. Orthonormal bases remove the arbitrary choice of axes
# inside a cluster of nearly repeated eigenvalues.
function compare_tube_shapes(coarse,fine)
    g = TubeMesh.tube_grid(16;layers=8)
    sample(r) = [calculix_fields(g,r;mode=i).shape for i in 1:7]
    u,v = sample(coarse),sample(fine)
    ids = [I for I in CartesianIndices(axes(g)) if isfinite(u[1][I][1]) && isfinite(v[1][I][1])]
    isempty(ids) && error("no common solid voxel centres")
    function columns(fields)
        A = Matrix{Float64}(undef,3length(ids),7)
        for k in 1:7
            for (j,I) in enumerate(ids)
                A[3j-2:3j,k] .= fields[k][I]
            end
            normalize!(@view A[:,k])
        end
        A
    end
    U,V = columns(u),columns(v)
    basis(A,group) = Matrix(qr(A[:,group]).Q)
    cosines(group) = svdvals(basis(U,group)'*basis(V,group))
    (; common=length(ids), mac=abs2.(U'*V), first_four=cosines(1:4), last_pair=cosines(6:7))
end

function benchmark(out)
    mkpath(out)
    path = joinpath(out,"frequencies.csv")
    open(path,"w") do stream
        println(stream,"case,elements,mode,frequency_Hz,effective_x_kg,effective_y_kg,effective_z_kg")
        for n in (2,4), axial in (true,false)
            name = string(axial ? "axial_" : "bending_",n)
            r = beam_modes(n;axial,output_base=joinpath(out,name))
            report(stream,out,name,r)
            if axial
                @show [axial_mac(r,k) for k in 1:4]
            else
                @show sum(r.effective_mass_kg[1:2,1:2];dims=2)
            end
        end
        tubes = map(((0.4,"tube_coarse"),(0.3,"tube_fine"))) do (h,name)
            r = tube_modes(h;output_base=joinpath(out,name))
            report(stream,out,name,r)
            r
        end
        check = compare_tube_shapes(tubes...)
        println("Common sample points: ",check.common,", modes 1-4: ",check.first_four,", modes 6-7: ",check.last_pair)
        open(joinpath(out,"tube_mac.csv"),"w") do io
            println(io,"coarse_mode,fine_1,fine_2,fine_3,fine_4,fine_5,fine_6,fine_7")
            for k in 1:7
                println(io,k,",",join(check.mac[k,:],","))
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    println("Axial reference (Hz) ",axial_Hz.(1:4))
    println("First bending pair (Hz) ",bending_Hz())
    benchmark("output/calculix/modal")
end
end
