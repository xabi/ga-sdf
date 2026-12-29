include("slab.jl")

module CycleCases
using GaSdf, StaticArrays
using ..CalculixSlab: E, NU, ALPHA, TREF, slab_grid, temperatures, H, WIDTH

const material = (; E_MPa=E,nu=NU,alpha_per_K=ALPHA,reference_K=TREF)
const perfect = [(100.,0.)]
const hardening = [(100.,0.),(200.,0.01)]

# Six quadratic tetrahedra about a body diagonal. The same 2×2×4 mm
# bar is also available as a stack of C3D8 elements.
function bar(tetra)
    tetra || return voxel_mesh(slab_grid(2))
    nodes = [SVector(x,y,z) for z in (0.,H) for y in (0.,WIDTH) for x in (0.,WIDTH)]
    ring = (2,4,3,7,5,6,2)
    GaSdf._quadratic_mesh(nodes,[(1,ring[i],ring[i+1],8) for i in 1:6])
end

# Uniaxial thermal stress: the ends cannot move axially. Two symmetry
# planes allow uniform lateral expansion without rigid translations.
function thermal(peak;tetra=false,kwargs...)
    fixed(p) = (p[1]==0,p[2]==0,p[3] in (0,H))
    temperatures_K = repeat([peak,TREF],3)
    solve_calculix_cycles(bar(tetra);material...,fixed,plastic_curve=perfect,
                           temperatures_K,kwargs...)
end

# With one axial support removed the bar unloads to zero stress.
function pressure(;tetra=false,kwargs...)
    fixed(p) = (p[1]==0,p[2]==0,p[3]==0)
    pressure_MPa(i,f) = isodd(i) && f.normal[3] > 0.99 ? 120.0 : 0.0
    solve_calculix_cycles(bar(tetra);material...,fixed,plastic_curve=hardening,
                           temperatures_K=fill(TREF,6),pressure_MPa,kwargs...)
end

# Step 3 nodal temperatures with biaxial confinement as in the elastic
# reference slab. Interpolate between two prescribed thermal states.
function gradient(n;kwargs...)
    (;mesh,T) = temperatures(n,620.)
    fixed(p) = (p[1] in (0,WIDTH),p[2] in (0,WIDTH),p[3]==0)
    pressure_MPa(i,f) = isodd(i) && f.normal[3]==1 ? 6.0 : 0.0
    targets = repeat([T,fill(TREF,length(T))],3)
    steps = solve_calculix_cycles(mesh;material...,fixed,plastic_curve=hardening,
                                  temperatures_K=targets,pressure_MPa,kwargs...)
    (; steps,targets)
end

function benchmark(out)
    mkpath(out)
    base(name) = joinpath(out,name)
    open(base("cycles.csv"),"w") do io
        println(io,"case,step,cycle,peak_vm_MPa,peak_peeq,peak_increment_peeq,top_mean_z_mm")
        function report(name,steps;targets=nothing)
            m = first(steps).mechanics.mesh
            top = findall(p -> p[3]==H,m.nodes_mm)
            prev = zeros(size(first(steps).peeq))
            for (i,s) in enumerate(steps)
                r = s.mechanics
                dz = sum(r.displacement_mm[3,top])/length(top)
                println(io,join((name,i,cld(i,2),maximum(r.von_mises_MPa),maximum(s.peeq),
                                 maximum(s.peeq .- prev),dz),","))
                prev = s.peeq
                if !isnothing(targets)
                    export_vtk(s,base("$(name)_$i.vtu");temperature_K=targets[i])
                end
            end
        end
        for peak in (380.,450.,600.)
            name = "thermal_$(Int(peak))"
            report(name,thermal(peak;output_base=base(name)))
        end
        report("pressure",pressure(;tetra=true,output_base=base("pressure")))
        data = gradient(8;output_base=base("slab"))
        report("slab",data.steps;targets=data.targets)
        println("T at hot endpoint (K): ",extrema(first(data.targets)))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark("output/calculix/cycles")
end
end
