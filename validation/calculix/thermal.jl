include("lame.jl")
include("gmsh_tube.jl")

module TubeHeat
using GaSdf, LinearAlgebra, StaticArrays
using ..TubeMesh, ..GmshTube, ..CalculixSlab
using ..CalculixSlab: E, NU, ALPHA, K, FILM, TREF
using ..LameTube: A, B

radius(p) = hypot(p[1],p[2])
const HOT = 460.0
const SPAN = 1.0 # mm
const R_IN = K/(1e-3A*FILM)
const R_OUT = K/(1e-3B*FILM)
exact(p) = HOT-(HOT-TREF)*(R_IN+log(radius(p)/A))/(R_IN+log(B/A)+R_OUT)

function conduction(g; patch=false)
    laws = [WallLaw(FILM,HOT),WallLaw(FILM,TREF)]
    function law(p,I)
        0 < p[3] < SPAN || return 0
        radius(p) < (A+B)/2 || return 2
        heated = !patch || (p[1] > 0 && p[3] > SPAN/2)
        heated ? 1 : 0
    end
    solve_solid_conduction(g,laws,law;k_W_mK=K,rtol=1e-9,T_tol_K=1e-5)
end

# One pin, one line and one plane remove the six rigid motions only.
function write_deck(io,m,T)
    println(io,"*HEADING\nThermal expansion of an unloaded tube, mm N MPa K")
    export_calculix(m,io)
    println(io,"*MATERIAL,NAME=TEST\n*ELASTIC\n$E, $NU\n*EXPANSION,ZERO=$TREF\n$ALPHA")
    println(io,"*SOLID SECTION,ELSET=SOLID,MATERIAL=TEST")
    println(io,"*INITIAL CONDITIONS,TYPE=TEMPERATURE\nNALL, $TREF\n*BOUNDARY")
    for (j,p) in enumerate((SVector(A,0.,0.),SVector(-A,0.,0.),SVector(0.,A,0.)))
        i = argmin(k -> norm(m.nodes_mm[k]-p),eachindex(m.nodes_mm))
        println(io,i,", ",j,", 3")
    end
    println(io,"*STEP\n*STATIC")
    export_calculix_temperature(m,io,T)
    export_calculix_output(io)
    println(io, "*END STEP")
    m
end

# With zero external load, virtual uniform dilation gives integral tr(σ)=0.
# Check the free volume strain against 3α times mean temperature rise using
# the same four integration points for both integrals.
function expansion(m,T,u)
    volume = dilation = thermal = 0.0
    for ids in m.elements
        p = map(i -> m.nodes_mm[i],ids)
        d = map(i -> SVector{3,Float64}(@view(u[:,i])),ids)
        for L in GmshTube.GAUSS
            J = GaSdf._tet_gradient(p,L)
            w = det(J)/24
            θ = sum(i -> L[i]*(2L[i]-1)*(T[ids[i]]-TREF),1:4)
            for (k,(i,j)) in enumerate(GmshTube.EDGES)
                θ += 4L[i]*L[j]*(T[ids[4+k]]-TREF)
            end
            volume += w
            thermal += w*3ALPHA*θ
            dilation += w*tr(GaSdf._tet_gradient(d,L)/J)
        end
    end
    (; strain=dilation/volume, expected=thermal/volume)
end

rms(v) = norm(v)/sqrt(length(v))

function solve(out,g,m,T,name)
    mkpath(out)
    path = joinpath(out,name)
    open(io -> write_deck(io,m,T),path*".inp","w")
    result = CalculixSlab.run_ccx(;save_dat=path*".dat") do io
        write(io,read(path*".inp"))
        m
    end
    export_vtk(result.mechanics,path*".vtu"; temperature_K=T)
    fields = calculix_fields(g,result.mechanics)
    peak, ip = findmax(result.mechanics.von_mises_MPa)
    ex = expansion(m,T,result.u)
    (; name, min_K=minimum(T), max_K=maximum(T), ex..., max_stress_MPa=maximum(abs,result.s),
       max_U_mm=maximum(norm,eachcol(result.u)), max_vm_MPa=peak, element=ip[2], point=ip[1],
       fields.n_mapped, fields.n_unmapped)
end

function benchmark(out)
    g = TubeMesh.tube_grid(16;layers=8)
    m = tetra_mesh(g;size_mm=0.4,min_wall_mm=0.65)
    ids = GaSdf._tet_surface_nodes(m)
    base = conduction(g)
    T = nodal_temperatures(m,g,base)
    err = T .- exact.(m.nodes_mm)
    measures = (; nodes=length(T), surface=length(ids), rms_K=rms(err),
                 surface_rms_K=rms(err[ids]), max_error_K=maximum(abs,err))
    println(measures)
    radial = solve(out,g,m,T,"radial")
    println(radial)
    hot = conduction(g;patch=true)
    localized = solve(out,g,m,nodal_temperatures(m,g,hot),"patch")
    println(localized)
    (; measures,radial,localized)
end

if abspath(PROGRAM_FILE) == @__FILE__
    benchmark("output/calculix/thermal")
end
end
