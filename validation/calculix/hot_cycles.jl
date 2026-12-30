include("throat_slice.jl")

module HotCycles
using GaSdf, LinearAlgebra
using ..ThroatSlice: T0, station, slice_mesh, heat, weights, section_forces

# No post-yield copper curve is available. The only hardening datum at
# each temperature is the proof stress. Never replace a missing value by zero.
function material(name;lower=false,elastic=false)
    a = copper_alloy(name)
    lower && name != :cucrzr && throw(ArgumentError("no lower yield data for $name"))
    yield_fn = lower ? a.yield_min_MPa : a.yield_MPa
    knots = sort!(unique([200.:25.:900.; T0; 298.; 373.; 473.; 573.; 673.; 773.; 873.]))
    (; E_MPa=a.E_MPa,nu=a.nu,reference_K=T0,alpha_per_K=a.alpha_mean,
       plastic_curve=T -> [(elastic ? 1e6 : yield_fn(T),0.)],material_temperatures_K=knots)
end

"""Total normal strains imposed at the hot endpoint, relative to T0.
The rib plane moves along x, the channel end plane along z."""
struct PlaneStrains
    x::Float64
    z::Float64
    function PlaneStrains(x,z)
        ex,ez = Float64(x),Float64(z)
        isfinite(ex) && isfinite(ez) || throw(ArgumentError("nonfinite plane strain"))
        new(ex,ez)
    end
end

function throat(a;n=8,nr=7,hot_scale=1.0,z_mm=3.875)
    c = station(a,z_mm)
    mesh = slice_mesh(c;n,nr)
    T = heat(c,mesh;hot_scale)
    nodes = mesh.nodes_mm
    depth = maximum(p -> p[3],nodes)
    end_x = findall(p -> p[1]==c.W,nodes)
    end_z = findall(p -> p[3]==depth,nodes)
    pin = argmin(p -> norm(p .- (c.W,c.H,0.)),nodes)
    # Symmetry and one pin remove all rigid motions. The two opposite
    # planes remain planar but their normal translation is unknown.
    fixed(p) = (p[1]==0,p==pin,p[3]==0)
    held(p) = (p[1]==0 || p[1]==c.W,p==pin,p[3]==0 || p[3]==depth)
    ties = [(1,end_x),(3,end_z)]
    function supports(name,mode)
        mode==:free && return (;fixed,equal_displacements=ties)
        if mode==:held
            cold = copper_alloy(name).alpha_mean(c.s.T_cool_K)*(c.s.T_cool_K-T0)
            mode = PlaneStrains(cold,cold)
        end
        mode isa PlaneStrains || throw(ArgumentError("unknown restraint"))
        target = (mode.x,0.,mode.z)
        motion(i,id,k) = isodd(i) ? target[k]*nodes[id][k] : 0.
        (;fixed=held,prescribed_mm=motion)
    end
    bore(f) = abs(hypot(f.center_mm[1],f.center_mm[2]-c.yc)-c.r)<1e-3
    pressure(i,f) = isodd(i) && bore(f) ? c.p_net_MPa : 0.
    w = weights(mesh)
    function equilibrium(s,i)
        p = isodd(i) ? c.p_net_MPa : 0.
        maximum(abs,section_forces(s.mechanics.stress_MPa,w,c,p))
    end
    beta_deg = GaSdf._aerospike_spike_helix_deg(a,a.spec,c.s.z_mm)
    (;part=:throat,mesh,T,supports,pressure,equilibrium,w,c,beta_deg)
end

# Unwrap the r,z cells of the existing lip calculation into a one-brick
# circumferential slice. The finite-width cut includes the entire LOX torus.
function lip(a;dx=0.25)
    r = solve_cowl_lip_2d(a;dr_mm=0.1,dz_mm=0.1)
    r.Q_balance_rel < 1e-5 || error("lip thermal balance")
    x = dx .* (0.5:1:floor((a.R_cowl_out_mm-a.R_e_mm)/dx)-0.5)
    bottom = GaSdf._aerospike_lip_geom(a,a.spec).z_bot
    y = dx .* (0.5:1:floor((2.5-bottom)/dx)-0.5)
    g = SparseGrid((length(x),length(y),1),x,y,[dx/2])
    ix = [argmin(abs.(r.rs .* 1000 .- (a.R_e_mm+u))) for u in x]
    iy = [argmin(abs.(r.zs .* 1000 .- (bottom+v))) for v in y]
    types = r.cell_type[ix,iy]
    for I in CartesianIndices(types)
        types[I]==0 && (g[I[1],I[2],1] = -dx/2)
    end
    mesh = voxel_mesh(g)
    maximum(mesh.component)==1 || error("disconnected lip")
    nodes = mesh.nodes_mm
    # Reconstruct each node from adjacent metal cells only.
    T = zeros(length(nodes))
    counts = zeros(Int,length(nodes))
    for (e,(i,j,_)) in enumerate(mesh.voxels), id in mesh.elements[e]
        T[id] += r.T_field[ix[i],iy[j]]
        counts[id] += 1
    end
    T ./= counts
    top = maximum(p -> p[2],nodes)
    pin = maximum(p[1] for p in nodes if p[2]==top)
    fixed(p) = (p[1]==pin && p[2]==top,p[2]==top,p[3]==0)
    ties = [(3,findall(p -> p[3]==dx,nodes))]
    function supports(name,mode)
        mode==:free || throw(ArgumentError("only a free circumferential plane is modelled"))
        (;fixed,equal_displacements=ties)
    end
    p_ox = first(a.cooling.ox.profile).p_Pa*1e-6
    function pressure(i,f)
        j,k,l = f.neighbor
        isodd(i) && l==1 && checkbounds(Bool,types,j,k) && types[j,k]==2 ? p_ox : 0.
    end
    # Virtual work in each normal direction for a closed pressurised
    # cavity, with the tangential ends free to move as planes.
    cavity = count(==(2),types)*dx^3
    w = fill(dx^3/8,8,length(mesh.elements))
    function equilibrium(s,i)
        pv = isodd(i) ? cavity*p_ox : 0.
        σ = s.mechanics.stress_MPa
        maximum(abs(sum(σ[k,:,:] .* w) - (k==3 ? 0. : pv)) for k in 1:3)/dx
    end
    (;part=:lip,mesh,T,supports,pressure,equilibrium,w)
end

function history(case,name;mode=:free,lower=false,elastic=false,cycles=3,substeps=10,output_base=nothing)
    temperatures_K = elastic ? [case.T] : repeat(Any[case.T,T0],cycles)
    states = solve_calculix_cycles(case.mesh;material(name;lower,elastic)...,
        case.supports(name,mode)...,temperatures_K,pressure_MPa=case.pressure,
        mechanical_strain=true,substeps,output_base)
    if mode==:free
        residual = maximum(case.equilibrium(s,i) for (i,s) in enumerate(states))
        residual < 0.005 || error("$(case.part) section force residual $residual N")
    end
    states
end

# Compare the same Gauss point at both endpoints before taking any maxima.
function metrics(c,states,i)
    hot,cold = states[2i-1],states[2i]
    delta = i==1 ? cold.peeq : cold.peeq .- states[2i-2].peeq
    change = cold.mechanical_strain .- hot.mechanical_strain
    normal = maximum(abs,@view change[1:3,:,:])
    (;cycle=i,normal_range=normal,peak_peeq=maximum(cold.peeq),
      increment=maximum(delta),mean_increment=sum(delta .* c.w)/sum(c.w))
end

function benchmark(out;cycles=3)
    mkpath(out)
    engine = redirect_stdout(() -> size_aerospike_engine(AerospikeSpec()),devnull)
    open(joinpath(out,"hot_cycles.csv"),"w") do io
        println(io,"part,mode,material,lower,elements,substeps,max_K,cycle,normal_range,peak_peeq,increment,mean_increment")
        for c in (throat(engine),lip(engine))
            ref = only(history(c,:cucrzr;elastic=true,substeps=1))
            println(c.part," elastic MPa ",maximum(ref.mechanics.von_mises_MPa),
                    " residual N ",c.equilibrium(ref,1))
            flush(stdout)
            for mode in (c.part==:lip ? (:free,) : (:free,:held))
                for (name,lower,steps) in ((:cucrzr,false,5),(:cucrzr,false,10),
                                            (:cucrzr,true,5),(:grcop42,false,5))
                    key = join((c.part,mode,name,lower,steps),"_")
                    states = history(c,name;mode,lower,cycles,substeps=steps)
                    for i in 1:cycles
                        row = metrics(c,states,i)
                        println(io,join((c.part,mode,name,lower,length(c.mesh.elements),
                                        steps,maximum(c.T),values(row)...),","))
                    end
                    flush(io)
                    println(key," ",metrics(c,states,cycles))
                    flush(stdout)
                    if steps==10
                        export_vtk(states[end-1],joinpath(out,key*"_hot.vtu");temperature_K=c.T)
                        export_vtk(last(states),joinpath(out,key*"_cold.vtu");temperature_K=fill(T0,length(c.T)))
                    end
                end
            end
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    benchmark("output/calculix/hot_cycles")
end
end
