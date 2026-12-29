module Reinforcement
using GaSdf

# Compression coupon with two shoulders. Symmetry planes x=0 and y=0.
function coupon(;a=1.5,b=2.25)
    dx = 0.25
    axis(w) = dx .* (-0.5:1:w/dx+0.5)
    x,y,z = axis(3),axis(0.5),axis(20)
    g = SparseGrid(length.((x,y,z)),x,y,z)
    for (i,u) in enumerate(x),(j,v) in enumerate(y),(k,w) in enumerate(z)
        width = 3<w<8 ? a : 12<w<17 ? b : 3.0
        g[i,j,k] = max(-u,u-width,-v,v-0.5,-w,w-20)
    end
    sparse_redistance!(g)
end

function zone(p,f)
    f.normal[1]==1 && p[1]<3 || return nothing
    3<p[3]<8 && return :A
    12<p[3]<17 && return :B
    nothing
end

function intact(g,m)
    # Check the protected core, both end pads and envelope on every mesh.
    for I in CartesianIndices(axes(g))
        x,y,z = g.xs[I[1]],g.ys[I[2]],g.zs[I[3]]
        if !(0<x<3 && 0<y<0.5 && 0<z<20)
            g[Tuple(I)...] < 0 && return false
        elseif x < (3<z<8 ? 1.5 : 12<z<17 ? 2.25 : 3.0)
            g[Tuple(I)...] < 0 || return false
        end
    end
    true
end

function solve(g,m;output_base=nothing)
    fixed(p) = (p[1]==0,p[2]==0,p[3]==0)
    pressure_MPa(f) = f.center_mm[3]==20 && f.normal[3]==1 ? 10. : 0.
    check_loads(l) = l.area_mm2 ≈ 1.5 && l.force_N ≈ [0,0,-15]
    solve_calculix_pressure(m;E_MPa=1e5,nu=0.25,fixed,pressure_MPa,check_loads,output_base)
end

function improve(g;kwargs...)
    reinforce_calculix(g,solve;zone,check_geometry=intact,max_added_mm3=1.25,
                       target_ratio=0.8,max_evaluations=4,confirm=true,kwargs...)
end

function benchmark(out)
    mkpath(out)
    g = coupon()
    r = improve(g;verbose=true)
    r.feasible && r.confirmed === true || error("unconfirmed reinforcement")
    control = coupon(;b=2.75)
    sparse_volume_mm3(control) == r.best.metrics.volume_mm3 || error("unequal volumes")
    open(joinpath(out,"comparison.csv"),"w") do io
        println(io,"case,dx_mm,elements,volume_mm3,peak_vm_MPa")
        function record(name,grid,s)
            export_vtk(s,joinpath(out,name*".vtu"))
            m = s.mesh
            println(io,join((name,m.spacing_mm,length(m.elements),sparse_volume_mm3(grid),
                            maximum(s.von_mises_MPa)),","))
        end
        record("initial",g,r.initial.artifact)
        for h in r.history
            h.accepted && record("step_$(h.iteration)_$(h.label)",h.eval.candidate,h.eval.artifact)
        end
        record("control",control,solve(control,voxel_mesh(control)))
        for (name,c) in (("initial",r.confirmation.initial),("reinforced",r.confirmation.best))
            println(io,join((name*"_fine",0.125,round(Int,c.metrics.volume_mm3/0.125^3),
                             c.metrics.volume_mm3,c.metrics.peak_MPa),","))
        end
        fine = GaSdf._subdivide_voxels(control)
        record("control_fine",fine,solve(fine,voxel_mesh(fine)))
    end
    r
end

if abspath(PROGRAM_FILE)==@__FILE__
    benchmark("output/calculix/feedback")
end
end
