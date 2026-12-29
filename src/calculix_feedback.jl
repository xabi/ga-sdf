"""
    solve_calculix_pressure(mesh; E_MPa, nu, fixed, pressure_MPa, check_loads, ...)

Linear static pressure case in mm, N and MPa. Use the same support and face
selectors as for modal analysis and export_calculix_pressure. check_loads
receives the loaded area, resultant and face count before each CCX run.
"""
function solve_calculix_pressure(mesh::_CalculixMesh; E_MPa::Real,nu::Real,fixed,
        pressure_MPa,check_loads,ccx=get(ENV,"CCX","ccx"),output_base=nothing)
    E,ν = Float64(E_MPa),Float64(nu)
    isfinite(E) && E>0 && -1<ν<0.5 || throw(ArgumentError("invalid elastic constants"))
    supports = _ccx_supports(mesh,fixed)
    length(supports) < 3length(mesh.nodes_mm) || throw(ArgumentError("no free translations"))
    function deck(io)
        println(io,"*HEADING\nGaSdf static pressure, mm N MPa")
        export_calculix(mesh,io)
        @printf(io,"*MATERIAL,NAME=SOLIDMAT\n*ELASTIC\n%.12g, %.12g\n",E,ν)
        println(io,"*SOLID SECTION,ELSET=SOLID,MATERIAL=SOLIDMAT\n*BOUNDARY")
        for (i,k) in supports
            println(io,i,", ",k,", ",k)
        end
        println(io,"*STEP\n*STATIC")
        loads = export_calculix_pressure(mesh,io,pressure_MPa)
        check_loads(loads) || throw(ArgumentError("pressure load check failed"))
        export_calculix_output(io)
        println(io,"*END STEP")
        mesh
    end
    save(ext) = isnothing(output_base) ? nothing : output_base*ext
    _run_calculix(deck,read_calculix;ccx,save_inp=save(".inp"),save_dat=save(".dat"))
end

# One layer per region, ranked by the most stressed neighbouring element.
# A region can include many faces of the same rib. Deduplicate inside corners.
function _reinforcement_zones(g,r,zone)
    peaks = Dict{Symbol,Float64}()
    cells = Dict{Symbol,Set{NTuple{3,Int}}}()
    for f in _exposed_faces(r.mesh)
        J = f.neighbor
        all(a -> 1 <= J[a] <= g.dims[a],1:3) || continue
        key = zone(_voxel_point(g,J),f)
        isnothing(key) && continue
        key isa Symbol || throw(ArgumentError("zone must return a Symbol or nothing"))
        push!(get!(Set{NTuple{3,Int}},cells,key),J)
        peaks[key] = max(get(peaks,key,0.),maximum(@view r.von_mises_MPa[:,f.element]))
    end
    names = sort!(collect(keys(cells));by=k -> (-peaks[k],String(k)))
    [(;name,peak_MPa=peaks[name],cells=cells[name]) for name in names]
end

function _reinforced_grid(g,cells,dx)
    candidate = copy(g)
    for J in cells
        candidate[J...] = -dx/2
        # The new voxel touches the next free sample half a pitch away.
        for offset in _HEX_NORMALS
            K = J .+ offset
            all(a -> 1 <= K[a] <= g.dims[a],1:3) || continue
            candidate[K...] = min(candidate[K...],dx/2)
        end
    end
    sparse_redistance!(candidate)
    _solid_voxel_count(candidate) == _solid_voxel_count(g)+length(cells) ||
        error("redistancing changed the voxel occupancy")
    candidate
end

# Preserve the stair-stepped shape exactly when checking mesh sensitivity.
# Resampling the SDF instead would round corners and change the test part.
function _subdivide_voxels(g)
    dx = _mesh_spacing(g)
    axis(a) = range(Float64(first(a))-dx/4;step=dx/2,length=2length(a))
    fine = SparseGrid(2 .* g.dims,axis(g.xs),axis(g.ys),axis(g.zs);bg_value=dx/4)
    for I in _mesh_voxels(g), off in _HEX_OFFSETS
        J = 2 .* I .- off
        fine[J...] = -dx/4
    end
    sparse_redistance!(fine)
end

"""
    reinforce_calculix(g, solve; zone, check_geometry, max_added_mm3,
                       target_ratio=1.0, limit_MPa=Inf, confirm=false, ...)

Add one C3D8 layer to a permitted region and re-solve. `zone(p_mm, face)`
returns the region `Symbol` of a candidate voxel or `nothing` to ignore that
exposed face. Because an inside-corner voxel touches multiple exposed faces,
returning `nothing` on one face does not block adding that voxel through a
neighbouring face; filter on `p_mm` and verify protected regions in
`check_geometry(grid, mesh)`. `check_geometry(grid, mesh)` must recheck the
part's geometric invariants (also called on the subdivided `dx/2` grid when
`confirm=true` and the coarse search reaches feasibility). `solve(grid, mesh)`
returns a `CalculixResult` on that exact mesh (coarse or subdivided `dx/2`)
and must preserve loads and supports. Callbacks must not mutate their inputs.

The objective is peak integration-point von Mises stress. The target is
the smaller of `limit_MPa` and `target_ratio` times the baseline peak.
When `confirm=true` and the coarse search finds a feasible candidate,
confirmation subdivides each brick into eight and re-evaluates baseline and
winner outside `max_evaluations` (if coarse fails, confirmation is skipped
and the original failure status is preserved with `confirmed === nothing`).
"""
function reinforce_calculix(g::SparseGrid,solve;zone,check_geometry,max_added_mm3::Real,
        target_ratio::Real=1.,limit_MPa::Real=Inf,confirm::Bool=false,
        max_evaluations::Int=8,min_improvement_MPa::Real=0.,verbose::Bool=false)
    ratio,limit,budget = Float64.((target_ratio,limit_MPa,max_added_mm3))
    0 < ratio <= 1 && limit > 0 && (ratio < 1 || isfinite(limit)) ||
        throw(ArgumentError("set a positive stress limit or a reduction ratio in (0,1)"))
    isfinite(budget) && budget >= 0 || throw(ArgumentError("invalid material budget"))
    dx = _mesh_spacing(g)
    n0 = _solid_voxel_count(g)
    volume0 = n0*dx^3
    function geometry(grid;factor=1)
        m = voxel_mesh(grid)
        added = (length(m.elements)/factor - n0)*dx^3
        added <= budget + 16eps(volume0+budget) || return (false,"material budget",nothing)
        maximum(m.component)==1 || return (false,"disconnected solid",nothing)
        check_geometry(grid,m) || return (false,"geometry check",nothing)
        (true,"",m)
    end
    function analyse(grid,m,baseline;factor=1)
        r = solve(grid,m)
        r isa CalculixResult && r.mesh === m || throw(ArgumentError("expected results on the new mesh"))
        size(r.von_mises_MPa) == (8,length(m.elements)) &&
            all(v -> isfinite(v) && v >= 0,r.von_mises_MPa) ||
            error("invalid integration-point stresses")
        peak = maximum(r.von_mises_MPa)
        isnothing(baseline[]) && (baseline[] = peak)
        target = min(limit,ratio*baseline[])
        volume = length(m.elements)/factor*dx^3
        metrics = (;peak_MPa=peak,target_MPa=target,volume_mm3=volume,added_mm3=volume-volume0)
        (;constraints=(;stress=peak<=target),objective=peak,metrics,artifact=r)
    end
    function propose(cur,_)
        grid = cur.candidate
        zones = _reinforcement_zones(grid,cur.artifact,zone)
        [DesignMove(String(z.name),_ -> _reinforced_grid(grid,z.cells,dx);kind=:discrete)
         for z in zones]
    end
    baseline = Ref{Union{Nothing,Float64}}(nothing)
    fine_baseline = Ref{Union{Nothing,Float64}}(nothing)
    function verify(grid)
        fine = _subdivide_voxels(grid)
        ok,msg,m = geometry(fine;factor=8)
        ok || !isnothing(fine_baseline[]) || error("invalid refined baseline: $msg")
        ok || return (;geometry_ok=false,feasible=false,reason=msg)
        length(m.elements) == 8*_solid_voxel_count(grid) || error("invalid subdivision")
        a = analyse(fine,m,fine_baseline;factor=8)
        (;geometry_ok=true,feasible=a.constraints.stress,a.objective,a.metrics)
    end
    problem = DesignProblem(;name="CalculiX reinforcement",check_geometry=geometry,
        evaluate=(grid,m) -> analyse(grid,m,baseline),propose,done=(cur,_) -> cur.feasible,
        confirm=verify)
    run_design_loop(problem,copy(g);max_evaluations,max_iterations=max_evaluations,
        min_improvement=min_improvement_MPa,confirm,verbose)
end
