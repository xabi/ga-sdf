"""One load endpoint. peeq[point,element] is cumulative equivalent plastic
strain (dimensionless), not the signed strain or a fatigue damage fraction.
Optional mechanical_strain[component,point,element] contains ME in the
same component order as stress_MPa (xx,yy,zz,xy,xz,yz)."""
struct CalculixPlasticStep{M<:_CalculixMesh}
    mechanics::CalculixResult{M}
    peeq::Matrix{Float64}
    mechanical_strain::Union{Nothing,Array{Float64,3}}
end
CalculixPlasticStep(r,peeq) = CalculixPlasticStep(r,peeq,nothing)

# CCX carries loads across steps. A face that leaves the loaded set
# must be explicitly ramped back to zero, including on full unloading.
function _cycle_pressure(mesh,pressure_MPa,i,previous)
    rows = Tuple{Int,Int,Float64}[]
    active = empty(previous)
    area_mm2 = 0.0
    force_N = zero(SVector{3,Float64})
    for face in _exposed_faces(mesh)
        p = Float64(pressure_MPa(i,face))
        isfinite(p) && p >= 0 || throw(ArgumentError("invalid pressure at step $i"))
        key = (face.element,face.side)
        iszero(p) && !(key in previous) && continue
        push!(rows,(key...,p))
        iszero(p) && continue
        push!(active,key)
        area,oriented = _face_area(mesh,face)
        area_mm2 += area
        force_N = force_N .- p .* oriented
    end
    (; rows,active,loads=(;n_faces=length(active),area_mm2,force_N))
end

function _hardening_curve(pairs)
    curve = Tuple{Float64,Float64}[]
    for pair in pairs
        length(pair) == 2 || throw(ArgumentError("expected (yield_MPa, plastic_strain)"))
        σ,ε = Float64.(pair)
        isfinite(σ) && σ > 0 && isfinite(ε) &&
            (isempty(curve) ? ε == 0 : σ >= last(curve)[1] && ε > last(curve)[2]) ||
            throw(ArgumentError("invalid isotropic hardening curve"))
        push!(curve,(σ,ε))
    end
    isempty(curve) && throw(ArgumentError("missing plastic curve"))
    curve
end

# Evaluate each law once per knot. All three CCX cards share the same
# temperatures, and hardening curves share plastic strain abscissae.
function _cycle_material(E_MPa,nu,alpha_per_K,plastic_curve,T0,material_temperatures_K)
    ν = Float64(nu)
    -1 < ν < 0.5 && _valid_kelvin(T0) || throw(ArgumentError("invalid nu or reference_K"))
    tabulated = !isnothing(material_temperatures_K)
    knots = tabulated ? collect(Float64,material_temperatures_K) : [T0]
    if tabulated
        knots isa Vector && length(knots)>=2 && all(_valid_kelvin,knots) &&
            all(>(0),diff(knots)) && first(knots)<=T0<=last(knots) ||
            throw(ArgumentError("need increasing material temperatures covering reference_K"))
    elseif !(E_MPa isa Real && alpha_per_K isa Real) || applicable(plastic_curve,T0)
        throw(ArgumentError("temperature laws require material_temperatures_K"))
    end
    varying = applicable(plastic_curve,T0)
    constant = varying ? nothing : _hardening_curve(plastic_curve)
    rows = map(knots) do T
        E = Float64(E_MPa isa Real ? E_MPa : E_MPa(T))
        α = Float64(alpha_per_K isa Real ? alpha_per_K : alpha_per_K(T))
        isfinite(E) && E>0 && isfinite(α) || throw(ArgumentError("invalid E or alpha at $T K"))
        curve = varying ? _hardening_curve(plastic_curve(T)) : constant
        (;T,E,α,curve)
    end
    strains = last.(first(rows).curve)
    all(row -> last.(row.curve)==strains,rows) ||
        throw(ArgumentError("use the same plastic strain knots at each material temperature"))
    (;ν,T0,rows,tabulated)
end

function _write_cycle_material(io,material)
    (;ν,T0,rows,tabulated) = material
    println(io,"*MATERIAL,NAME=SOLIDMAT\n*ELASTIC")
    for r in rows
        @printf(io,"%.12g, %.12g",r.E,ν)
        tabulated && @printf(io,", %.12g",r.T)
        println(io)
    end
    println(io,"*PLASTIC,HARDENING=ISOTROPIC")
    for r in rows, (σ,ε) in r.curve
        @printf(io,"%.12g, %.12g",σ,ε)
        tabulated && @printf(io,", %.12g",r.T)
        println(io)
    end
    @printf(io,"*EXPANSION,ZERO=%.12g\n",T0)
    for r in rows
        @printf(io,"%.12g",r.α)
        tabulated && @printf(io,", %.12g",r.T)
        println(io)
    end
end

function _check_cycle_range(mesh,T,material)
    material.tabulated || return
    lo,hi = first(material.rows).T,last(material.rows).T
    check(t) = lo <= t <= hi || throw(ArgumentError("temperature $t K outside material table [$lo,$hi]"))
    T isa Real && return check(T)
    foreach(check,T)
    # Unlike C3D8, quadratic shape functions can overshoot the nodal range.
    if mesh isa TetraMesh
        for ids in mesh.elements
            values = map(i -> T[i],ids)
            for i in 1:4
                L = ntuple(j -> i==j ? 0.5854101966249685 : 0.1381966011250105,4)
                t = _tet_interpolate(values,L)
                lo-16eps(hi) <= t <= hi+16eps(hi) || check(t)
            end
        end
    end
end

function _cycle_ties(mesh,supports,groups)
    occupied = Set(supports)
    ties = NTuple{3,Int}[]
    for (axis,ids) in groups
        axis in 1:3 && length(ids) >= 2 || throw(ArgumentError("invalid displacement group"))
        for id in ids
            checkbounds(Bool,mesh.nodes_mm,id) && !((id,axis) in occupied) ||
                throw(ArgumentError("invalid or already constrained node $id, axis $axis"))
            push!(occupied,(id,axis))
            id == first(ids) || push!(ties,(id,axis,first(ids)))
        end
    end
    ties
end

"""
    export_calculix_cycles(mesh, io_or_path; E_MPa, nu, alpha_per_K, reference_K,
                           plastic_curve, fixed, temperatures_K, material_temperatures_K=nothing,
                           pressure_MPa=nothing, substeps=10)

Small-strain J2 plasticity with isotropic hardening. Supply
(yield stress in MPa, equivalent plastic strain) pairs,
starting at zero plastic strain. One pair gives perfect plasticity.
With material_temperatures_K, E_MPa, alpha_per_K and plastic_curve may
independently be functions of T in kelvin. Use the mean expansion coefficient
from reference_K, and identical plastic strain knots at all temperatures.
The table must cover the initial state and every temperature endpoint.
Each entry of temperatures_K is a uniform temperature or a nodal vector.
Each endpoint is reached by a static ramp from the previous state. Optional
pressure_MPa(step,face) returns the absolute compressive pressure in MPa.
fixed(p_mm) selects translations as for export_calculix_modal.
Optional equal_displacements groups (axis,node_ids) tie free translations.
prescribed_mm(step,node_id,axis) specifies the displacement at each fixed
degree of freedom. Set mechanical_strain=true to also request ME.

All inputs are checked before anything is written. A pressure that loads no
face in any step is an error, while individual steps may be unloaded. Returns
n_steps and, when pressure_MPa is given, the loaded face count, area in mm²
and resultant in N at each endpoint in `loads` (otherwise nothing).
"""
function export_calculix_cycles(mesh::_CalculixMesh,io::IO; E_MPa,nu::Real,
        alpha_per_K,reference_K::Real,plastic_curve,material_temperatures_K=nothing,kwargs...)
    material = _cycle_material(E_MPa,nu,alpha_per_K,plastic_curve,Float64(reference_K),material_temperatures_K)
    _cycle_deck(mesh,io,material;kwargs...)
end

function _cycle_deck(mesh,io,material;fixed,temperatures_K,pressure_MPa=nothing,substeps::Integer=10,
                     equal_displacements=(),prescribed_mm=nothing,mechanical_strain::Bool=false)
    T0 = material.T0
    1 <= substeps <= 10_000 || throw(ArgumentError("substeps must be in 1:10000"))
    temperatures_K isa Union{AbstractVector,Tuple} && !isempty(temperatures_K) ||
        throw(ArgumentError("expected a nonempty sequence of load endpoints"))
    supports = _ccx_supports(mesh,fixed)
    ties = _cycle_ties(mesh,supports,equal_displacements)
    length(supports)+length(ties) < 3length(mesh.nodes_mm) || throw(ArgumentError("no free translations"))
    motion = isnothing(prescribed_mm) ? nothing :
        [Float64(prescribed_mm(i,id,k)) for (id,k) in supports,i in eachindex(temperatures_K)]
    isnothing(motion) || all(isfinite,motion) || throw(ArgumentError("invalid prescribed displacement"))
    for (i,T) in enumerate(temperatures_K)
        if T isa Real
            _valid_kelvin(T) || throw(ArgumentError("invalid temperature at step $i"))
        else
            _check_nodal_temperature(mesh,T)
        end
        _check_cycle_range(mesh,T,material)
    end
    pressures = nothing
    if !isnothing(pressure_MPa)
        active = Set{Tuple{Int,Int}}()
        pressures = map(eachindex(temperatures_K)) do i
            step = _cycle_pressure(mesh,pressure_MPa,i,active)
            active = step.active
            step
        end
        all(p -> isempty(p.active),pressures) &&
            throw(ArgumentError("pressure_MPa loads no face in any step"))
    end
    println(io,"*HEADING\nGaSdf quasi-static cycle, mm N MPa K")
    export_calculix(mesh,io)
    _write_cycle_material(io,material)
    println(io,"*SOLID SECTION,ELSET=SOLID,MATERIAL=SOLIDMAT")
    for (id,k,master) in ties
        println(io,"*EQUATION\n2\n$id, $k, 1., $master, $k, -1.")
    end
    @printf(io,"*INITIAL CONDITIONS,TYPE=TEMPERATURE\nNALL, %.12g\n*BOUNDARY\n",T0)
    for (id,k) in supports
        println(io,id,", ",k,", ",k)
    end
    dt = 1.0/substeps
    for (i,T) in enumerate(temperatures_K)
        println(io,"*STEP,INC=100000\n*STATIC")
        @printf(io,"%.12g, 1., 1.e-6, %.12g\n",dt,dt)
        if !isnothing(motion)
            println(io,"*BOUNDARY")
            for (j,(id,k)) in enumerate(supports)
                @printf(io,"%d, %d, %d, %.12g\n",id,k,k,motion[j,i])
            end
        end
        if T isa Real
            @printf(io,"*TEMPERATURE\nNALL, %.12g\n",T)
        else
            export_calculix_temperature(mesh,io,T)
        end
        if !isnothing(pressures) && !isempty(pressures[i].rows)
            println(io,"*DLOAD")
            for (e,side,p) in pressures[i].rows
                @printf(io,"%d, P%d, %.12g\n",e,side,p)
            end
        end
        # The last converged increment is always printed, even after cutbacks.
        println(io,"*NODE PRINT,NSET=NALL,FREQUENCY=999999\nU")
        println(io,"*EL PRINT,ELSET=SOLID,FREQUENCY=999999\nS,PEEQ",mechanical_strain ? ",ME" : "","\n*END STEP")
    end
    (; n_steps=length(temperatures_K),
       loads=isnothing(pressures) ? nothing : [p.loads for p in pressures])
end

function export_calculix_cycles(mesh::_CalculixMesh,path::AbstractString;kwargs...)
    mkpath(dirname(abspath(path)))
    open(io -> export_calculix_cycles(mesh,io;kwargs...),path,"w")
end

"""Read the complete sequence of unit-duration steps from export_calculix_cycles.
Use mechanical_strain=true if the deck includes ME."""
function read_calculix_cycles(mesh::_CalculixMesh,io::IO;n_steps::Integer,mechanical_strain::Bool=false)
    n_steps > 0 || throw(ArgumentError("missing steps"))
    nn,ne = length(mesh.nodes_mm),length(mesh.elements)
    nip = mesh isa VoxelMesh ? 8 : 4
    history = CalculixPlasticStep{typeof(mesh)}[]
    for i in 1:n_steps
        peeq = fill(NaN,nip,ne)
        me = mechanical_strain ? fill(NaN,6,nip,ne) : nothing
        fields = _read_ccx_fields(io,nn,ne,nip;step=i,peeq,me)
        isnothing(me) || all(isfinite,me) || error("incomplete ME in step $i")
        fields.time == i || error("CCX step $i did not reach its target time")
        all(>=(0),peeq) || error("invalid or incomplete PEEQ in step $i")
        if i > 1
            prev = last(history).peeq
            all(j -> peeq[j] >= prev[j],eachindex(peeq)) || error("decreasing PEEQ in step $i")
        end
        push!(history,CalculixPlasticStep(_ccx_result(mesh,fields),peeq,me))
    end
    all(isempty ∘ strip,eachline(io)) || error("unexpected extra CCX records")
    history
end
read_calculix_cycles(mesh::_CalculixMesh,path::AbstractString;kwargs...) =
    open(io -> read_calculix_cycles(mesh,io;kwargs...),path)

# A hardening table says nothing about strains beyond its last point. One
# pair means perfect plasticity, where any plastic strain is expected.
function _warn_plastic_range(history,curve)
    length(curve) > 1 || return
    peak,limit = maximum(maximum(s.peeq) for s in history),last(curve)[2]
    peak > limit && @warn "PEEQ $peak exceeds the last hardening point $limit, stresses rely on extrapolated data"
    nothing
end

"""Run all ramps in one CCX job, preserving plastic history. Save INP and DAT
with output_base if provided, even if the run fails. Warn if PEEQ leaves the
range of a multi-point hardening curve. Returns one CalculixPlasticStep per endpoint."""
function solve_calculix_cycles(mesh::_CalculixMesh;temperatures_K,E_MPa,nu::Real,alpha_per_K,
                               reference_K::Real,plastic_curve,material_temperatures_K=nothing,output_base=nothing,
                               mechanical_strain::Bool=false,ccx=get(ENV,"CCX","ccx"),kwargs...)
    material = _cycle_material(E_MPa,nu,alpha_per_K,plastic_curve,Float64(reference_K),material_temperatures_K)
    function deck(io)
        _cycle_deck(mesh,io,material;temperatures_K,mechanical_strain,kwargs...)
        mesh
    end
    save(ext) = isnothing(output_base) ? nothing : output_base*ext
    history = _run_calculix(deck,(m,path) -> read_calculix_cycles(m,path;n_steps=length(temperatures_K),mechanical_strain);
                            ccx,save_inp=save(".inp"),save_dat=save(".dat"))
    _warn_plastic_range(history,first(material.rows).curve)
    history
end

function _write_result_fields(vtk,r::CalculixPlasticStep)
    _write_result_fields(vtk,r.mechanics)
    vtk["PEEQ_max",VTKCellData()] = vec(maximum(r.peeq;dims=1))
end

"""Write static fields and peak cumulative equivalent plastic strain per cell."""
export_vtk(r::CalculixPlasticStep,path::String;temperature_K=nothing) =
    _export_volume(r.mechanics.mesh,path,temperature_K,r)

"""Sample displacement and peak element PEEQ. At a shared face select
the element with higher PEEQ. Use calculix_fields(g,r.mechanics) for stress."""
function calculix_fields(g::SparseGrid,r::CalculixPlasticStep)
    peaks = ScalarField(g;bg_value=NaN)
    m = r.mechanics
    v,coverage = _sample_vectors(g,m.mesh,m.displacement_mm,r.peeq,peaks)
    (; displacement_mm=v,peeq_max=peaks,coverage...)
end
