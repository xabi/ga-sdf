"""One load endpoint. peeq[point,element] is cumulative equivalent plastic
strain (dimensionless), not the signed strain or a fatigue damage fraction."""
struct CalculixPlasticStep{M<:_CalculixMesh}
    mechanics::CalculixResult{M}
    peeq::Matrix{Float64}
end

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

"""
    export_calculix_cycles(mesh, io_or_path; E_MPa, nu, alpha_per_K, reference_K,
                           plastic_curve, fixed, temperatures_K,
                           pressure_MPa=nothing, substeps=10)

Small-strain J2 plasticity with isotropic hardening and constant thermal
expansion. Supply (yield stress in MPa, equivalent plastic strain) pairs,
starting at zero plastic strain. One pair gives perfect plasticity.
Each entry of temperatures_K is a uniform temperature or a nodal vector.
Each endpoint is reached by a static ramp from the previous state. Optional
pressure_MPa(step,face) returns the absolute compressive pressure in MPa.
fixed(p_mm) selects translations as for export_calculix_modal.

All inputs are checked before anything is written. A pressure that loads no
face in any step is an error, while individual steps may be unloaded. Returns
n_steps and, when pressure_MPa is given, the loaded face count, area in mm²
and resultant in N at each endpoint in `loads` (otherwise nothing).
"""
function export_calculix_cycles(mesh::_CalculixMesh,io::IO; E_MPa::Real,nu::Real,
        alpha_per_K::Real,reference_K::Real,plastic_curve,fixed,temperatures_K,
        pressure_MPa=nothing,substeps::Integer=10)
    E,ν,α,T0 = Float64.((E_MPa,nu,alpha_per_K,reference_K))
    isfinite(E) && E > 0 && -1 < ν < 0.5 && isfinite(α) && _valid_kelvin(T0) ||
        throw(ArgumentError("invalid elastic or thermal constants"))
    1 <= substeps <= 10_000 || throw(ArgumentError("substeps must be in 1:10000"))
    curve = Tuple{Float64,Float64}[]
    for pair in plastic_curve
        length(pair) == 2 || throw(ArgumentError("expected (yield_MPa, plastic_strain)"))
        σ,ε = Float64.(pair)
        isfinite(σ) && σ > 0 && isfinite(ε) &&
            (isempty(curve) ? ε == 0 : σ >= last(curve)[1] && ε > last(curve)[2]) ||
            throw(ArgumentError("invalid isotropic hardening curve"))
        push!(curve,(σ,ε))
    end
    isempty(curve) && throw(ArgumentError("missing plastic curve"))
    temperatures_K isa Union{AbstractVector,Tuple} && !isempty(temperatures_K) ||
        throw(ArgumentError("expected a nonempty sequence of load endpoints"))
    supports = _ccx_supports(mesh,fixed)
    length(supports) < 3length(mesh.nodes_mm) || throw(ArgumentError("no free translations"))
    for (i,T) in enumerate(temperatures_K)
        if T isa Real
            _valid_kelvin(T) || throw(ArgumentError("invalid temperature at step $i"))
        else
            _check_nodal_temperature(mesh,T)
        end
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
    println(io,"*MATERIAL,NAME=SOLIDMAT\n*ELASTIC")
    @printf(io,"%.12g, %.12g\n*PLASTIC,HARDENING=ISOTROPIC\n",E,ν)
    for (σ,ε) in curve
        @printf(io,"%.12g, %.12g\n",σ,ε)
    end
    @printf(io,"*EXPANSION,ZERO=%.12g\n%.12g\n",T0,α)
    println(io,"*SOLID SECTION,ELSET=SOLID,MATERIAL=SOLIDMAT")
    @printf(io,"*INITIAL CONDITIONS,TYPE=TEMPERATURE\nNALL, %.12g\n*BOUNDARY\n",T0)
    for (id,k) in supports
        println(io,id,", ",k,", ",k)
    end
    dt = 1.0/substeps
    for (i,T) in enumerate(temperatures_K)
        println(io,"*STEP,INC=100000\n*STATIC")
        @printf(io,"%.12g, 1., 1.e-6, %.12g\n",dt,dt)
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
        println(io,"*EL PRINT,ELSET=SOLID,FREQUENCY=999999\nS,PEEQ\n*END STEP")
    end
    (; n_steps=length(temperatures_K),
       loads=isnothing(pressures) ? nothing : [p.loads for p in pressures])
end

function export_calculix_cycles(mesh::_CalculixMesh,path::AbstractString;kwargs...)
    mkpath(dirname(abspath(path)))
    open(io -> export_calculix_cycles(mesh,io;kwargs...),path,"w")
end

"""Read the complete sequence of unit-duration steps from export_calculix_cycles."""
function read_calculix_cycles(mesh::_CalculixMesh,io::IO;n_steps::Integer)
    n_steps > 0 || throw(ArgumentError("missing steps"))
    nn,ne = length(mesh.nodes_mm),length(mesh.elements)
    nip = mesh isa VoxelMesh ? 8 : 4
    history = CalculixPlasticStep{typeof(mesh)}[]
    for i in 1:n_steps
        peeq = fill(NaN,nip,ne)
        fields = _read_ccx_fields(io,nn,ne,nip;step=i,peeq)
        fields.time == i || error("CCX step $i did not reach its target time")
        all(>=(0),peeq) || error("invalid or incomplete PEEQ in step $i")
        if i > 1
            prev = last(history).peeq
            all(j -> peeq[j] >= prev[j],eachindex(peeq)) || error("decreasing PEEQ in step $i")
        end
        push!(history,CalculixPlasticStep(_ccx_result(mesh,fields),peeq))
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
function solve_calculix_cycles(mesh::_CalculixMesh;temperatures_K,plastic_curve,output_base=nothing,
                               ccx=get(ENV,"CCX","ccx"),kwargs...)
    curve = collect(plastic_curve)
    function deck(io)
        export_calculix_cycles(mesh,io;temperatures_K,plastic_curve=curve,kwargs...)
        mesh
    end
    save(ext) = isnothing(output_base) ? nothing : output_base*ext
    history = _run_calculix(deck,(m,path) -> read_calculix_cycles(m,path;n_steps=length(temperatures_K));
                            ccx,save_inp=save(".inp"),save_dat=save(".dat"))
    _warn_plastic_range(history,curve)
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
