"""Real, supported natural modes. shapes[axis,node,mode] has unit peak
nodal norm in each mode. effective_mass_kg[axis,mode] is translational."""
struct CalculixModes{M<:_CalculixMesh}
    mesh::M
    frequencies_Hz::Vector{Float64}
    shapes::Array{Float64,3}
    effective_mass_kg::Matrix{Float64}
end

# Test the constraints against the six rigid motions of each component.
# Work relative to one point of that component to avoid origin dependence.
function _ccx_supports(mesh,fixed)
    nn = length(mesh.nodes_mm)
    comp = ones(Int32,nn)
    if mesh isa VoxelMesh
        for (e,ids) in enumerate(mesh.elements), id in ids
            comp[id] = mesh.component[e]
        end
    end
    gram = zeros(6,6,maximum(comp))
    ref = zeros(Int,size(gram,3))
    supports = Tuple{Int,Int}[]
    for (i,p) in enumerate(mesh.nodes_mm)
        mask = fixed(p)
        mask isa Bool && (mask = (mask,mask,mask))
        mask isa NTuple{3,Bool} || throw(ArgumentError("fixed(p) must return Bool or a 3-tuple of Bool"))
        c = comp[i]
        ref[c] == 0 && (ref[c] = i)
        offset = p - mesh.nodes_mm[ref[c]]
        for k in 1:3
            mask[k] || continue
            push!(supports,(i,k))
            axis = SVector(ntuple(j -> Float64(j == k),3))
            row = SVector(axis...,cross(offset,axis)...)
            @views gram[:,:,c] .+= row*row'
        end
    end
    for c in axes(gram,3)
        G = gram[:,:,c]
        scale = sqrt.(diag(G))
        all(>(0),scale) && rank(G ./ (scale*scale')) == 6 ||
            throw(ArgumentError("component $c still has unconstrained rigid motion"))
    end
    supports
end

"""
    export_calculix_modal(mesh, io_or_path; E_MPa, nu, density_kg_m3, fixed, n_modes=6)

Write a linear, isotropic, unprestressed frequency analysis in mm, N and s.
fixed(p_mm) returns true to clamp a node, false to leave it free, or three
booleans selecting constrained translations. Restrain every component.
"""
function export_calculix_modal(mesh::_CalculixMesh, io::IO; E_MPa::Real, nu::Real,
                               density_kg_m3::Real, fixed, n_modes::Integer=6)
    E,ν,ρ = Float64(E_MPa),Float64(nu),Float64(density_kg_m3)*1e-12 # tonne/mm³
    isfinite(E) && E > 0 && -1 < ν < 0.5 && isfinite(ρ) && ρ > 0 ||
        throw(ArgumentError("invalid elastic constants or density"))
    supports = _ccx_supports(mesh,fixed)
    free = 3length(mesh.nodes_mm)-length(supports)
    0 < n_modes < free || throw(ArgumentError("need 0 < n_modes < $free free DOFs"))
    println(io,"*HEADING\nGaSdf natural modes, mm N s")
    export_calculix(mesh,io)
    println(io,"*MATERIAL,NAME=SOLIDMAT\n*ELASTIC")
    @printf(io,"%.12g, %.12g\n*DENSITY\n%.12g\n",E,ν,ρ)
    println(io,"*SOLID SECTION,ELSET=SOLID,MATERIAL=SOLIDMAT\n*BOUNDARY")
    for (id,k) in supports
        println(io,id,", ",k,", ",k)
    end
    println(io,"*STEP\n*FREQUENCY\n",Int(n_modes),"\n*NODE PRINT,NSET=NALL\nU\n*END STEP")
    (; n_modes, free_dofs=free)
end

function export_calculix_modal(mesh::_CalculixMesh,path::AbstractString;kwargs...)
    mkpath(dirname(abspath(path)))
    open(io -> export_calculix_modal(mesh,io;kwargs...),path,"w")
end

# CCX 2.23 prints an eigenvalue, two real frequency columns (rad/s, Hz)
# and an imaginary component, followed by separate numbered U blocks.
function _modal_frequency(row,i)
    length(row)==5 && tryparse(Int,row[1]) == i || error("invalid eigenvalue row $i")
    λ,ω,f,imaginary = _ccx_number.(row[2:end])
    λ > 0 && ω > 0 && f > 0 && imaginary == 0 ||
        error("mode $i is not positive and real, check supports and material")
    isapprox(ω^2,λ;rtol=3e-6) && isapprox(ω,2π*f;rtol=2e-6) ||
        error("inconsistent angular and cyclic frequencies in mode $i")
    f
end

"""
    read_calculix_modes(mesh, io_or_path; n_modes=nothing)

Read one real *FREQUENCY step with displacements for NALL. Require complete
mode and node IDs. Specify n_modes to check the requested count as well.
"""
function read_calculix_modes(mesh::_CalculixMesh,io::IO; n_modes=nothing)
    nn = length(mesh.nodes_mm)
    freq = Float64[]
    masses = SVector{3,Float64}[]
    shapes = Array{Float64}(undef,3,nn,0)
    state = :start
    mode = 0
    for line in eachline(io)
        text = strip(line)
        isempty(text) && continue
        if state == :nodes && isdigit(first(text))
            row = split(text)
            length(row)==4 || error("invalid modal displacement: $text")
            id = _ccx_index(row[1],nn)
            isnan(shapes[1,id,mode]) || error("duplicate node $id in mode $mode")
            for k in 1:3
                shapes[k,id,mode] = _ccx_number(row[k+1])
            end
            continue
        end
        label = replace(text,r"\s+"=>"")
        if label == "EIGENVALUEOUTPUT"
            state == :start || error("expected a single frequency step")
            state = :header
        elseif state == :header && occursin("CYCLES/TIME",label)
            state = :frequencies
        elseif state == :frequencies
            if label == "PARTICIPATIONFACTORS"
                !isempty(freq) && issorted(freq) || error("empty or unordered spectrum")
                isnothing(n_modes) || length(freq)==n_modes || error("wrong mode count")
                shapes = fill(NaN,3,nn,length(freq))
                state = :participation
            else
                push!(freq,_modal_frequency(split(text),length(freq)+1))
            end
        elseif state == :participation && label == "EFFECTIVEMODALMASS"
            state = :mass_header
        elseif state == :mass_header && startswith(label,"MODENO.X-COMPONENTY-COMPONENTZ-COMPONENT")
            state = :mass
        elseif state == :mass
            if startswith(label,"TOTAL")
                length(masses)==length(freq) || error("missing modal mass")
                state = :summary
            else
                row = split(text)
                length(row)==7 && tryparse(Int,row[1])==length(masses)+1 || error("invalid modal mass row")
                m = 1000*SVector{3,Float64}(_ccx_number.(row[2:4]))
                all(>=(0),m) || error("negative modal mass")
                push!(masses,m)
            end
        elseif startswith(label,"EIGENVALUENUMBER")
            state in (:summary,:nodes) || error("unexpected mode header")
            mode += 1
            mode <= length(freq) && label == "EIGENVALUENUMBER$mode" || error("invalid mode ID")
            state = :displacement
        elseif state == :displacement && occursin(_CCX_U,text)
            state = :nodes
        elseif state in (:displacement,:nodes) || startswith(label,"displacements")
            error("unexpected record in mode $mode: $text")
        end
    end
    state == :nodes && mode == length(freq) && all(isfinite,shapes) ||
        error("incomplete CCX modal results")
    for i in eachindex(freq)
        shape = @view shapes[:,:,i]
        peak = maximum(norm,eachcol(shape))
        isfinite(peak) && peak > 0 || error("invalid shape in mode $i")
        shape ./= peak
    end
    CalculixModes(mesh,freq,shapes,stack(masses))
end
read_calculix_modes(mesh::_CalculixMesh,path::AbstractString;kwargs...) =
    open(io -> read_calculix_modes(mesh,io;kwargs...),path)

"""Run CCX in a temporary directory. Optionally keep the .inp and .dat
files under output_base. See export_calculix_modal for material and supports."""
function solve_calculix_modes(mesh::_CalculixMesh; n_modes::Integer=6,
                              ccx=get(ENV,"CCX","ccx"),output_base=nothing,kwargs...)
    save(ext) = isnothing(output_base) ? nothing : output_base*ext
    function deck(io)
        export_calculix_modal(mesh,io;n_modes,kwargs...)
        mesh
    end
    _run_calculix(deck,(m,path) -> read_calculix_modes(m,path;n_modes);
                  ccx,save_inp=save(".inp"),save_dat=save(".dat"))
end

function _write_result_fields(vtk,r::CalculixModes)
    vtk["frequency_Hz",VTKFieldData()] = r.frequencies_Hz
    vtk["effective_mass_kg",VTKFieldData()] = ntuple(i -> r.effective_mass_kg[i,:],3)
    for i in eachindex(r.frequencies_Hz)
        vtk["mode_$i",VTKPointData()] = @view r.shapes[:,:,i]
    end
end

"""Write normalized mode shapes as point vectors and frequencies as field data."""
export_vtk(r::CalculixModes,filename::String) = _export_volume(r.mesh,filename,nothing,r)

"""Sample a dimensionless mode shape on covered solid voxel centres."""
function calculix_fields(g::SparseGrid,r::CalculixModes; mode::Integer)
    checkbounds(r.frequencies_Hz,mode)
    shape,coverage = _sample_vectors(g,r.mesh,@view(r.shapes[:,:,mode]))
    (; shape, frequency_Hz=r.frequencies_Hz[mode], coverage...)
end
