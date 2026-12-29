# The mesh and the .dat file must use the same 1-based node and element IDs.
const _CalculixMesh = Union{VoxelMesh,TetraMesh}

"""A single static increment in the mm / N / MPa system.
Displacements are indexed by (axis,node), stresses by (component,point,element)
and von Mises stresses by (point,element). Components are xx,yy,zz,xy,xz,yz.
"""
struct CalculixResult{M<:_CalculixMesh}
    mesh::M
    time::Float64
    displacement_mm::Matrix{Float64}
    stress_MPa::Array{Float64,3}
    von_mises_MPa::Matrix{Float64}
end

"""Von Mises equivalent stress for six Cartesian stress components (xx,yy,zz,xy,xz,yz)."""
function von_mises(stress)
    length(stress) == 6 || throw(DimensionMismatch("expected six stress components"))
    xx,yy,zz,xy,xz,yz = Float64.(stress)
    sqrt(((xx-yy)^2 + (yy-zz)^2 + (zz-xx)^2)/2 + 3*(xy^2+xz^2+yz^2))
end

"""Request nodal U and integration-point S in the .dat file, before *END STEP."""
function export_calculix_output(io::IO)
    println(io,"*NODE PRINT,NSET=NALL\nU\n*EL PRINT,ELSET=SOLID\nS")
end

const _CCX_U = r"^displacements\s+\(vx,vy,vz\)\s+for set NALL and time\s+(\S+)$"i
const _CCX_S = r"^stresses\s+\(elem,\s*integ\.pnt\.,sxx,syy,szz,sxy,sxz,syz\)\s+for set SOLID and time\s+(\S+)$"i
const _CCX_PE = r"^equivalent plastic strain\s+\(elem,\s*integ\.pnt\.,pe\)\s*for set SOLID and time\s+(\S+)$"i

function _ccx_number(x)
    # Fortran drops the exponent letter for three digits, as in 1.234567-100.
    x = replace(x,'D'=>'E','d'=>'e',r"(?<=[\d.])(?=[+-]\d{3}$)"=>"E")
    v = tryparse(Float64,x)
    !isnothing(v) && isfinite(v) || error("invalid CCX value $x")
    v
end

function _ccx_index(x,n)
    i = tryparse(Int,x)
    !isnothing(i) && 1 <= i <= n || error("invalid CCX index $x, expected 1:$n")
    i
end

const _CCX_ME = r"^mechanical strains\s+\(elem,\s*integ\.pnt\.,exx,eyy,ezz,exy,exz,eyz\)\s+for set SOLID and time\s+(\S+)$"i

function _read_ccx_fields(io,nn,ne,nip;step=nothing,peeq=nothing,me=nothing)
    u = fill(NaN,3,nn)
    s = fill(NaN,6,nip,ne)
    section = :none
    time = NaN
    seen = Set{Symbol}()
    # Cyclic decks request one complete U/S/PEEQ block per step. Stop
    # exactly at the last record so the next call starts at its header.
    remaining = nn + (1 + !isnothing(peeq) + !isnothing(me))*ne*nip
    need_step = !isnothing(step)
    need_increment = need_step
    for line in eachline(io)
        text = strip(line)
        isempty(text) && continue
        if need_step
            m = match(r"^S\s+T\s+E\s+P\s+(\d+)$",text)
            !isnothing(m) && parse(Int,m[1]) == step || error("expected CCX step $step")
            need_step = false
            continue
        elseif need_increment
            occursin(r"^INCREMENT\s+[1-9]\d*$",text) || error("missing CCX increment")
            need_increment = false
            continue
        end
        if isletter(first(text))
            if occursin(r"^(S\s+T\s+E\s+P|INCREMENT)\s+\d+$",text)
                isnothing(step) && isempty(seen) || error("expected a single CCX increment")
                continue
            end
            header = match(_CCX_U,text)
            section = :u
            if isnothing(header)
                header = match(_CCX_S,text)
                section = :s
            end
            if isnothing(header) && !isnothing(peeq)
                header = match(_CCX_PE,text)
                section = :peeq
            end
            if isnothing(header) && !isnothing(me)
                header = match(_CCX_ME,text)
                section = :me
            end
            isnothing(header) && error("unexpected CCX header: $text")
            section in seen && error("repeated CCX section $section")
            push!(seen,section)
            t = _ccx_number(only(header.captures))
            isnan(time) || time == t || error("CCX output times do not match")
            time = t
            continue
        end
        fields = split(text)
        if section == :u && length(fields) == 4
            row = view(u,:,_ccx_index(fields[1],nn))
        elseif section in (:s,:me) && length(fields) == 8
            row = view(section == :s ? s : me,:,_ccx_index(fields[2],nip),_ccx_index(fields[1],ne))
        elseif section == :peeq && length(fields) == 3
            row = view(peeq,_ccx_index(fields[2],nip),_ccx_index(fields[1],ne))
        else
            error("invalid CCX record: $text")
        end
        isnan(row[1]) || error("duplicate CCX record: $text")
        for i in eachindex(row)
            row[i] = _ccx_number(fields[end-length(row)+i])
        end
        remaining -= 1
        !isnothing(step) && remaining == 0 && break
    end
    isfinite(time) && all(isfinite,u) && all(isfinite,s) || error("incomplete CCX results")
    (; u,s,time)
end

"""
    read_calculix(mesh, path_or_io) -> CalculixResult

Read a single complete static increment printed by export_calculix_output.
Use the exact original VoxelMesh (C3D8) or TetraMesh (C3D10). The file
contains IDs only, so equal-sized meshes cannot be distinguished.
"""
function read_calculix(mesh::_CalculixMesh, io::IO)
    nip = mesh isa VoxelMesh ? 8 : 4
    ne = length(mesh.elements)
    _ccx_result(mesh,_read_ccx_fields(io,length(mesh.nodes_mm),ne,nip))
end

function _ccx_result(mesh,fields)
    (;u,s,time) = fields
    _,nip,ne = size(s)
    vm = [von_mises(ntuple(k -> s[k,i,e],6)) for i in 1:nip, e in 1:ne]
    all(isfinite,vm) || error("non-finite von Mises stress")
    CalculixResult(mesh,time,u,s,vm)
end
read_calculix(mesh::_CalculixMesh, path::AbstractString) = open(io -> read_calculix(mesh,io),path)

function _export_volume(mesh,filename,temperature_K,result)
    isnothing(temperature_K) || _check_nodal_temperature(mesh,temperature_K)
    mkpath(dirname(abspath(filename)))
    kind = mesh isa VoxelMesh ? VTKCellTypes.VTK_HEXAHEDRON : VTKCellTypes.VTK_QUADRATIC_TETRA
    cells = [MeshCell(kind,c) for c in mesh.elements]
    pts = reshape(reinterpret(Float64,mesh.nodes_mm),3,:)
    base = endswith(filename,".vtu") ? filename[1:end-4] : filename
    vtk_grid(base,pts,cells) do vtk
        isnothing(temperature_K) || (vtk["T_K",VTKPointData()] = temperature_K)
        vtk["element",VTKCellData()] = collect(Int32(1):Int32(length(cells)))
        if mesh isa VoxelMesh
            vtk["component",VTKCellData()] = mesh.component
        else
            vtk["volume_mm3",VTKCellData()] = mesh.volumes_mm3
        end
        isnothing(result) || _write_result_fields(vtk,result)
    end
    (; n_nodes=length(mesh.nodes_mm), n_elements=length(cells))
end

function _write_result_fields(vtk,result::CalculixResult)
    vtk["U_mm",VTKPointData()] = result.displacement_mm
    vtk["von_mises_max_MPa",VTKCellData()] = vec(maximum(result.von_mises_MPa;dims=1))
    vtk["von_mises_mean_MPa",VTKCellData()] = vec(mean(result.von_mises_MPa;dims=1))
end

# Each CCX warning is a *WARNING line followed by indented lines.
_ccx_warnings(log) = join((rstrip(m.match) for m in eachmatch(r"\*WARNING[^\n]*(\n[ \t]+[^\s*][^\n]*)*",log)),"\n")

# Run only decks generated by the caller in an isolated working directory.
# Once the deck is complete, keep the requested files even if CCX or the
# reader fails, since they are needed to diagnose the failure.
function _run_calculix(write_input, read_output; ccx=get(ENV,"CCX","ccx"),
                       save_dat=nothing, save_inp=nothing)
    exe = Sys.which(ccx)
    isnothing(exe) && error("CalculiX not found. Set CCX to the path of the ccx executable.")
    mktempdir() do dir
        inp,dat = joinpath(dir,"case.inp"),joinpath(dir,"case.dat")
        mesh = open(write_input,inp,"w")
        try
            cmd = addenv(Cmd(`$exe -i case`; dir), "OMP_NUM_THREADS"=>"1", "OPENBLAS_NUM_THREADS"=>"1")
            output = IOBuffer()
            proc = run(pipeline(ignorestatus(cmd), stdout=output, stderr=output))
            log = String(take!(output))
            success(proc) && occursin("Job finished", log) && !occursin("*ERROR", log) ||
                error("CCX failed:\n$log")
            occursin("*WARNING",log) && @warn "CCX warnings" details=_ccx_warnings(log)
            read_output(mesh,dat)
        finally
            for (src,dest) in ((dat,save_dat),(inp,save_inp))
                (isnothing(dest) || !isfile(src)) && continue
                mkpath(dirname(abspath(dest)))
                cp(src,dest;force=true)
            end
        end
    end
end

"""Write undeformed volume cells and optional nodal temperatures to ParaView."""
export_vtk(mesh::_CalculixMesh, filename::String; temperature_K=nothing) =
    _export_volume(mesh,filename,temperature_K,nothing)

"""Export nodal displacements, peak and arithmetic mean of integration-point
von Mises stresses per cell. Use Warp By Vector with U_mm in ParaView."""
export_vtk(r::CalculixResult, filename::String; temperature_K=nothing) =
    _export_volume(r.mesh,filename,temperature_K,r)

_node_vector(u,i) = SVector{3,Float64}(@view u[:,i])

# Shared spatial interpolation for static displacements and modal vectors.
function _map_vectors!(v,element,g,mesh::VoxelMesh,u,stress,peaks)
    dx = _mesh_spacing(g)
    isapprox(mesh.spacing_mm,dx;rtol=1e-5) || throw(DimensionMismatch("wrong voxel size"))
    for (e,I) in enumerate(mesh.voxels)
        ids = mesh.elements[e]
        all(a -> 1 <= I[a] <= g.dims[a],1:3) && g[I...] < 0 &&
            norm(mesh.nodes_mm[ids[1]] .+ dx/2 .- _voxel_point(g,I)) < 0.01dx ||
            throw(ArgumentError("voxel mesh does not match grid at $I"))
        v[I...] = sum(i -> _node_vector(u,i),ids)/8
        isnothing(peaks) || (peaks[I...] = maximum(@view stress[:,e]))
        element[I...] = e
    end
    length(mesh.elements)
end

# Bernstein control points enclose the entire quadratic map, including a
# possible extremum between the nodes of a curved edge.
function _tet_box(p,axes_mm,tol)
    lo = hi = p[1]
    for i in 2:4
        lo,hi = min.(lo,p[i]),max.(hi,p[i])
    end
    for (k,(i,j)) in enumerate(_TET_EDGES)
        b = 2p[4+k] - (p[i]+p[j])/2
        lo,hi = min.(lo,b),max.(hi,b)
    end
    ntuple(a -> searchsortedfirst(axes_mm[a],lo[a]-tol):searchsortedlast(axes_mm[a],hi[a]+tol),3)
end

# Invert the C3D10 geometry. A small residual outside the reference
# tetrahedron is not sufficient for membership.
function _tet_coordinates(p,x,guess,tol)
    ξ = guess
    for _ in 1:12
        L = (1-sum(ξ),ξ[1],ξ[2],ξ[3])
        residual = _tet_interpolate(p,L)-x
        if norm(residual) <= tol
            return minimum(L) >= -1e-8 ? L : nothing
        end
        J = _tet_gradient(p,L)
        det(J) > 0 || return nothing
        ξ -= J \ residual
        all(isfinite,ξ) && maximum(abs,ξ) < 10 || return nothing
    end
    nothing
end

function _map_vectors!(v,element,g,mesh::TetraMesh,u,stress,peaks)
    dx = _mesh_spacing(g)
    n = 0
    axes_mm = (g.xs,g.ys,g.zs)
    tol = 1e-9dx
    for (e,ids) in enumerate(mesh.elements)
        p = map(i -> mesh.nodes_mm[i],ids)
        d = map(i -> _node_vector(u,i),ids)
        peak = isnothing(peaks) ? 0.0 : maximum(@view stress[:,e])
        # Linearization at the centre gives a stable starting point even
        # when the four displaced corner nodes form a poor linear tet.
        L0 = (0.25,0.25,0.25,0.25)
        center = _tet_interpolate(p,L0)
        inverse = inv(_tet_gradient(p,L0))
        for index in CartesianIndices(_tet_box(p,axes_mm,tol))
            I = Tuple(index)
            g[I...] < 0 || continue
            x = _voxel_point(g,I)
            guess = inverse*(x-center) .+ 0.25
            L = _tet_coordinates(p,x,guess,tol)
            isnothing(L) && continue
            if element[index] == 0
                n += 1
            elseif isnothing(peaks) || peaks[index] >= peak
                continue
            end
            element[index] = e
            isnothing(peaks) || (peaks[index] = peak)
            v[index] = _tet_interpolate(d,L)
        end
    end
    n
end

"""
    calculix_fields(g::SparseGrid, result::CalculixResult)

Sample displacement at each covered solid voxel centre. Assign the largest
integration-point von Mises stress of its containing element (the larger
peak on a shared face). Return sparse displacement_mm, von_mises_max_MPa
and element fields, n_mapped and n_unmapped. Values outside the mesh or
solid stay NaN with element 0. No extrapolation across curved boundaries.
"""
function calculix_fields(g::SparseGrid, result::CalculixResult)
    peaks = ScalarField(g;bg_value=NaN)
    v,coverage = _sample_vectors(g,result.mesh,result.displacement_mm,result.von_mises_MPa,peaks)
    (; displacement_mm=v, von_mises_max_MPa=peaks, coverage...)
end

function _sample_vectors(g,mesh,u,stress=nothing,peaks=nothing)
    v = VectorField(g;bg_value=(NaN,NaN,NaN))
    element = SparseField{Int32}(g)
    n_mapped = _map_vectors!(v,element,g,mesh,u,stress,peaks)
    n_mapped > 0 || throw(ArgumentError("no solid voxel centre inside the mesh"))
    v, (; element,n_mapped,n_unmapped=_solid_voxel_count(g)-n_mapped)
end
