# ============================================================
#  mesh_export.jl — Sparse/dense Marching Cubes + STL/3MF/VTK I/O
# ============================================================

"""
    weld_mesh(verts, tris; tol=1f-4) → (verts_welded, tris_welded)

Deduplicate shared vertices within spatial quantization `tol` (mm) and drop the
triangles that collapse. Merged vertices differ by at most `tol` along each axis;
below that distance, whether two vertices merge can depend on their order. Essential after block-sparse Marching Cubes
to produce a compact, watertight indexed manifold mesh (e.g. for `.3mf` export).
"""
function weld_mesh(verts::AbstractVector, tris::AbstractVector; tol::Real = 1f-4)
    inv_tol = 1.0 / Float64(tol)
    nv = length(verts)
    remap = Vector{Int32}(undef, nv)
    vmap  = Dict{NTuple{3,Int64}, Int32}()
    sizehint!(vmap, max(nv ÷ 2, 16))
    new_verts = Point3f[]
    sizehint!(new_verts, max(nv ÷ 2, 16))

    @inbounds for i in 1:nv
        v = verts[i]
        u   = (Float64(v[1]) * inv_tol, Float64(v[2]) * inv_tol, Float64(v[3]) * inv_tol)
        key = round.(Int64, u)
        idx = get(vmap, key, Int32(0))
        if idx == 0
            # Round-off can put the two copies of a vertex on either side of a cell border
            # and leave a sub-micron crack: near a border, look across it too.
            side = map((x, k) -> abs(x - k) > 0.25 ? (x > k ? 1 : -1) : 0, u, key)
            for dx in (0, side[1]), dy in (0, side[2]), dz in (0, side[3])
                idx == 0 || continue
                j = get(vmap, key .+ (dx, dy, dz), Int32(0))
                j != 0 && all(abs.(Float64.(Tuple(new_verts[j])) .* inv_tol .- u) .<= 1) && (idx = j)
            end
        end
        if idx == 0
            push!(new_verts, Point3f(Float32(v[1]), Float32(v[2]), Float32(v[3])))
            idx = Int32(length(new_verts))
            vmap[key] = idx
        end
        remap[i] = idx
    end

    new_tris = TriangleFace{Int}[]
    sizehint!(new_tris, length(tris))
    @inbounds for t in tris
        a = Int(remap[Int(t[1])])
        b = Int(remap[Int(t[2])])
        c = Int(remap[Int(t[3])])
        (a == b || b == c || c == a) && continue
        push!(new_tris, TriangleFace{Int}(a, b, c))
    end
    (new_verts, new_tris)
end

"""
    extract_mesh(grid::SparseGrid; iso=0f0) → (verts, tris)
    extract_mesh(grid::Array{Float32,3}, xs, ys, zs; iso=0f0) → (verts, tris)

Extract a triangle mesh from a signed distance grid (`< 0` inside) via
Marching Cubes. Returns `(verts::Vector{Point3f}, tris::Vector{TriangleFace{Int}})`.
"""
extract_mesh(grid::SparseGrid; iso::Real=0f0) =
    _isosurface_sparse(grid; iso=Float32(iso))

function extract_mesh(grid::Array{Float32,3}, xs, ys, zs; iso::Real=0f0)
    verts, tris = isosurface(grid, MarchingCubes(iso=Float32(iso)), xs, ys, zs)
    ([Point3f(v...) for v in verts], [TriangleFace{Int}(t...) for t in tris])
end

# Internal dispatch used by export_* helpers
_grid_to_mesh(grid::SparseGrid, xs, ys, zs) = _isosurface_sparse(grid; iso=0f0)
_grid_to_mesh(grid, xs, ys, zs)             = extract_mesh(grid, xs, ys, zs; iso=0f0)

# ── Format writers ────────────────────────────────────────────
# Fast IEEE-754 little-endian binary STL (5× smaller and ~10× faster than ASCII STL)
function _write_stl(verts, tris, filename::String; verbose=true)
    mkpath(dirname(abspath(filename)))
    ntris = length(tris)
    open(filename, "w") do io
        hdr = zeros(UInt8, 80)
        tag = codeunits("GaSdf binary STL")
        hdr[1:length(tag)] .= tag
        write(io, hdr)
        write(io, htol(UInt32(ntris)))
        buf = Vector{Float32}(undef, 12)
        @inbounds for t in tris
            v1 = verts[Int(t[1])]
            v2 = verts[Int(t[2])]
            v3 = verts[Int(t[3])]
            e1x = v2[1] - v1[1]; e1y = v2[2] - v1[2]; e1z = v2[3] - v1[3]
            e2x = v3[1] - v1[1]; e2y = v3[2] - v1[2]; e2z = v3[3] - v1[3]
            nx = e1y * e2z - e1z * e2y
            ny = e1z * e2x - e1x * e2z
            nz = e1x * e2y - e1y * e2x
            nl = sqrt(nx * nx + ny * ny + nz * nz)
            if nl > 1f-12
                invn = 1f0 / nl
                nx *= invn; ny *= invn; nz *= invn
            else
                nx = 0f0; ny = 0f0; nz = 0f0
            end
            buf[1]  = nx;    buf[2]  = ny;    buf[3]  = nz
            buf[4]  = v1[1]; buf[5]  = v1[2]; buf[6]  = v1[3]
            buf[7]  = v2[1]; buf[8]  = v2[2]; buf[9]  = v2[3]
            buf[10] = v3[1]; buf[11] = v3[2]; buf[12] = v3[3]
            write(io, buf)
            write(io, UInt16(0))
        end
    end
    mb = round(filesize(filename) / 1024^2, digits=1)
    verbose && println("STL : $filename  ($(length(verts)) vertices, $(ntris) faces, $(mb) MB binary)")
end

# VTK UnstructuredGrid (.vtu): indexed vertices + zlib compression, ParaView-native.
function _write_vtk(verts, tris, filename::String; fields=(;))
    mkpath(dirname(abspath(filename)))
    npts = length(verts)
    pts  = Matrix{Float32}(undef, 3, npts)
    @inbounds for (i, v) in enumerate(verts)
        pts[1, i] = v[1]; pts[2, i] = v[2]; pts[3, i] = v[3]
    end
    cells = [MeshCell(VTKCellTypes.VTK_TRIANGLE, (Int(t[1]), Int(t[2]), Int(t[3]))) for t in tris]
    base  = endswith(filename, ".vtu") ? filename[1:end-4] : filename
    vtk_grid(base, pts, cells) do vtk
        # WriteVTK infers component counts by dividing by the point count.
        npts == 0 && return
        for (name, field) in pairs(fields)
            values = [sparse_sample(field, Vec3(v)) for v in verts]
            vtk[string(name), VTKPointData()] = field isa VectorField ?
                reshape(reinterpret(Float64, values), 3, npts) : values
        end
    end
    println("VTK : $base.vtu  ($npts vertices, $(length(cells)) faces)")
end

# ── Native ZIP + 3MF writer (3MF Core Spec v1.2.3, zero external deps via stdlib Zlib_jll) ──
function _zip_crc32(data::Vector{UInt8})
    crc = Culong(0)
    n = length(data)
    pos = 1
    GC.@preserve data begin
        base = pointer(data)
        while pos <= n
            chunk = min(n - pos + 1, 1 << 30)
            crc = ccall((:crc32, Zlib_jll.libz), Culong,
                        (Culong, Ptr{UInt8}, Cuint),
                        crc, base + (pos - 1), Cuint(chunk))
            pos += chunk
        end
    end
    UInt32(crc & 0xffffffff)
end

# Raw RFC 1951 DEFLATE stream via libz compress2 (strips 2-byte zlib header & 4-byte Adler32 trailer)
function _zip_raw_deflate(data::Vector{UInt8}; level::Int = 6)
    n = length(data)
    n == 0 && return UInt8[]
    bound = ccall((:compressBound, Zlib_jll.libz), Culong, (Culong,), Culong(n))
    dst = Vector{UInt8}(undef, Int(bound))
    dest_len = Ref{Culong}(bound)
    ret = ccall((:compress2, Zlib_jll.libz), Cint,
                (Ptr{UInt8}, Ref{Culong}, Ptr{UInt8}, Culong, Cint),
                dst, dest_len, data, Culong(n), Cint(clamp(level, 1, 9)))
    ret == 0 || error("3MF DEFLATE compression failed (zlib error $ret)")
    len = Int(dest_len[])
    (len >= 6 && (dst[2] & 0x20) == 0x00) || error("Unexpected zlib header in compress2 output")
    dst[3:(len - 4)]
end

# Standard PKZIP writer supporting DEFLATE (method 8) and STORE (method 0)
function _write_zip(filename::String, entries::Vector{Tuple{String,Vector{UInt8}}}; level::Int = 6)
    mkpath(dirname(abspath(filename)))
    central_records = Vector{Vector{UInt8}}()
    open(filename, "w") do io
        for (name, payload) in entries
            name_bytes = Vector{UInt8}(codeunits(name))
            uncomp_sz  = length(payload)
            uncomp_sz <= Int(typemax(UInt32)) ||
                error("3MF entry '$name' exceeds 4 GiB ZIP32 limit ($uncomp_sz bytes)")
            crc = _zip_crc32(payload)
            if uncomp_sz > 64
                comp = _zip_raw_deflate(payload; level = level)
                if length(comp) < uncomp_sz
                    method = UInt16(8)
                    body   = comp
                else
                    method = UInt16(0)
                    body   = payload
                end
            else
                method = UInt16(0)
                body   = payload
            end
            comp_sz = length(body)
            local_off = UInt32(position(io))

            # Local File Header (30 bytes + filename)
            write(io, htol(UInt32(0x04034b50)))
            write(io, htol(UInt16(20)))              # version needed: 2.0
            write(io, htol(UInt16(0x0800)))          # UTF-8 filename flag
            write(io, htol(method))
            write(io, htol(UInt16(0)))               # mod time
            write(io, htol(UInt16(0)))               # mod date
            write(io, htol(crc))
            write(io, htol(UInt32(comp_sz)))
            write(io, htol(UInt32(uncomp_sz)))
            write(io, htol(UInt16(length(name_bytes))))
            write(io, htol(UInt16(0)))               # extra field length
            write(io, name_bytes)
            write(io, body)

            # Central Directory Header (46 bytes + filename)
            cdr = IOBuffer()
            write(cdr, htol(UInt32(0x02014b50)))
            write(cdr, htol(UInt16(20)))             # version made by
            write(cdr, htol(UInt16(20)))             # version needed
            write(cdr, htol(UInt16(0x0800)))         # UTF-8 flag
            write(cdr, htol(method))
            write(cdr, htol(UInt16(0)))              # mod time
            write(cdr, htol(UInt16(0)))              # mod date
            write(cdr, htol(crc))
            write(cdr, htol(UInt32(comp_sz)))
            write(cdr, htol(UInt32(uncomp_sz)))
            write(cdr, htol(UInt16(length(name_bytes))))
            write(cdr, htol(UInt16(0)))              # extra length
            write(cdr, htol(UInt16(0)))              # comment length
            write(cdr, htol(UInt16(0)))              # disk number start
            write(cdr, htol(UInt16(0)))              # internal attrs
            write(cdr, htol(UInt32(0)))              # external attrs
            write(cdr, htol(local_off))
            write(cdr, name_bytes)
            push!(central_records, take!(cdr))
        end

        cd_offset = UInt32(position(io))
        cd_size   = UInt32(0)
        for rec in central_records
            write(io, rec)
            cd_size += UInt32(length(rec))
        end

        # End of Central Directory Record (22 bytes)
        n_ent = UInt16(length(entries))
        write(io, htol(UInt32(0x06054b50)))
        write(io, htol(UInt16(0)))                   # disk number
        write(io, htol(UInt16(0)))                   # disk with central dir
        write(io, htol(n_ent))
        write(io, htol(n_ent))
        write(io, htol(cd_size))
        write(io, htol(cd_offset))
        write(io, htol(UInt16(0)))                   # comment length
    end
end

function _xml_escape(s::AbstractString)
    s = replace(s, "&" => "&amp;")
    s = replace(s, "<" => "&lt;")
    s = replace(s, ">" => "&gt;")
    s = replace(s, "\"" => "&quot;")
    replace(s, "'" => "&apos;")
end

function _normalize_3mf_color(c::AbstractString)
    s = uppercase(strip(String(c)))
    startswith(s, "#") || (s = "#" * s)
    (length(s) == 7 || length(s) == 9) && all(ch -> ch in "0123456789ABCDEF", s[2:end]) ||
        error("3MF displaycolor must be #RRGGBB or #RRGGBBAA (got '$c')")
    s
end

const _3MF_CONTENT_TYPES = Vector{UInt8}(codeunits(
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n" *
    "<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\">\n" *
    "  <Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/>\n" *
    "  <Default Extension=\"model\" ContentType=\"application/vnd.ms-package.3dmanufacturing-3dmodel+xml\"/>\n" *
    "</Types>\n"
))

const _3MF_RELS = Vector{UInt8}(codeunits(
    "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n" *
    "<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">\n" *
    "  <Relationship Target=\"/3D/3dmodel.model\" Id=\"rel0\" Type=\"http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel\"/>\n" *
    "</Relationships>\n"
))

const _3MF_VALID_UNITS = ("micron", "millimeter", "centimeter", "inch", "foot", "meter")

# Write one or more named (and optionally colored) triangle meshes into a single .3mf archive.
function _write_3mf_bodies(bodies::AbstractVector,
                           filename::String;
                           title::String = "GaSdf Model",
                           unit::String = "millimeter",
                           weld::Bool = true,
                           tol::Real = 1f-4,
                           level::Int = 6)
    unit in _3MF_VALID_UNITS || error("Invalid 3MF unit '$unit' (expected one of $_3MF_VALID_UNITS)")
    isempty(bodies) && error("export_3mf: at least one mesh body is required")

    processed = Tuple{String,Vector{Point3f},Vector{TriangleFace{Int}},Union{String,Nothing}}[]
    tot_v = 0; tot_t = 0
    for (bname, verts, tris, col) in bodies
        v_out, t_out = weld ? weld_mesh(verts, tris; tol = tol) : (verts, tris)
        col_norm = col === nothing ? nothing : _normalize_3mf_color(col)
        push!(processed, (bname, v_out, t_out, col_norm))
        tot_v += length(v_out)
        tot_t += length(t_out)
    end

    # Pre-size XML IOBuffer (~48 bytes per vertex + ~38 bytes per triangle)
    io = IOBuffer(; sizehint = tot_v * 48 + tot_t * 38 + 1024)
    write(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n")
    write(io, "<model unit=\"", unit, "\" xml:lang=\"en-US\" xmlns=\"http://schemas.microsoft.com/3dmanufacturing/core/2015/02\">\n")
    write(io, "  <metadata name=\"Application\">GaSdf.jl</metadata>\n")
    write(io, "  <metadata name=\"Title\">", _xml_escape(title), "</metadata>\n")
    write(io, "  <resources>\n")

    # Optional <basematerials id="1"> block if any body specifies a display color
    has_colors = any(b -> b[4] !== nothing, processed)
    mat_idx = Dict{Int,Int}()
    if has_colors
        write(io, "    <basematerials id=\"1\">\n")
        pidx = 0
        for (bi, (bname, _, _, col)) in enumerate(processed)
            col === nothing && continue
            write(io, "      <base name=\"", _xml_escape(bname), "\" displaycolor=\"", col, "\"/>\n")
            mat_idx[bi] = pidx
            pidx += 1
        end
        write(io, "    </basematerials>\n")
    end

    first_obj_id = has_colors ? 2 : 1
    for (bi, (bname, verts, tris, _)) in enumerate(processed)
        oid = first_obj_id + bi - 1
        if haskey(mat_idx, bi)
            write(io, "    <object id=\"", string(oid), "\" name=\"", _xml_escape(bname),
                  "\" type=\"model\" pid=\"1\" pindex=\"", string(mat_idx[bi]), "\">\n")
        else
            write(io, "    <object id=\"", string(oid), "\" name=\"", _xml_escape(bname), "\" type=\"model\">\n")
        end
        write(io, "      <mesh>\n        <vertices>\n")
        @inbounds for v in verts
            # shortest text that reads back to the same Float32: fixed decimals would merge
            # close vertices and flatten thin triangles
            print(io, "          <vertex x=\"", Float32(v[1]), "\" y=\"", Float32(v[2]),
                  "\" z=\"", Float32(v[3]), "\"/>\n")
        end
        write(io, "        </vertices>\n        <triangles>\n")
        @inbounds for t in tris
            write(io, "          <triangle v1=\"")
            print(io, Int(t[1]) - 1)
            write(io, "\" v2=\"")
            print(io, Int(t[2]) - 1)
            write(io, "\" v3=\"")
            print(io, Int(t[3]) - 1)
            write(io, "\"/>\n")
        end
        write(io, "        </triangles>\n      </mesh>\n    </object>\n")
    end

    write(io, "  </resources>\n  <build>\n")
    for bi in eachindex(processed)
        oid = first_obj_id + bi - 1
        write(io, "    <item objectid=\"", string(oid), "\"/>\n")
    end
    write(io, "  </build>\n</model>\n")

    model_xml = take!(io)
    entries = Tuple{String,Vector{UInt8}}[
        ("[Content_Types].xml", _3MF_CONTENT_TYPES),
        ("_rels/.rels",         _3MF_RELS),
        ("3D/3dmodel.model",    model_xml),
    ]
    _write_zip(filename, entries; level = level)

    mb = round(filesize(filename) / 1024^2, digits = 2)
    nb = length(processed)
    bstr = nb == 1 ? "" : ", $(nb) bodies"
    println("3MF : $filename  ($(tot_v) welded vertices, $(tot_t) faces$(bstr), $(mb) MB)")
    (n_verts = tot_v, n_tris = tot_t, n_bodies = nb, bytes = filesize(filename))
end

_has_3mf_format(formats) = (:threemf in formats) || (Symbol("3mf") in formats) || ("3mf" in formats)

"""
    export_mesh(grid, xs, ys, zs, path_base; formats=(:vtk,))
    export_mesh(grid::SparseGrid, path_base; formats=(:vtk,))

Run Marching Cubes once and write each requested format (`:stl`, `:threemf` / `Symbol("3mf")`, `:vtk`).
`path_base` has no extension; writers append `.stl` / `.3mf` / `.vtu`.
"""
function export_mesh(grid, xs, ys, zs, path_base::String; formats=(:vtk,))
    verts, tris = _grid_to_mesh(grid, xs, ys, zs)
    grid isa SparseGrid &&
        println("  [sparse MC: $(n_active(grid)) blocks]")
    (:stl in formats) && _write_stl(verts, tris, path_base * ".stl")
    (:vtk in formats) && _write_vtk(verts, tris, path_base * ".vtu")
    if _has_3mf_format(formats)
        bname = basename(path_base)
        _write_3mf_bodies([(bname, verts, tris, nothing)], path_base * ".3mf"; title = bname)
    end
    (n_verts = length(verts), n_tris = length(tris))
end

export_mesh(grid::SparseGrid, path_base::String; formats=(:vtk,)) =
    export_mesh(grid, grid.xs, grid.ys, grid.zs, path_base; formats=formats)

"""
    export_3mf(grid::SparseGrid, filename; name=..., color=nothing, title=..., unit="millimeter", weld=true)
    export_3mf(verts, tris, filename; name=..., color=nothing, title=..., unit="millimeter", weld=true)
    export_3mf(bodies::AbstractVector, filename; title="GaSdf Assembly", unit="millimeter", weld=true)

Export a single `SparseGrid`/mesh or a multi-body assembly to native `.3mf`
(3MF Core Spec v1.2.3, ZIP/DEFLATE compressed, exact millimeter units, welded
manifold vertices, and optional `#RRGGBB` material colors).

For multi-body assemblies, pass a vector of `(name, grid_or_mesh)` or
`(name, grid_or_mesh, "#RRGGBB")` tuples, where `grid_or_mesh` is either a
`SparseGrid` or a `(verts, tris)` tuple.
"""
function export_3mf(verts::AbstractVector{Point3f}, tris::AbstractVector{TriangleFace{Int}},
                    filename::String;
                    name::String = first(splitext(basename(filename))),
                    color::Union{String,Nothing} = nothing,
                    title::String = name,
                    unit::String = "millimeter",
                    weld::Bool = true,
                    tol::Real = 1f-4,
                    level::Int = 6)
    _write_3mf_bodies([(name, Vector{Point3f}(verts), Vector{TriangleFace{Int}}(tris), color)],
                      filename; title = title, unit = unit, weld = weld, tol = tol, level = level)
end

function export_3mf(grid::SparseGrid, filename::String;
                    name::String = first(splitext(basename(filename))),
                    color::Union{String,Nothing} = nothing,
                    title::String = name,
                    unit::String = "millimeter",
                    weld::Bool = true,
                    tol::Real = 1f-4,
                    level::Int = 6)
    verts, tris = _isosurface_sparse(grid; iso = 0f0)
    export_3mf(verts, tris, filename; name = name, color = color, title = title,
               unit = unit, weld = weld, tol = tol, level = level)
end

function export_3mf(grid::Array{Float32,3}, xs, ys, zs, filename::String;
                    name::String = first(splitext(basename(filename))),
                    color::Union{String,Nothing} = nothing,
                    title::String = name,
                    unit::String = "millimeter",
                    weld::Bool = true,
                    tol::Real = 1f-4,
                    level::Int = 6)
    verts, tris = extract_mesh(grid, xs, ys, zs; iso = 0f0)
    export_3mf(verts, tris, filename; name = name, color = color, title = title,
               unit = unit, weld = weld, tol = tol, level = level)
end

function export_3mf(bodies::AbstractVector, filename::String;
                    title::String = first(splitext(basename(filename))),
                    unit::String = "millimeter",
                    weld::Bool = true,
                    tol::Real = 1f-4,
                    level::Int = 6)
    parsed = Tuple{String,Vector{Point3f},Vector{TriangleFace{Int}},Union{String,Nothing}}[]
    for item in bodies
        bname, obj, col = if length(item) == 2
            String(item[1]), item[2], nothing
        elseif length(item) == 3
            String(item[1]), item[2], item[3] === nothing ? nothing : String(item[3])
        else
            error("export_3mf: each body tuple must be (name, grid_or_mesh) or (name, grid_or_mesh, color)")
        end
        verts, tris = if obj isa SparseGrid
            _isosurface_sparse(obj; iso = 0f0)
        elseif obj isa Tuple && length(obj) == 2
            Vector{Point3f}(obj[1]), Vector{TriangleFace{Int}}(obj[2])
        else
            error("export_3mf: unsupported body type $(typeof(obj)) for '$bname'")
        end
        push!(parsed, (bname, verts, tris, col))
    end
    _write_3mf_bodies(parsed, filename; title = title, unit = unit, weld = weld, tol = tol, level = level)
end

"""
    export_stl(grid, xs, ys, zs, filename)
    export_stl(grid::SparseGrid, filename)
"""
function export_stl(grid, xs, ys, zs, filename::String)
    verts, tris = _grid_to_mesh(grid, xs, ys, zs)
    _write_stl(verts, tris, filename)
    (n_verts = length(verts), n_tris = length(tris))
end

export_stl(grid::SparseGrid, filename::String) =
    export_stl(grid, grid.xs, grid.ys, grid.zs, filename)

"""
    export_vtk(grid, xs, ys, zs, filename)
    export_vtk(grid::SparseGrid, filename; fields=(;), iso=0f0)

Sample aligned scalar and vector fields at the isosurface vertices as VTK
point data. Interpolation includes the field background at unassigned nodes.
"""
function export_vtk(grid, xs, ys, zs, filename::String)
    verts, tris = _grid_to_mesh(grid, xs, ys, zs)
    _write_vtk(verts, tris, filename)
    (n_verts = length(verts), n_tris = length(tris))
end

function export_vtk(grid::SparseGrid, filename::String; fields::NamedTuple=(;), iso::Real=0f0)
    for field in values(fields)
        _check_field_grid(field, grid)
    end
    verts, tris = extract_mesh(grid; iso)
    _write_vtk(verts, tris, filename; fields)
    (n_verts=length(verts), n_tris=length(tris))
end

"""
    decimate_stl(input_path::String; output=nothing, target_faces=nothing,
                 ratio=nothing, agg=7, tol=1e-4) → String

Decimate a binary `.stl` file via `uv run scripts/decimate.py` (vertex welding +
C++ Garland-Heckbert QEM via `fast-simplification`). Returns the output path.
"""
function decimate_stl(input_path::String;
                      output::Union{String,Nothing} = nothing,
                      target_faces::Union{Int,Nothing} = nothing,
                      ratio::Union{Real,Nothing} = nothing,
                      agg::Int = 7,
                      tol::Real = 1e-4)
    script = normpath(joinpath(@__DIR__, "..", "scripts", "decimate.py"))
    isfile(script) || error("decimate_stl: script not found at $script")
    out_path = if output !== nothing
        output
    else
        root, ext = splitext(input_path)
        "$(root)_decimated$(isempty(ext) ? ".stl" : ext)"
    end
    args = String["uv", "run", script, input_path, "-o", out_path,
                  "--agg", string(agg), "--tol", string(tol)]
    if target_faces !== nothing
        append!(args, ["--faces", string(target_faces)])
    elseif ratio !== nothing
        append!(args, ["--ratio", string(Float64(ratio))])
    end
    run(Cmd(args))
    out_path
end

# ── Sparse marching cubes ─────────────────────────────────────
# Iterate over active blocks (plus any unallocated block whose +x/+y/+z
# neighbor crosses `iso`, preventing boundary cracks after sparse ops).
# For each block we extract a (B+1)³ tile; cell ownership is on the LOW
# corner so cells are never double-processed.
# Peak RAM = O(threads × B³), never O(nx·ny·nz).

function _isosurface_sparse(g::SparseGrid; iso::Float32 = 0f0)
    B = g.block_size
    nx, ny, nz = g.dims
    keys_vec = _surface_candidate_blocks(g, iso)
    isempty(keys_vec) && return (Point3f[], TriangleFace{Int}[])

    nthreads = Threads.maxthreadid()
    tl_verts = [Point3f[] for _ in 1:nthreads]
    tl_tris  = [TriangleFace{Int}[] for _ in 1:nthreads]

    Threads.@threads :static for idx in eachindex(keys_vec)
        tid = Threads.threadid()
        bi, bj, bk = keys_vec[idx]
        i0 = bi * B + 1
        j0 = bj * B + 1
        k0 = bk * B + 1
        i1 = min(i0 + B, nx)
        j1 = min(j0 + B, ny)
        k1 = min(k0 + B, nz)
        (i1 < i0 + 1 || j1 < j0 + 1 || k1 < k0 + 1) && continue

        ni = i1 - i0 + 1
        nj = j1 - j0 + 1
        nk = k1 - k0 + 1
        tile = Array{Float32, 3}(undef, ni, nj, nk)
        all_pos = true; all_neg = true
        @inbounds for kk in 1:nk, jj in 1:nj, ii in 1:ni
            v = g[i0 + ii - 1, j0 + jj - 1, k0 + kk - 1]
            tile[ii, jj, kk] = v
            v > iso || (all_pos = false)
            v < iso || (all_neg = false)
        end
        (all_pos || all_neg) && continue

        xs_slice = @view g.xs[i0:i1]
        ys_slice = @view g.ys[j0:j1]
        zs_slice = @view g.zs[k0:k1]
        verts, tris = isosurface(tile, MarchingCubes(iso=iso), xs_slice, ys_slice, zs_slice)
        offset_v = length(tl_verts[tid])
        for v in verts
            push!(tl_verts[tid], Point3f(v[1], v[2], v[3]))
        end
        for t in tris
            push!(tl_tris[tid], TriangleFace{Int}(t[1] + offset_v, t[2] + offset_v, t[3] + offset_v))
        end
    end

    total_v = sum(length, tl_verts)
    total_t = sum(length, tl_tris)
    all_verts = Vector{Point3f}(undef, total_v)
    all_tris  = Vector{TriangleFace{Int}}(undef, total_t)
    vo = 0; to = 0
    for tid in 1:nthreads
        nv = length(tl_verts[tid])
        nt = length(tl_tris[tid])
        @inbounds copyto!(all_verts, vo + 1, tl_verts[tid], 1, nv)
        @inbounds for i in 1:nt
            t = tl_tris[tid][i]
            all_tris[to + i] = TriangleFace{Int}(t[1] + vo, t[2] + vo, t[3] + vo)
        end
        vo += nv; to += nt
    end
    all_verts, all_tris
end
