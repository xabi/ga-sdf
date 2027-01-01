# Bodies of a .3mf as written in the archive: [(vertices as text triples, triangles), …]
function read_3mf_bodies(path::String)
    bytes = read(path)
    u16(p) = Int(bytes[p]) | Int(bytes[p+1]) << 8
    u32(p) = u16(p) | u16(p + 2) << 16
    pos, xml = 1, ""
    while u32(pos) == 0x04034b50
        method, crc, comp, size, len = u16(pos + 8), u32(pos + 14), u32(pos + 18), u32(pos + 22), u16(pos + 26)
        name = String(bytes[pos+30:pos+29+len])
        from = pos + 30 + len + u16(pos + 28)
        if name == "3D/3dmodel.model"
            @assert method == 8
            # zlib header put back; the missing checksum only changes the return code, CRC checked below
            src = vcat(0x78, 0x01, bytes[from:from+comp-1])
            out = Vector{UInt8}(undef, size)
            ccall((:uncompress, GaSdf.Zlib_jll.libz), Cint, (Ptr{UInt8}, Ref{Culong}, Ptr{UInt8}, Culong),
                  out, Ref(Culong(size)), src, length(src))
            @assert GaSdf._zip_crc32(out) == crc
            xml = String(out)
        end
        pos = from + comp
    end
    map(split(xml, "<mesh>")[2:end]) do m
        verts = [parse.(Float64, Tuple(v.captures)) for v in eachmatch(r"<vertex x=\"(\S+)\" y=\"(\S+)\" z=\"(\S+)\"/>", m)]
        tris = [parse.(Int, Tuple(t.captures)) .+ 1 for t in eachmatch(r"<triangle v1=\"(\d+)\" v2=\"(\d+)\" v3=\"(\d+)\"/>", m)]
        (verts, tris)
    end
end

"""Duplicate vertices, flat triangles (exact arithmetic) and edges not shared by two opposite triangles."""
function mesh_defects(verts, tris)
    R = Rational{BigInt}
    flat = count(tris) do (a, b, c)
        u = R.(verts[b]) .- R.(verts[a]); w = R.(verts[c]) .- R.(verts[a])
        u[2] * w[3] == u[3] * w[2] && u[3] * w[1] == u[1] * w[3] && u[1] * w[2] == u[2] * w[1]
    end
    edges = Dict{Tuple{Int,Int},Int}()
    for t in tris, (i, j) in ((1, 2), (2, 3), (3, 1))
        edges[(t[i], t[j])] = get(edges, (t[i], t[j]), 0) + 1
    end
    (; duplicates=length(verts) - length(unique(verts)), flat,
       open=count(((e, n),) -> n != 1 || get(edges, reverse(e), 0) != 1, edges))
end
