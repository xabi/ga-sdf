using Test
using GaSdf

isdefined(@__MODULE__, :read_3mf_bodies) || include("helpers_3mf.jl")

# Minimal PKZIP central-directory parser to verify .3mf archive structure & entry names in pure Julia
function _parse_zip_entries(path::String)
    bytes = read(path)
    n = length(bytes)
    @assert n >= 22
    # Locate End of Central Directory (PK\x05\x06)
    eocd = 0
    for pos in (n - 21):-1:max(1, n - 1024)
        if bytes[pos] == 0x50 && bytes[pos+1] == 0x4b && bytes[pos+2] == 0x05 && bytes[pos+3] == 0x06
            eocd = pos
            break
        end
    end
    @assert eocd > 0 "Missing ZIP EOCD signature"
    u16(p) = UInt16(bytes[p]) | (UInt16(bytes[p+1]) << 8)
    u32(p) = UInt32(bytes[p]) | (UInt32(bytes[p+1]) << 8) | (UInt32(bytes[p+2]) << 16) | (UInt32(bytes[p+3]) << 24)
    n_entries = Int(u16(eocd + 10))
    cd_offset = Int(u32(eocd + 16)) + 1

    entries = NamedTuple{(:name, :method, :crc, :comp_sz, :uncomp_sz), Tuple{String,Int,UInt32,Int,Int}}[]
    pos = cd_offset
    for _ in 1:n_entries
        @assert u32(pos) == 0x02014b50 "Bad Central Directory signature"
        method    = Int(u16(pos + 10))
        crc       = u32(pos + 16)
        comp_sz   = Int(u32(pos + 20))
        uncomp_sz = Int(u32(pos + 24))
        name_len  = Int(u16(pos + 28))
        extra_len = Int(u16(pos + 30))
        comm_len  = Int(u16(pos + 32))
        loc_off   = Int(u32(pos + 42)) + 1
        @assert u32(loc_off) == 0x04034b50 "Bad Local File Header signature"
        name = String(bytes[(pos + 46):(pos + 46 + name_len - 1)])
        push!(entries, (name = name, method = method, crc = crc,
                        comp_sz = comp_sz, uncomp_sz = uncomp_sz))
        pos += 46 + name_len + extra_len + comm_len
    end
    entries
end

@testset "Native 3MF Export & Mesh Welding" begin
    # Build two small distinct SparseGrid bodies (a sphere + a torus)
    dom = make_grid(Vec3(-16f0, -16f0, -16f0), Vec3(16f0, 16f0, 16f0), 0.8f0)
    g_sph = voxelize_on(p -> sdf_sphere(p - Vec3(-5f0, 0f0, 0f0), 6.0f0), dom; verbose = false)
    g_box = voxelize_on(p -> sdf_box(p - Vec3(6f0, 0f0, 0f0), Vec3(4f0, 4f0, 5f0)), dom; verbose = false)

    # 1. weld_mesh deduplicates block-sparse MC vertices cleanly
    verts_raw, tris_raw = extract_mesh(g_sph)
    verts_w,   tris_w   = weld_mesh(verts_raw, tris_raw)
    @test length(verts_w) < length(verts_raw) * 0.6
    @test length(tris_w) > 0
    @test all(t -> t[1] != t[2] && t[2] != t[3] && t[3] != t[1], tris_w)
    @test all(t -> 1 <= t[1] <= length(verts_w) &&
                   1 <= t[2] <= length(verts_w) &&
                   1 <= t[3] <= length(verts_w), tris_w)

    mktempdir() do dir
        # 2. export_mesh with (:stl, :threemf) writes both & .3mf is significantly smaller than binary .stl
        base = joinpath(dir, "sphere_test")
        export_mesh(g_sph, base; formats = (:stl, :threemf))
        stl_path = base * ".stl"
        mf_path  = base * ".3mf"
        @test isfile(stl_path)
        @test isfile(mf_path)
        @test filesize(mf_path) < filesize(stl_path) * 0.45

        entries = _parse_zip_entries(mf_path)
        @test [e.name for e in entries] == ["[Content_Types].xml", "_rels/.rels", "3D/3dmodel.model"]
        @test entries[3].method == 8   # DEFLATE compressed
        @test entries[3].comp_sz < entries[3].uncomp_sz * 0.25

        # 3. Symbol("3mf") alias also works in export_mesh
        base2 = joinpath(dir, "sphere_alias")
        export_mesh(g_sph, base2; formats = (Symbol("3mf"),))
        @test isfile(base2 * ".3mf")

        # 4. Multi-body colored assembly .3mf (with XML-special characters in names)
        asm_path = joinpath(dir, "multi_body.3mf")
        st = export_3mf([
            ("Rotor & Hub <Cu>", g_sph, "#D4884B"),
            ("Casing \"Inconel\"", g_box, "8ea2b4"),
        ], asm_path; title = "Pump <Test> & Assembly")
        @test isfile(asm_path)
        @test st.n_bodies == 2
        @test st.n_verts > length(verts_w)
        @test st.n_tris > length(tris_w)
        asm_entries = _parse_zip_entries(asm_path)
        @test length(asm_entries) == 3
        @test asm_entries[3].name == "3D/3dmodel.model"

        # 5. Raw (verts, tris) tuple export & validation errors
        raw_path = joinpath(dir, "raw_mesh.3mf")
        st_raw = export_3mf(verts_raw, tris_raw, raw_path; name = "raw_part", color = "#3B82F6")
        @test isfile(raw_path)
        @test st_raw.n_verts == length(verts_w)
        # The archive reads back to the very same coordinates, even 1e-5 mm apart
        rv, rt = only(read_3mf_bodies(raw_path))
        @test [Float32.(v) for v in rv] == Tuple.(verts_w) && length(rt) == length(tris_w)
        near = [GaSdf.Point3f(90, 1, 1), GaSdf.Point3f(90.00001f0, 1, 1), GaSdf.Point3f(1f-5, 2, 1)]
        export_3mf(near, [GaSdf.TriangleFace{Int}(1, 2, 3)], raw_path; weld=false)
        @test [Float32.(v) for v in first(only(read_3mf_bodies(raw_path)))] == Tuple.(near)
        @test_throws ErrorException export_3mf(g_sph, joinpath(dir, "bad.3mf"); unit = "parsecs")
        @test_throws ErrorException export_3mf(g_sph, joinpath(dir, "bad2.3mf"); color = "not-a-color")
    end
end

@testset "weld_mesh closes round-off cracks at a cell border" begin
    # The same corner computed twice, one ulp apart, on either side of a 1e-4 mm cell border.
    x = 90.00005f0
    a = [GaSdf.Point3f(prevfloat(x, 2), 1, 1), GaSdf.Point3f(1, 2, 1), GaSdf.Point3f(1, 1, 2)]
    b = [GaSdf.Point3f(nextfloat(x, 2), 1, 1), GaSdf.Point3f(1, 1, 2), GaSdf.Point3f(1, 2, 1)]
    verts, tris = weld_mesh(vcat(a, b), [GaSdf.TriangleFace{Int}(1, 2, 3), GaSdf.TriangleFace{Int}(4, 5, 6)])
    @test length(verts) == 3 && length(tris) == 2
    # Points a full tolerance apart stay distinct.
    @test length(first(weld_mesh([GaSdf.Point3f(0, 0, 0), GaSdf.Point3f(2f-4, 0, 0)], GaSdf.TriangleFace{Int}[]))) == 2
    # Two neighbour cells do not merge corners more than a tolerance apart, whatever the order.
    far = [GaSdf.Point3f(-0.49f-4, -0.49f-4, -0.49f-4), GaSdf.Point3f(0.74f-4, 0.74f-4, 0.74f-4)]
    @test all(p -> length(first(weld_mesh(p, GaSdf.TriangleFace{Int}[]))) == 2, (far, reverse(far)))
end
