@testset "Aerospike throat print coupon" begin
    a = size_aerospike_engine(AerospikeSpec(); verbose=false)
    b = size_aerospike_engine(AerospikeSpec(spike_profile=:wall_1mm); verbose=false)
    ca, cb = throat_coupon(a; dx_mm=0.25), throat_coupon(b; dx_mm=0.25, marks=2)
    va, vb = verify_throat_coupon(ca), verify_throat_coupon(cb)
    for v in (va, vb)
        @test v.ok
        @test v.n_solid == 1 && v.trapped == 0 && v.pierced == 0
        @test v.passes >= 1
        @test v.wall_min_mm ≈ 1.0 atol = 0.03
    end
    # Bore drawn at each station, and the narrower channels of the option.
    @test all(s -> abs(s.bore_mm - 2GaSdf._aerospike_spike_ch_r(a, a.spec, s.z_mm)) < 0.06, va.stations)
    @test va.bore_min_mm ≈ 1.30 atol = 0.04
    @test vb.bore_min_mm ≈ 1.08 atol = 0.04
    @test vb.rib_min_mm < 0.85 < 1.25 < va.rib_min_mm

    # The checks must see a plugged channel and a pierced skin.
    s = va.stations[argmin([abs(s.θ_deg) + abs(s.z_mm - 5) for s in va.stations])]
    i = argmin(abs.(ca.path.z .- s.z_mm))
    q = GaSdf._coupon_point(ca.path, a.spec.n_channels, s.channel, i)
    edited(op!, r0, r1, p1) = (l = Lattice(); add_beam!(l, q, p1, r0, r1);
                               g = copy(ca.grid); t = empty_like(g; bg_value=g.bg_value);
                               rasterize_lattice!(t, l); op!(g, t); verify_throat_coupon((; ca..., grid=g)))
    @test edited(sparse_union!, 1.2, 1.2, q + Vec3(0f0, 0.1f0, 0f0)).blocked > 0
    @test edited(sparse_subtract!, 0.5, 0.5, q + Vec3(4f0, 0f0, 0f0)).pierced > 0

    # Files: closed meshes standing on the plate, in the engine build direction (-Z up).
    dir = mktempdir()
    files = export_throat_coupon(["a" => ca, "b" => cb], dir)
    @test basename.(files) == ["a.stl", "b.stl", "throat_coupons.3mf"] && all(isfile, files)
    verts, tris = GaSdf._coupon_on_plate(ca)
    zs = [v[3] for v in verts]
    @test minimum(zs) ≈ 0 atol = 0.02
    @test maximum(zs) ≈ 26 atol = 0.02
    edges = Dict{Tuple{Int,Int},Int}()
    for t in tris, (i, j) in ((1, 2), (2, 3), (3, 1))
        e = minmax(Int(t[i]), Int(t[j]))
        edges[e] = get(edges, e, 0) + 1
    end
    @test all(==(2), values(edges))
    @test sum(t -> Float64(verts[t[1]]' * GaSdf.cross(verts[t[2]], verts[t[3]])), tris) > 0
end
