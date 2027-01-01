# =============================================================================
# aerospike_throat_coupon.jl — Print coupon of the spike throat
#
# A sector of the real hot wall with its upper CH₄ channels, cut by planes, so that a
# printer can show whether the wall, bores and ribs come out as drawn. Skin, channel
# centreline, bore and helix come from the engine functions; nothing is redrawn here.
# Engine frame during the checks; `export_throat_coupon` turns the pieces on the plate
# in the build direction of the engine (-Z up).
# =============================================================================

"""
    throat_coupon(a; dx_mm=0.15, z_mm=(-4, 22), sector_deg=45, back_mm=3, marks=1)

Voxel sector of the spike throat of `a`, centred on +X: real skin, real upper channels
open on every cut face, and a cylindrical back `back_mm` behind the deepest bore with
`marks` upright grooves to identify the piece. Returns `(; grid, body, path, a, ...)`.
"""
function throat_coupon(a::AerospikeSizing; dx_mm::Real=0.15, z_mm=(-4.0, 22.0),
                       sector_deg::Real=45.0, back_mm::Real=3.0, marks::Int=1)
    z0, z1 = Float64.(z_mm)
    half = deg2rad(sector_deg) / 2
    n_ch = a.spec.n_channels
    path = _upper_channel_path(a, collect(range(z0 - 4, z1 + 6; step=0.25)))
    inside = [i for i in eachindex(path.z) if z0 <= path.z[i] <= z1]
    r_back = minimum(path.r[i] - path.r_ch[i] for i in inside) - back_mm
    zt = collect(range(z0 - 3, z1 + 3; length=1200))
    Rs = [_aerospike_spike_r(a, z) for z in zt]
    dz = zt[2] - zt[1]
    r_mark = 1.0
    θ_mark = [deg2rad(3.0) * (2k - marks - 1) for k in 1:marks]

    function sdf(q)
        r, z = hypot(Float64(q[1]), Float64(q[2])), Float64(q[3])
        θ = atan(Float64(q[2]), Float64(q[1]))
        n = clamp(round(Int, (z - zt[1]) / dz) + 1, 1, length(zt))
        skin = r - Rs[n]
        # exact distance near the skin, radial one (never smaller) far from it
        abs(skin) < 12 && (skin = copysign(first(_polyline_dist_z(r, z, zt, Rs, n, 400)), r - _lin(zt, Rs, z)))
        d = max(skin, r_back - r, z0 - z, z - z1, r * sin(min(abs(θ), π / 2) - half))
        for θm in θ_mark
            d = max(d, r_mark - hypot(r - r_back, r_back * (θ - θm)))
        end
        Float32(d)
    end
    pad = 5dx_mm
    r_hi = maximum(Rs)
    g = make_grid(Vec3(r_back * cos(half) - pad, -r_hi * sin(half) - pad, z0 - pad),
                  Vec3(r_hi + pad, r_hi * sin(half) + pad, z1 + pad), Float32(dx_mm))
    body = voxelize_on(sdf, g)
    lat = Lattice()
    for c in 1:n_ch, i in 1:length(path.r)-1
        abs(rem2pi(path.θ[i] + 2π * c / n_ch, RoundNearest)) < half + 0.1 || continue
        add_beam!(lat, _coupon_point(path, n_ch, c, i), _coupon_point(path, n_ch, c, i + 1),
                  path.r_ch[i], path.r_ch[i+1]; round_caps=true)
    end
    grid = copy(body)
    channels = empty_like(g; bg_value=g.bg_value)
    rasterize_lattice!(channels, lat)
    sparse_subtract!(grid, channels)
    (; grid, body, path, a, z_mm=(z0, z1), half, r_back, marks)
end

"""Centreline point `i` of channel `c` of the coupon."""
function _coupon_point(path, n_ch, c, i)
    s, co = sincos(path.θ[i] + 2π * c / n_ch)
    Vec3(path.r[i] * co, path.r[i] * s, path.z[i])
end

"""
    verify_throat_coupon(c) → NamedTuple

Checks on the voxels: one solid piece, every channel a separate passage that reaches the
outside (no isolated void, no broken rib) and no bore through the skin or the back.
`stations` gives wall, bore and rib measured by rays across each channel, in mm: these are
3D values, not what a saw cut shows (see `throat_coupon_section`). `plate_deg` is the angle
of the channel to the build plate, `helix_deg` its angle to the meridian. `channels` lists
the channels from left to right seen from the gas side: a `:tunnel` has two mouths and can
be probed, a `:notch` only grazes an edge. `passes` counts the channels that run through the
whole throat (1 ≤ z ≤ 10 mm) inside the coupon.
"""
function verify_throat_coupon(c)
    g, body, path = c.grid, c.body, c.path
    n_ch = c.a.spec.n_channels
    z0, z1 = c.z_mm
    dx = Float64(voxel_size(g))
    voids, n_voids = _label_samples(I -> body[I...] < 0 && g[I...] >= 0, g.dims)
    _, n_solid = _label_samples(I -> g[I...] < 0, g.dims)

    # Void samples next to the outside: through a cut face they open the channel,
    # through the skin or the back they pierce the wall.
    opened = falses(n_voids)
    pierced = 0
    for I in CartesianIndices(voids)
        voids[I] == 0 && continue
        for d in _FACE_STEPS
            J = Tuple(I) .+ d
            body[J...] >= 0 || continue
            q = _voxel_point(g, J)
            θ = atan(Float64(q[2]), Float64(q[1]))
            z0 < q[3] < z1 && abs(θ) < c.half ? (pierced += 1) : (opened[voids[I]] = true)
        end
    end
    trapped = count(l -> l > 0 && !opened[l], voids)

    owner = zeros(Int, n_voids)   # channel found in each void, one-based
    blocked = merged = passes = 0
    stations = NamedTuple[]
    margin = 2.5                  # rays stay clear of the cut faces
    for ch in 1:n_ch
        run = 0                   # void followed since the channel entered the block
        from = Inf                # z where it entered
        for i in 2:length(path.r)-1
            z = path.z[i]
            θ = rem2pi(path.θ[i] + 2π * ch / n_ch, RoundNearest)
            if !(z0 + dx < z < z1 - dx && abs(θ) < c.half - dx / path.r[i])
                run, from = 0, Inf
                continue
            end
            q = _coupon_point(path, n_ch, ch, i)
            l = Int(voids[_nearest_sample(g, q)...])
            if l == 0 || (run != 0 && l != run)
                blocked += 1
                continue
            end
            run == 0 && (from = z)
            run = l
            owner[l] in (0, ch) ? (owner[l] = ch) : (merged += 1)
            from <= 1 && z >= 10 > path.z[i-1] && (passes += 1)
            z0 + margin < z < z1 - margin && abs(θ) < c.half - margin / path.r[i] || continue
            t = normalize(_coupon_point(path, n_ch, ch, i + 1) - _coupon_point(path, n_ch, ch, i - 1))
            # skin normal: the centreline is an offset of the skin in the meridian plane
            dr, dz = path.r[i+1] - path.r[i-1], path.z[i+1] - path.z[i-1]
            n = normalize(Vec3(dz * cos(θ), dz * sin(θ), -dr))
            r_out, wall = _bore_and_metal(g, q, n)
            r_in, _ = _bore_and_metal(g, q, -n)
            across = normalize(cross(t, n))
            rib = min(last(_bore_and_metal(g, q, across)), last(_bore_and_metal(g, q, -across)))
            meridian = cross(n, Vec3(Float32(-sin(θ)), Float32(cos(θ)), 0f0))
            push!(stations, (; channel=ch, θ_deg=rad2deg(θ), z_mm=z, height_mm=z1 - z, wall_mm=wall,
                             bore_mm=r_out + r_in, rib_mm=rib,
                             helix_deg=acosd(clamp(abs(Float64(dot(t, meridian))), 0, 1)),
                             plate_deg=asind(clamp(abs(Float64(t[3])), 0, 1))))
        end
    end
    low(f) = minimum(s -> getfield(s, f), stations)
    ok = n_solid == 1 && trapped == pierced == blocked == merged == 0 && passes > 0
    (; ok, n_solid, n_channels=count(>(0), unique(owner)), passes, trapped, pierced, blocked, merged,
       wall_min_mm=low(:wall_mm), bore_min_mm=low(:bore_mm), rib_min_mm=low(:rib_mm), plate_min_deg=low(:plate_deg), stations,
       channels=_coupon_channels(c, voids, owner))
end

"""Channels of the coupon from left to right (gas side, build direction up) with their mouths."""
function _coupon_channels(c, voids, owner)
    g, body, path, (z0, z1) = c.grid, c.body, c.path, c.z_mm
    dx = Float64(voxel_size(g))
    n_ch = c.a.spec.n_channels
    at_edge(I) = voids[I...] != 0 && any(d -> body[(I .+ d)...] >= 0, _FACE_STEPS)
    mouths, n_mouths = _label_samples(at_edge, g.dims; steps=_ALL_STEPS)
    cells = [NTuple{3,Int}[] for _ in 1:n_mouths]
    for I in CartesianIndices(mouths)
        mouths[I] != 0 && push!(cells[mouths[I]], Tuple(I))
    end
    mid = argmin(abs.(path.z .- (z0 + z1) / 2))
    rows = NamedTuple[]
    for ch in sort(unique(filter(>(0), owner)); by=ch -> -rem2pi(path.θ[mid] + 2π * ch / n_ch, RoundNearest))
        ends = [_coupon_mouth(c, [_voxel_point(g, I) for I in m]) for m in cells if owner[voids[first(m)...]] == ch]
        # centreline inside the block
        run = [i for i in eachindex(path.z) if z0 <= path.z[i] <= z1 &&
               abs(rem2pi(path.θ[i] + 2π * ch / n_ch, RoundNearest)) <= c.half]
        legs = filter(!isnothing, [_clip_to_coupon(c, _coupon_point(path, n_ch, ch, i), _coupon_point(path, n_ch, ch, i + 1))
                                   for i in 1:length(path.z)-1])
        slope(d) = asind(clamp(abs(d[3]) / hypot(d...), 0, 1))
        push!(rows, (; channel=ch, number=length(rows) + 1, kind=length(ends) == 2 ? :tunnel : :notch, mouths=ends,
                     throat=!isempty(run) && path.z[first(run)] <= 1 && path.z[last(run)] >= 10,
                     length_mm=sum(d -> hypot(d...), legs; init=0.0),
                     plate_min_deg=minimum(slope, legs; init=Inf)))
    end
    rows
end

"""Part of the segment `p`–`q` inside the four cut planes, as a vector; `nothing` if outside."""
function _clip_to_coupon(c, p, q)
    s, co = sincos(c.half)
    sides(v) = (v[3] - c.z_mm[1], c.z_mm[2] - v[3], v[1] * s - v[2] * co, v[1] * s + v[2] * co)
    t0, t1 = 0.0, 1.0
    for (a, b) in zip(sides(Float64.(Tuple(p))), sides(Float64.(Tuple(q))))
        a < 0 && b < 0 && return nothing
        a < 0 <= b && (t0 = max(t0, a / (a - b)))
        b < 0 <= a && (t1 = min(t1, a / (a - b)))
    end
    t0 < t1 ? Float64.(Tuple(q - p)) .* (t1 - t0) : nothing
end

"""
Faces met by a mouth and its place: along the top or bottom, mm from the left edge (arc at
the mouth radius); on a side, mm below the top.
"""
function _coupon_mouth(c, pts)
    z0, z1 = c.z_mm
    near = 1.5 * Float64(voxel_size(c.grid))
    θ = [atan(Float64(q[2]), Float64(q[1])) for q in pts]
    r = [hypot(Float64(q[1]), Float64(q[2])) for q in pts]
    hits = (top=count(q -> q[3] - z0 < near, pts), bottom=count(q -> z1 - q[3] < near, pts),
            left=count(k -> r[k] * (c.half - θ[k]) < near, eachindex(θ)),
            right=count(k -> r[k] * (c.half + θ[k]) < near, eachindex(θ)))
    face = argmax(hits)
    mean(x) = sum(x) / length(x)
    at = face in (:top, :bottom) ? mean(r .* (c.half .- θ)) : mean([Float64(q[3]) - z0 for q in pts])
    (; face, edge=count(>(0), values(hits)) > 1, at_mm=at)
end

"""
    throat_coupon_section(c) → rows

What a saw cut in the plane θ = 0 shows, from the contours of the exported mesh in that
plane: for each whole channel, `depth_mm` of its centre below the top face (the plate side
is lost when the piece is cut off), smallest and largest width of the hole, metal to the
gas side (`wall_mm`) and to the closest hole (`gap_mm`, hole `next`), all in the plane.
"""
function throat_coupon_section(c)
    verts, tris = weld_mesh(extract_mesh(c.grid)...)
    # crossing of each cut mesh edge with y = 0; the triangles link them into closed contours
    id = Dict{NTuple{2,Int},Int}()
    pts = NTuple{2,Float64}[]
    parent = Int[]
    root(i) = (while parent[i] != i; i = parent[i]; end; i)
    for t in tris
        cut = Int[]
        for (i, j) in ((1, 2), (2, 3), (3, 1))
            e = minmax(Int(t[i]), Int(t[j]))
            p, q = Float64.(verts[e[1]]), Float64.(verts[e[2]])
            (p[2] >= 0) == (q[2] >= 0) && continue
            push!(cut, get!(id, e) do
                s = p[2] / (p[2] - q[2])
                push!(pts, (p[1] + s * (q[1] - p[1]), p[3] + s * (q[3] - p[3])))
                push!(parent, length(pts))
                length(pts)
            end)
        end
        length(cut) == 2 && (parent[root(cut[1])] = root(cut[2]))
    end
    loops = Dict{Int,Vector{NTuple{2,Float64}}}()
    for i in eachindex(pts)
        push!(get!(() -> NTuple{2,Float64}[], loops, root(i)), pts[i])
    end
    contours = sort!(collect(values(loops)); by=l -> -maximum(first, l))
    skin = [q for q in contours[1] if q[1] > _aerospike_spike_r(c.a, q[2]) - 0.05]
    holes = contours[2:end]
    apart(u, w) = minimum(hypot(p[1] - q[1], p[2] - q[2]) for p in u, q in w)
    width(l, φ) = -reduce(-, extrema(p -> p[1] * cos(φ) + p[2] * sin(φ), l))
    z_mid(l) = sum(extrema(last, l)) / 2
    sort!(holes; by=z_mid)
    map(eachindex(holes)) do k
        l = holes[k]
        gaps = [j == k ? Inf : apart(l, holes[j]) for j in eachindex(holes)]
        w = [width(l, φ) for φ in range(0, π; length=181)]
        (; hole=k, depth_mm=z_mid(l) - c.z_mm[1], wall_mm=apart(l, skin), hole_min_mm=minimum(w),
           hole_max_mm=maximum(w), gap_mm=minimum(gaps), next=argmin(gaps))
    end
end

const _FACE_STEPS = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
const _ALL_STEPS = Tuple((i, j, k) for i in -1:1 for j in -1:1 for k in -1:1 if (i, j, k) != (0, 0, 0))

_nearest_sample(g, q) = round.(Int, (q[1] - g.xs[1], q[2] - g.ys[1], q[3] - g.zs[1]) ./ voxel_size(g)) .+ 1

"""From a bore centre along `dir`: distance to the metal, then thickness of that metal (mm)."""
function _bore_and_metal(g, q, dir)
    a = sparse_raycast(g, q, dir; t_max=8)
    a.hit || return NaN, Inf
    b = sparse_raycast(g, q, dir; t_min=a.t + 0.2f0 * voxel_size(g), t_max=a.t + 20)
    Float64(a.t), b.hit ? Float64(b.t - a.t) : Inf
end

"""Groups of the samples where `test(I)` holds, linked through `steps`: labels and their number."""
function _label_samples(test, dims; steps=_FACE_STEPS)
    label = zeros(Int32, dims)
    queue = NTuple{3,Int}[]
    n = 0
    for S in CartesianIndices(label)
        label[S] == 0 && test(Tuple(S)) || continue
        label[S] = (n += 1)
        push!(queue, Tuple(S))
        while !isempty(queue)
            I = pop!(queue)
            for d in steps
                J = I .+ d
                all(1 .<= J .<= dims) && label[J...] == 0 && test(J) || continue
                label[J...] = n
                push!(queue, J)
            end
        end
    end
    label, n
end

"""Closed mesh of the coupon as it stands on the build plate (z = 0), printed along +z."""
function _coupon_on_plate(c; y_mm::Real=0.0)
    M = Motor(make_rotor_from_axis(Vec3(1f0, 0f0, 0f0), π), Vec3(-c.r_back, y_mm, c.z_mm[2]))
    verts, tris = weld_mesh(extract_mesh(c.grid)...)
    [Point3f(apply_motor(M, Vec3(v...))) for v in verts], tris
end

"""
    export_throat_coupon(pieces, dir) → files

Write coupons (pairs `"name" => throat_coupon(...)`) in `dir`: one STL each, and one 3MF
with all of them side by side. Files are in mm, already in the build direction of the
engine: they must not be turned, scaled or "repaired" (a repair may fill the channels).
"""
function export_throat_coupon(pieces, dir::AbstractString)
    mkpath(dir)
    files = String[]
    bodies = Any[]
    y = 0.0
    for (name, c) in pieces
        mesh = _coupon_on_plate(c; y_mm=y)
        push!(bodies, (name, mesh))
        push!(files, joinpath(dir, "$name.stl"))
        _write_stl(_coupon_on_plate(c)..., files[end]; verbose=false)
        y += 2 * _aerospike_spike_r(c.a, c.a.z_throat_crest_mm) * sin(c.half) + 10
    end
    push!(files, joinpath(dir, "throat_coupons.3mf"))
    export_3mf(bodies, files[end]; weld=false)
    files
end
