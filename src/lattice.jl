# ============================================================
#  lattice.jl — First-class PicoGK-style Lattice primitive
# ============================================================
#
#  Collects spheres and tapered beams (round or flat caps) and
#  rasterizes them directly into a block-sparse `SparseGrid`
#  using exact Euclidean SDFs (Inigo Quilez round cone / capped cone).
#
#  Usage:
#      lat = Lattice()
#      add_sphere!(lat, Vec3(0, 0, 0), 3.0)
#      add_beam!(lat, Vec3(0, 0, 0), Vec3(20, 0, 10), 2.5, 1.5)
#      add_polyline!(lat, pts, 1.2)
#      grid = voxelize_lattice(lat, bmin, bmax, 0.4f0)

struct LatticeSphere
    center::Vec3
    radius::Float32
end

struct LatticeBeam
    p0::Vec3
    p1::Vec3
    r0::Float32
    r1::Float32
    round_caps::Bool
end

"""
    Lattice()

First-class container of spheres and tapered beams, inspired by `PicoGK.Lattice`.
Rasterize into a `SparseGrid` with `rasterize_lattice!` or `voxelize_lattice`.
"""
mutable struct Lattice
    spheres::Vector{LatticeSphere}
    beams::Vector{LatticeBeam}
end

Lattice() = Lattice(LatticeSphere[], LatticeBeam[])

function Base.show(io::IO, lat::Lattice)
    @printf(io, "Lattice(%d spheres, %d beams)", length(lat.spheres), length(lat.beams))
end

"""
    add_sphere!(lat::Lattice, center::Vec3, radius::Real) → lat
"""
function add_sphere!(lat::Lattice, center::Vec3, radius::Real)
    push!(lat.spheres, LatticeSphere(center, Float32(radius)))
    lat
end

"""
    add_beam!(lat::Lattice, p0::Vec3, p1::Vec3, r0::Real, r1::Real=r0; round_caps=true) → lat

Add a straight beam from `p0` (radius `r0`) to `p1` (radius `r1`).
"""
function add_beam!(lat::Lattice, p0::Vec3, p1::Vec3, r0::Real, r1::Real = r0;
                   round_caps::Bool = true)
    push!(lat.beams, LatticeBeam(p0, p1, Float32(r0), Float32(r1), round_caps))
    lat
end

"""
    add_polyline!(lat::Lattice, pts::AbstractVector{Vec3}, r0::Real, r1::Real=r0; round_caps=true) → lat

Add a connected chain of tapered beams along `pts`, linearly interpolating
radius from `r0` at `pts[1]` to `r1` at `pts[end]`.
"""
function add_polyline!(lat::Lattice, pts::AbstractVector{Vec3}, r0::Real, r1::Real = r0;
                       round_caps::Bool = true)
    n = length(pts)
    n < 2 && return lat
    r0f = Float32(r0); r1f = Float32(r1)
    for i in 1:(n - 1)
        t0 = Float32(i - 1) / Float32(n - 1)
        t1 = Float32(i)     / Float32(n - 1)
        ra = r0f * (1f0 - t0) + r1f * t0
        rb = r0f * (1f0 - t1) + r1f * t1
        add_beam!(lat, pts[i], pts[i + 1], ra, rb; round_caps=round_caps)
    end
    lat
end

"""
    lattice_bbox(lat::Lattice; pad=2f0) → (Vec3, Vec3)

Conservative world bounding box of all spheres and beams in `lat`, padded by `pad` mm.
"""
function lattice_bbox(lat::Lattice; pad::Real = 2f0)
    lo = Vec3(Inf32, Inf32, Inf32)
    hi = Vec3(-Inf32, -Inf32, -Inf32)
    for s in lat.spheres
        r = Vec3(s.radius, s.radius, s.radius)
        lo = min.(lo, s.center .- r)
        hi = max.(hi, s.center .+ r)
    end
    for b in lat.beams
        r0 = Vec3(b.r0, b.r0, b.r0)
        r1 = Vec3(b.r1, b.r1, b.r1)
        lo = min.(lo, min.(b.p0 .- r0, b.p1 .- r1))
        hi = max.(hi, max.(b.p0 .+ r0, b.p1 .+ r1))
    end
    isinf(lo[1]) && return (Vec3(0f0, 0f0, 0f0), Vec3(0f0, 0f0, 0f0))
    p = Float32(pad)
    (lo .- Vec3(p, p, p), hi .+ Vec3(p, p, p))
end

"""
    transform_lattice(lat::Lattice, M::Motor) → Lattice

Return a new `Lattice` rigidly transformed into world space by PGA `Motor` `M`.
Preserves exact Euclidean beam/sphere radii since rigid SE(3) motions are isometric.
"""
function transform_lattice(lat::Lattice, M::Motor)
    spheres = LatticeSphere[LatticeSphere(apply_motor(M, s.center), s.radius) for s in lat.spheres]
    beams   = LatticeBeam[LatticeBeam(apply_motor(M, b.p0), apply_motor(M, b.p1),
                                      b.r0, b.r1, b.round_caps) for b in lat.beams]
    Lattice(spheres, beams)
end

# ── Exact Beam SDFs (Inigo Quilez) ───────────────────────────────────────────

# Exact Euclidean SDF of a tapered capsule (round cone) between `a` (r1) and `b` (r2).
@inline function _sdf_round_cone(p::Vec3, a::Vec3, b::Vec3, r1::Float32, r2::Float32)
    ba = b - a
    l2 = dot(ba, ba)
    l2 < 1f-12 && return norm(p - a) - max(r1, r2)
    rr = r1 - r2
    a2 = l2 - rr * rr
    il2 = 1f0 / l2

    pa = p - a
    y = dot(pa, ba)
    z = y - l2
    x_vec = pa * l2 - ba * y
    x2 = dot(x_vec, x_vec)
    y2 = y * y * l2
    z2 = z * z * l2

    k = sign(rr) * rr * rr * x2
    if sign(z) * a2 * z2 > k
        return sqrt(x2 + z2) * il2 - r2
    end
    if sign(y) * a2 * y2 < k
        return sqrt(x2 + y2) * il2 - r1
    end
    (sqrt(max(x2 * a2 * il2, 0f0)) + y * rr) * il2 - r1
end

# Exact Euclidean SDF of a flat-capped frustum/cylinder between `a` (r1) and `b` (r2).
@inline function _sdf_capped_cone(p::Vec3, a::Vec3, b::Vec3, r1::Float32, r2::Float32)
    ba = b - a
    l2 = dot(ba, ba)
    l2 < 1f-12 && return norm(p - a) - max(r1, r2)
    pa = p - a
    rba = r2 - r1
    baba = l2
    papa = dot(pa, pa)
    paba = dot(pa, ba) / baba
    x = sqrt(max(papa - paba * paba * baba, 0f0))
    cax = max(0f0, x - (paba < 0.5f0 ? r1 : r2))
    cay = abs(paba - 0.5f0) - 0.5f0
    k = rba * rba + baba
    f = clamp((rba * (x - r1) + paba * baba) / k, 0f0, 1f0)
    cbx = x - r1 - f * rba
    cby = paba - f
    s = (cbx < 0f0 && cay < 0f0) ? -1f0 : 1f0
    s * sqrt(min(cax * cax + cay * cay * baba,
                 cbx * cbx + cby * cby * baba))
end

@inline function _eval_beam_sdf(p::Vec3, b::LatticeBeam)
    if b.round_caps
        if abs(b.r0 - b.r1) < 1f-6
            return sdf_capsule(p, b.p0, b.p1, b.r0)
        end
        return _sdf_round_cone(p, b.p0, b.p1, b.r0, b.r1)
    else
        return _sdf_capped_cone(p, b.p0, b.p1, b.r0, b.r1)
    end
end

# ── Direct Sparse Rasterization ──────────────────────────────────────────────

"""
    rasterize_lattice!(grid::SparseGrid, lat::Lattice; band_vox=3) → SparseGrid

Rasterize all spheres and beams of `lat` directly into `grid` using exact SDF
union (`min`), touching only blocks overlapping each primitive + `band_vox` halo.
"""
function rasterize_lattice!(grid::SparseGrid, lat::Lattice; band_vox::Int = 3)
    B = grid.block_size
    nx, ny, nz = grid.dims
    xs, ys, zs = grid.xs, grid.ys, grid.zs
    dx = voxel_size(grid)
    pad = Float32(band_vox) * dx

    # Map each touched block key -> list of sphere indices and beam indices
    blk_spheres = Dict{NTuple{3,Int}, Vector{Int}}()
    blk_beams   = Dict{NTuple{3,Int}, Vector{Int}}()

    for (idx, s) in enumerate(lat.spheres)
        r = s.radius + pad
        i0 = max(1, searchsortedfirst(xs, s.center[1] - r))
        i1 = min(nx, searchsortedlast(xs, s.center[1] + r))
        j0 = max(1, searchsortedfirst(ys, s.center[2] - r))
        j1 = min(ny, searchsortedlast(ys, s.center[2] + r))
        k0 = max(1, searchsortedfirst(zs, s.center[3] - r))
        k1 = min(nz, searchsortedlast(zs, s.center[3] + r))
        (i0 > i1 || j0 > j1 || k0 > k1) && continue
        for bk in ((k0-1)÷B):((k1-1)÷B), bj in ((j0-1)÷B):((j1-1)÷B), bi in ((i0-1)÷B):((i1-1)÷B)
            push!(get!(blk_spheres, (bi, bj, bk), Int[]), idx)
        end
    end

    for (idx, b) in enumerate(lat.beams)
        rmax = max(b.r0, b.r1) + pad
        lo = min.(b.p0, b.p1) .- Vec3(rmax, rmax, rmax)
        hi = max.(b.p0, b.p1) .+ Vec3(rmax, rmax, rmax)
        i0 = max(1, searchsortedfirst(xs, lo[1]))
        i1 = min(nx, searchsortedlast(xs, hi[1]))
        j0 = max(1, searchsortedfirst(ys, lo[2]))
        j1 = min(ny, searchsortedlast(ys, hi[2]))
        k0 = max(1, searchsortedfirst(zs, lo[3]))
        k1 = min(nz, searchsortedlast(zs, hi[3]))
        (i0 > i1 || j0 > j1 || k0 > k1) && continue
        for bk in ((k0-1)÷B):((k1-1)÷B), bj in ((j0-1)÷B):((j1-1)÷B), bi in ((i0-1)÷B):((i1-1)÷B)
            push!(get!(blk_beams, (bi, bj, bk), Int[]), idx)
        end
    end

    touched = union(keys(blk_spheres), keys(blk_beams))
    isempty(touched) && return grid

    # Pre-allocate missing blocks single-threaded
    for key in touched
        if !haskey(grid.blocks, key)
            grid.blocks[key] = fill(_bg_for_key(grid, key), B, B, B)
            delete!(grid.bg_blocks, key)
        end
    end

    keys_vec = collect(touched)
    Threads.@threads for ti in eachindex(keys_vec)
        key = keys_vec[ti]
        bi, bj, bk = key
        blk = grid.blocks[key]
        s_list = get(blk_spheres, key, nothing)
        b_list = get(blk_beams, key, nothing)
        i0 = bi * B + 1; i1 = min(i0 + B - 1, nx)
        j0 = bj * B + 1; j1 = min(j0 + B - 1, ny)
        k0 = bk * B + 1; k1 = min(k0 + B - 1, nz)

        @inbounds for k in k0:k1
            lk = k - k0 + 1; pz = zs[k]
            for j in j0:j1
                lj = j - j0 + 1; py = ys[j]
                for i in i0:i1
                    li = i - i0 + 1; px = xs[i]
                    p = Vec3(px, py, pz)
                    d = blk[li, lj, lk]
                    if s_list !== nothing
                        for si in s_list
                            s = lat.spheres[si]
                            ds = norm(p - s.center) - s.radius
                            ds < d && (d = ds)
                        end
                    end
                    if b_list !== nothing
                        for bi_idx in b_list
                            db = _eval_beam_sdf(p, lat.beams[bi_idx])
                            db < d && (d = db)
                        end
                    end
                    blk[li, lj, lk] = d
                end
            end
        end
    end

    grid
end

"""
    voxelize_lattice(lat::Lattice, bbox_min, bbox_max, resolution; band_vox=3) → SparseGrid

Create a new `SparseGrid` covering `[bbox_min, bbox_max]` at `resolution` mm
and rasterize `lat` directly into it.
"""
function voxelize_lattice(lat::Lattice, bbox_min::Vec3, bbox_max::Vec3,
                          resolution::Real; band_vox::Int = 3)
    res = Float32(resolution)
    xs = Float32.(range(bbox_min[1], bbox_max[1], step=res))
    ys = Float32.(range(bbox_min[2], bbox_max[2], step=res))
    zs = Float32.(range(bbox_min[3], bbox_max[3], step=res))
    g = SparseGrid((length(xs), length(ys), length(zs)), xs, ys, zs;
                   bg_value = Float32(band_vox + 2) * res)
    rasterize_lattice!(g, lat; band_vox=band_vox)
    g
end

function voxelize_lattice(lat::Lattice, resolution::Real; pad::Real = 3f0, band_vox::Int = 3)
    bmin, bmax = lattice_bbox(lat; pad=pad)
    voxelize_lattice(lat, bmin, bmax, resolution; band_vox=band_vox)
end
