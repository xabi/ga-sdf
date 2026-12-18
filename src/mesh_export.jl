# ============================================================
#  mesh_export.jl — Sparse/dense Marching Cubes + STL/VTK I/O
# ============================================================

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
function _write_stl(verts, tris, filename::String)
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
    println("STL : $filename  ($(length(verts)) vertices, $(ntris) faces, $(mb) MB binary)")
end

# VTK UnstructuredGrid (.vtu): indexed vertices + zlib compression, ParaView-native.
function _write_vtk(verts, tris, filename::String)
    mkpath(dirname(abspath(filename)))
    npts = length(verts)
    pts  = Matrix{Float32}(undef, 3, npts)
    @inbounds for (i, v) in enumerate(verts)
        pts[1, i] = v[1]; pts[2, i] = v[2]; pts[3, i] = v[3]
    end
    cells = [MeshCell(VTKCellTypes.VTK_TRIANGLE, (Int(t[1]), Int(t[2]), Int(t[3]))) for t in tris]
    base  = endswith(filename, ".vtu") ? filename[1:end-4] : filename
    vtk_grid(base, pts, cells) do vtk
    end
    println("VTK : $base.vtu  ($npts vertices, $(length(cells)) faces)")
end

"""
    export_mesh(grid, xs, ys, zs, path_base; formats=(:vtk,))
    export_mesh(grid::SparseGrid, path_base; formats=(:vtk,))

Run Marching Cubes once and write each requested format (`:stl`, `:vtk`).
`path_base` has no extension; writers append `.stl` / `.vtu`.
"""
function export_mesh(grid, xs, ys, zs, path_base::String; formats=(:vtk,))
    verts, tris = _grid_to_mesh(grid, xs, ys, zs)
    grid isa SparseGrid &&
        println("  [sparse MC: $(n_active(grid)) blocks]")
    (:stl in formats) && _write_stl(verts, tris, path_base * ".stl")
    (:vtk in formats) && _write_vtk(verts, tris, path_base * ".vtu")
    (n_verts = length(verts), n_tris = length(tris))
end

export_mesh(grid::SparseGrid, path_base::String; formats=(:vtk,)) =
    export_mesh(grid, grid.xs, grid.ys, grid.zs, path_base; formats=formats)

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
    export_vtk(grid::SparseGrid, filename)
"""
function export_vtk(grid, xs, ys, zs, filename::String)
    verts, tris = _grid_to_mesh(grid, xs, ys, zs)
    _write_vtk(verts, tris, filename)
    (n_verts = length(verts), n_tris = length(tris))
end

export_vtk(grid::SparseGrid, filename::String) =
    export_vtk(grid, grid.xs, grid.ys, grid.zs, filename)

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
    nbx = cld(nx, B); nby = cld(ny, B); nbz = cld(nz, B)

    # Collect all allocated blocks, plus any unallocated block directly below
    # (-x, -y, -z) an allocated or sign-flipping block so boundary halo cells
    # are never missed after boolean/morphological operations.
    candidate_set = Set{NTuple{3,Int}}(keys(g.blocks))
    for (bi, bj, bk) in keys(g.blocks)
        for dk in -1:0, dj in -1:0, di in -1:0
            (di == 0 && dj == 0 && dk == 0) && continue
            ni, nj, nk = bi + di, bj + dj, bk + dk
            if 0 <= ni < nbx && 0 <= nj < nby && 0 <= nk < nbz
                push!(candidate_set, (ni, nj, nk))
            end
        end
    end
    for (key, bg) in g.bg_blocks
        haskey(g.blocks, key) && continue
        bi, bj, bk = key
        s0 = bg < iso
        for (di, dj, dk) in ((1,0,0), (0,1,0), (0,0,1))
            nb = (bi + di, bj + dj, bk + dk)
            (nb[1] >= nbx || nb[2] >= nby || nb[3] >= nbz) && continue
            if haskey(g.blocks, nb) || (_bg_for_key(g, nb) < iso) != s0
                push!(candidate_set, key)
                break
            end
        end
    end

    keys_vec = collect(candidate_set)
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
