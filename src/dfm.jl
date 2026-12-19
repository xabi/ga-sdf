# ============================================================
#  dfm.jl — Native Additive Manufacturing (LPBF / SLM) DFM
#           Overhang Analysis, Orientation Search & VTU Heatmap
# ============================================================
#
#  Domain-agnostic DFM kernel operating directly on:
#    - `SparseGrid` (via `extract_mesh`)
#    - `(verts, tris)` triangle meshes
#    - Binary `.stl` files on disk
#
#  Angle convention (standard LPBF / PicoGK / Noyron):
#    Overhang angle from vertical φ ∈ [0°, 90°]:
#      φ = asin(max(0, -(n̂ · b̂)))
#    where n̂ is the outward surface normal and b̂ is the unit build direction.
#      - φ =  0° : vertical wall (90° from build plate) — self-supporting
#      - φ = 45° : 45° chamfer / cone — standard LPBF self-supporting limit
#      - φ = 90° : horizontal ceiling / underside — requires supports
#    Faces resting on the build plate (within `plate_tol_mm` of z_min along b̂)
#    are excluded from unsupported overhang area and reported in `plate_area_mm2`.

"""
    LPBF_MACHINES

Standard industrial metal LPBF build envelopes `(Lx, Ly, Lz)` in mm.
"""
const LPBF_MACHINES = Dict{Symbol, NTuple{3, Float64}}(
    :eos_m290        => (250.0, 250.0, 325.0),
    :eos_m400        => (400.0, 400.0, 400.0),
    :slm_280         => (280.0, 280.0, 365.0),
    :slm_500         => (500.0, 280.0, 365.0),
    :velo3d_sapphire => (315.0, 315.0, 400.0),
)

"""
    OverhangReport

Quantitative LPBF additive manufacturing overhang audit produced by
`analyze_overhang`.
"""
struct OverhangReport
    build_dir           :: Vec3
    max_overhang_deg    :: Float64
    severe_overhang_deg :: Float64
    bbox_mm             :: NTuple{3, Float64}
    total_area_mm2      :: Float64
    plate_area_mm2      :: Float64
    overhang_area_mm2   :: Float64
    severe_area_mm2     :: Float64
    overhang_pct        :: Float64
    severe_pct          :: Float64
    n_tris              :: Int
    n_overhang_tris     :: Int
    n_severe_tris       :: Int
    worst_z_mm          :: Float64
    passes              :: Bool
end

function Base.show(io::IO, r::OverhangReport)
    status = r.passes ? "PASS" : "WARN"
    @printf(io, "OverhangReport [%s] (build_dir=(%.2f,%.2f,%.2f), crit=%.0f°/%.0f°)\n",
            status, r.build_dir[1], r.build_dir[2], r.build_dir[3],
            r.max_overhang_deg, r.severe_overhang_deg)
    @printf(io, "  Envelope  : %.1f × %.1f × %.1f mm  (%d tris, total=%.1f cm², plate=%.1f cm²)\n",
            r.bbox_mm[1], r.bbox_mm[2], r.bbox_mm[3],
            r.n_tris, r.total_area_mm2 * 1e-2, r.plate_area_mm2 * 1e-2)
    @printf(io, "  Overhang  : >%.0f° = %.1f%% (%.1f cm², %d tris) | >%.0f° severe = %.1f%% (%.1f cm², %d tris)\n",
            r.max_overhang_deg, r.overhang_pct, r.overhang_area_mm2 * 1e-2, r.n_overhang_tris,
            r.severe_overhang_deg, r.severe_pct, r.severe_area_mm2 * 1e-2, r.n_severe_tris)
    if r.n_overhang_tris > 0
        @printf(io, "  Worst Z   : %.1f mm along build axis\n", r.worst_z_mm)
    end
end

# ── Fast Binary STL Reader ───────────────────────────────────────────────────

"""
    read_binary_stl(filename::AbstractString) → (verts::Vector{Point3f}, tris::Vector{TriangleFace{Int}})

Fast reader for IEEE-754 little-endian binary `.stl` files (matches `_write_stl`
and `decimate_stl` outputs).
"""
function read_binary_stl(filename::AbstractString)
    isfile(filename) || error("read_binary_stl: file not found: $filename")
    fsize = filesize(filename)
    fsize >= 84 || error("read_binary_stl: file too small ($fsize bytes): $filename")
    open(filename, "r") do io
        skip(io, 80)
        ntris = Int(ltoh(read(io, UInt32)))
        expected = 84 + 50 * ntris
        fsize == expected || error("read_binary_stl: not a binary STL (size=$fsize, expected=$expected for $ntris tris)")
        verts = Vector{Point3f}(undef, 3 * ntris)
        tris  = Vector{TriangleFace{Int}}(undef, ntris)
        buf   = Vector{Float32}(undef, 12)
        @inbounds for k in 1:ntris
            read!(io, buf)
            skip(io, 2)
            base = 3 * (k - 1)
            verts[base + 1] = Point3f(buf[4],  buf[5],  buf[6])
            verts[base + 2] = Point3f(buf[7],  buf[8],  buf[9])
            verts[base + 3] = Point3f(buf[10], buf[11], buf[12])
            tris[k]         = TriangleFace{Int}(base + 1, base + 2, base + 3)
        end
        return (verts, tris)
    end
end

# ── Core Overhang Analyzer ───────────────────────────────────────────────────

"""
    analyze_overhang(verts, tris; build_dir=Vec3(0,0,1), max_overhang_deg=45.0,
                     severe_overhang_deg=60.0, plate_tol_mm=1.2, max_pct=2.0,
                     verbose=false) → OverhangReport
    analyze_overhang(grid::SparseGrid; kwargs...) → OverhangReport
    analyze_overhang(stl_path::AbstractString; kwargs...) → OverhangReport

Measure unsupported overhang surface area relative to `build_dir` for LPBF /
FDM additive manufacturing.

- `max_overhang_deg`    : maximum self-supporting overhang angle from vertical (default `45°`)
- `severe_overhang_deg` : severe overhang threshold from vertical (default `60°`, i.e. `< 30°` from horizontal)
- `plate_tol_mm`        : faces within this distance of the build plate (`z_min`) are excluded as build-plate contact
- `max_pct`             : pass/fail threshold for `report.passes` (`overhang_pct <= max_pct`)
"""
function analyze_overhang(verts::AbstractVector, tris::AbstractVector;
                          build_dir::Vec3 = Vec3(0f0, 0f0, 1f0),
                          max_overhang_deg::Real = 45.0,
                          severe_overhang_deg::Real = 60.0,
                          plate_tol_mm::Real = 1.2,
                          max_pct::Real = 2.0,
                          verbose::Bool = false)
    bd = normalize(build_dir)
    ntris = length(tris)
    if ntris == 0 || isempty(verts)
        rep = OverhangReport(bd, Float64(max_overhang_deg), Float64(severe_overhang_deg),
                             (0.0, 0.0, 0.0), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0, 0, 0, 0.0, true)
        verbose && println(rep)
        return rep
    end

    # Pass 1: exact bounding box & min/max projection along build_dir
    xmin = Inf32; ymin = Inf32; zmin = Inf32
    xmax = -Inf32; ymax = -Inf32; zmax = -Inf32
    pmin = Inf32; pmax = -Inf32
    bx, by, bz = bd[1], bd[2], bd[3]
    @inbounds for v in verts
        vx, vy, vz = Float32(v[1]), Float32(v[2]), Float32(v[3])
        vx < xmin && (xmin = vx); vx > xmax && (xmax = vx)
        vy < ymin && (ymin = vy); vy > ymax && (ymax = vy)
        vz < zmin && (zmin = vz); vz > zmax && (zmax = vz)
        pr = vx * bx + vy * by + vz * bz
        pr < pmin && (pmin = pr); pr > pmax && (pmax = pr)
    end
    bbox = (Float64(xmax - xmin), Float64(ymax - ymin), Float64(zmax - zmin))

    sin_crit   = Float32(sin(deg2rad(Float64(max_overhang_deg))))
    sin_severe = Float32(sin(deg2rad(Float64(severe_overhang_deg))))
    plate_lim  = pmin + Float32(plate_tol_mm)
    p_span     = max(pmax - pmin, 1f-3)
    nbins      = 32

    # Pass 2: multithreaded triangle area & overhang integration
    nthreads = Threads.maxthreadid()
    t_tot    = zeros(Float64, nthreads)
    t_plt    = zeros(Float64, nthreads)
    t_ov     = zeros(Float64, nthreads)
    t_sev    = zeros(Float64, nthreads)
    t_nov    = zeros(Int, nthreads)
    t_nsev   = zeros(Int, nthreads)
    t_bins   = [zeros(Float64, nbins) for _ in 1:nthreads]

    Threads.@threads :static for k in 1:ntris
        tid = Threads.threadid()
        @inbounds begin
            tri = tris[k]
            v1  = verts[Int(tri[1])]
            v2  = verts[Int(tri[2])]
            v3  = verts[Int(tri[3])]
            e1x = Float32(v2[1] - v1[1]); e1y = Float32(v2[2] - v1[2]); e1z = Float32(v2[3] - v1[3])
            e2x = Float32(v3[1] - v1[1]); e2y = Float32(v3[2] - v1[2]); e2z = Float32(v3[3] - v1[3])
            cx  = e1y * e2z - e1z * e2y
            cy  = e1z * e2x - e1x * e2z
            cz  = e1x * e2y - e1y * e2x
            len = sqrt(cx * cx + cy * cy + cz * cz)
            len > 1f-12 || continue
            area = 0.5 * Float64(len)
            t_tot[tid] += area

            ndb = (cx * bx + cy * by + cz * bz) / len
            if ndb < -sin_crit
                # Centroid projection along build_dir
                pc = ((Float32(v1[1] + v2[1] + v3[1]) * bx +
                       Float32(v1[2] + v2[2] + v3[2]) * by +
                       Float32(v1[3] + v2[3] + v3[3]) * bz) / 3f0)
                if pc <= plate_lim
                    t_plt[tid] += area
                else
                    t_ov[tid]  += area
                    t_nov[tid] += 1
                    bin = clamp(floor(Int, ((pc - pmin) / p_span) * nbins) + 1, 1, nbins)
                    if ndb < -sin_severe
                        t_sev[tid]  += area
                        t_nsev[tid] += 1
                        t_bins[tid][bin] += 2.0 * area
                    else
                        t_bins[tid][bin] += area
                    end
                end
            end
        end
    end

    tot_area = sum(t_tot)
    plt_area = sum(t_plt)
    ov_area  = sum(t_ov)
    sev_area = sum(t_sev)
    n_ov     = sum(t_nov)
    n_sev    = sum(t_nsev)
    bins     = reduce(+, t_bins)

    worst_z = 0.0
    if n_ov > 0
        _, ibest = findmax(bins)
        worst_z = Float64(pmin) + ((ibest - 0.5) / nbins) * Float64(p_span)
    end

    ov_pct  = tot_area > 0.0 ? 100.0 * ov_area  / tot_area : 0.0
    sev_pct = tot_area > 0.0 ? 100.0 * sev_area / tot_area : 0.0
    passes  = ov_pct <= Float64(max_pct)

    rep = OverhangReport(
        bd, Float64(max_overhang_deg), Float64(severe_overhang_deg),
        bbox, tot_area, plt_area, ov_area, sev_area,
        ov_pct, sev_pct, ntris, n_ov, n_sev, worst_z, passes)
    verbose && println(rep)
    rep
end

function analyze_overhang(g::SparseGrid;
                          plate_tol_mm::Real = max(1.5 * Float64(voxel_size(g)), 1.0),
                          kwargs...)
    verts, tris = extract_mesh(g)
    analyze_overhang(verts, tris; plate_tol_mm = plate_tol_mm, kwargs...)
end

function analyze_overhang(stl_path::AbstractString; kwargs...)
    verts, tris = read_binary_stl(stl_path)
    analyze_overhang(verts, tris; kwargs...)
end

# ── Build Orientation Optimizer ──────────────────────────────────────────────

const _DEFAULT_BUILD_DIRS = Vec3[
    Vec3( 0f0,  0f0,  1f0), Vec3( 0f0,  0f0, -1f0),
    Vec3( 1f0,  0f0,  0f0), Vec3(-1f0,  0f0,  0f0),
    Vec3( 0f0,  1f0,  0f0), Vec3( 0f0, -1f0,  0f0),
    normalize(Vec3( 1f0,  0f0,  1f0)), normalize(Vec3(-1f0,  0f0,  1f0)),
    normalize(Vec3( 0f0,  1f0,  1f0)), normalize(Vec3( 0f0, -1f0,  1f0)),
    normalize(Vec3( 1f0,  0f0, -1f0)), normalize(Vec3(-1f0,  0f0, -1f0)),
    normalize(Vec3( 0f0,  1f0, -1f0)), normalize(Vec3( 0f0, -1f0, -1f0)),
]

"""
    find_best_build_orientation(target; candidates=_DEFAULT_BUILD_DIRS,
                                max_overhang_deg=45.0, severe_overhang_deg=60.0,
                                plate_tol_mm=1.2, verbose=false) → NamedTuple

Evaluate `analyze_overhang` across candidate build directions (6 cardinal + 8
45° tilted axes by default) on a `SparseGrid`, `(verts, tris)` tuple, or binary
`.stl` file, returning `(best_dir, best_report, ranked)` sorted by lowest severe
overhang area then lowest total overhang area.
"""
function find_best_build_orientation(verts::AbstractVector, tris::AbstractVector;
                                     candidates::AbstractVector{Vec3} = _DEFAULT_BUILD_DIRS,
                                     max_overhang_deg::Real = 45.0,
                                     severe_overhang_deg::Real = 60.0,
                                     plate_tol_mm::Real = 1.2,
                                     max_pct::Real = 2.0,
                                     verbose::Bool = false)
    reports = [analyze_overhang(verts, tris;
                                build_dir = d,
                                max_overhang_deg = max_overhang_deg,
                                severe_overhang_deg = severe_overhang_deg,
                                plate_tol_mm = plate_tol_mm,
                                max_pct = max_pct,
                                verbose = false) for d in candidates]
    order  = sortperm(reports; by = r -> r.overhang_area_mm2 + 2.0 * r.severe_area_mm2)
    ranked = reports[order]
    best   = ranked[1]
    if verbose
        println("=== Best LPBF Build Orientation (top 3 of $(length(ranked))) ===")
        for i in 1:min(3, length(ranked))
            r = ranked[i]
            @printf("  #%d dir=(%5.2f,%5.2f,%5.2f) | >%.0f°=%5.1f%% (%.1f cm²) | >%.0f°=%5.1f%% (%.1f cm²)\n",
                    i, r.build_dir[1], r.build_dir[2], r.build_dir[3],
                    r.max_overhang_deg, r.overhang_pct, r.overhang_area_mm2 * 1e-2,
                    r.severe_overhang_deg, r.severe_pct, r.severe_area_mm2 * 1e-2)
        end
    end
    (best_dir = best.build_dir, best_report = best, ranked = ranked)
end

function find_best_build_orientation(g::SparseGrid;
                                     plate_tol_mm::Real = max(1.5 * Float64(voxel_size(g)), 1.0),
                                     kwargs...)
    verts, tris = extract_mesh(g)
    find_best_build_orientation(verts, tris; plate_tol_mm = plate_tol_mm, kwargs...)
end

function find_best_build_orientation(stl_path::AbstractString; kwargs...)
    verts, tris = read_binary_stl(stl_path)
    find_best_build_orientation(verts, tris; kwargs...)
end

# ── Build-Volume Envelope Check ──────────────────────────────────────────────

"""
    check_build_volume(bbox_mm::NTuple{3,Real}; machine=:eos_m290) → NamedTuple
    check_build_volume(r::OverhangReport; machine=:eos_m290) → NamedTuple
    check_build_volume(g::SparseGrid; machine=:eos_m290) → NamedTuple

Check whether a part's bounding box fits inside an industrial LPBF build
envelope (allowing XY rotation on the build plate). `machine` may be a key in
`LPBF_MACHINES` (`:eos_m290`, `:eos_m400`, `:slm_280`, `:slm_500`,
`:velo3d_sapphire`) or a custom `(Lx, Ly, Lz)` tuple in mm.
"""
function check_build_volume(bbox_mm::NTuple{3, Real}; machine = :eos_m290)
    env = machine isa Symbol ?
          (haskey(LPBF_MACHINES, machine) ? LPBF_MACHINES[machine] :
           error("Unknown LPBF machine :$machine. Available: $(join(keys(LPBF_MACHINES), ", "))")) :
          (Float64(machine[1]), Float64(machine[2]), Float64(machine[3]))
    lx, ly, lz = Float64(bbox_mm[1]), Float64(bbox_mm[2]), Float64(bbox_mm[3])
    # Allow 90° XY rotation on build plate (keep Z vertical along build axis)
    fits_0  = (lx <= env[1] && ly <= env[2] && lz <= env[3])
    fits_90 = (ly <= env[1] && lx <= env[2] && lz <= env[3])
    fits    = fits_0 || fits_90
    m0  = (env[1] - lx, env[2] - ly, env[3] - lz)
    m90 = (env[1] - ly, env[2] - lx, env[3] - lz)
    margin = minimum(m0) >= minimum(m90) ? m0 : m90
    (fits = fits, machine = machine, envelope_mm = env, bbox_mm = (lx, ly, lz), margin_mm = margin)
end

check_build_volume(r::OverhangReport; machine = :eos_m290) =
    check_build_volume(r.bbox_mm; machine = machine)

function check_build_volume(g::SparseGrid; machine = :eos_m290)
    bmin, bmax = sparse_bbox(g)
    d = bmax - bmin
    check_build_volume((Float64(d[1]), Float64(d[2]), Float64(d[3])); machine = machine)
end

# ── ParaView Overhang Heatmap Export (.vtu) ──────────────────────────────────

"""
    export_overhang_vtk(verts, tris, filename; build_dir=Vec3(0,0,1),
                        max_overhang_deg=45.0, severe_overhang_deg=60.0,
                        plate_tol_mm=1.2) → OverhangReport
    export_overhang_vtk(grid::SparseGrid, filename; kwargs...) → OverhangReport
    export_overhang_vtk(stl_path::AbstractString, filename; kwargs...) → OverhangReport

Export a `.vtu` mesh with per-triangle cell fields `overhang_deg` (`0°`–`90°`)
and `overhang_class` (`0`=OK/plate, `1`=moderate `>45°`, `2`=severe `>60°`)
for interactive inspection in ParaView.
"""
function export_overhang_vtk(verts::AbstractVector, tris::AbstractVector, filename::String;
                             build_dir::Vec3 = Vec3(0f0, 0f0, 1f0),
                             max_overhang_deg::Real = 45.0,
                             severe_overhang_deg::Real = 60.0,
                             plate_tol_mm::Real = 1.2,
                             max_pct::Real = 2.0)
    mkpath(dirname(abspath(filename)))
    bd = normalize(build_dir)
    bx, by, bz = bd[1], bd[2], bd[3]
    npts  = length(verts)
    ntris = length(tris)

    pts = Matrix{Float32}(undef, 3, npts)
    pmin = Inf32
    @inbounds for i in 1:npts
        v = verts[i]
        vx, vy, vz = Float32(v[1]), Float32(v[2]), Float32(v[3])
        pts[1, i] = vx; pts[2, i] = vy; pts[3, i] = vz
        pr = vx * bx + vy * by + vz * bz
        pr < pmin && (pmin = pr)
    end
    plate_lim = pmin + Float32(plate_tol_mm)
    crit_f    = Float32(max_overhang_deg)
    sev_f     = Float32(severe_overhang_deg)

    cells   = Vector{MeshCell{VTKCellTypes.VTKCellType, Tuple{Int, Int, Int}}}(undef, ntris)
    ov_deg  = Vector{Float32}(undef, ntris)
    ov_cls  = Vector{UInt8}(undef, ntris)

    @inbounds for k in 1:ntris
        tri = tris[k]
        i1, i2, i3 = Int(tri[1]), Int(tri[2]), Int(tri[3])
        cells[k] = MeshCell(VTKCellTypes.VTK_TRIANGLE, (i1, i2, i3))
        v1 = verts[i1]; v2 = verts[i2]; v3 = verts[i3]
        e1x = Float32(v2[1] - v1[1]); e1y = Float32(v2[2] - v1[2]); e1z = Float32(v2[3] - v1[3])
        e2x = Float32(v3[1] - v1[1]); e2y = Float32(v3[2] - v1[2]); e2z = Float32(v3[3] - v1[3])
        cx = e1y * e2z - e1z * e2y
        cy = e1z * e2x - e1x * e2z
        cz = e1x * e2y - e1y * e2x
        len = sqrt(cx * cx + cy * cy + cz * cz)
        if len > 1f-12
            ndb = (cx * bx + cy * by + cz * bz) / len
            pc  = ((Float32(v1[1] + v2[1] + v3[1]) * bx +
                    Float32(v1[2] + v2[2] + v3[2]) * by +
                    Float32(v1[3] + v2[3] + v3[3]) * bz) / 3f0)
            if ndb < 0f0 && pc > plate_lim
                ang = rad2deg(asin(clamp(-ndb, 0f0, 1f0)))
                ov_deg[k] = ang
                ov_cls[k] = ang > sev_f ? UInt8(2) : (ang > crit_f ? UInt8(1) : UInt8(0))
            else
                ov_deg[k] = 0f0
                ov_cls[k] = UInt8(0)
            end
        else
            ov_deg[k] = 0f0
            ov_cls[k] = UInt8(0)
        end
    end

    base = endswith(filename, ".vtu") ? filename[1:end-4] : filename
    vtk_grid(base, pts, cells) do vtk
        vtk["overhang_deg",   VTKCellData()] = ov_deg
        vtk["overhang_class", VTKCellData()] = ov_cls
    end
    println("DFM VTK : $base.vtu  ($npts vertices, $ntris faces)")
    analyze_overhang(verts, tris;
                     build_dir = bd,
                     max_overhang_deg = max_overhang_deg,
                     severe_overhang_deg = severe_overhang_deg,
                     plate_tol_mm = plate_tol_mm,
                     max_pct = max_pct)
end

function export_overhang_vtk(g::SparseGrid, filename::String;
                             plate_tol_mm::Real = max(1.5 * Float64(voxel_size(g)), 1.0),
                             kwargs...)
    verts, tris = extract_mesh(g)
    export_overhang_vtk(verts, tris, filename; plate_tol_mm = plate_tol_mm, kwargs...)
end

function export_overhang_vtk(stl_path::AbstractString, filename::String; kwargs...)
    verts, tris = read_binary_stl(stl_path)
    export_overhang_vtk(verts, tris, filename; kwargs...)
end
