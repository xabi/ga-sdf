# ============================================================
#  cem_heat_exchanger.jl — CEM Shell-and-tube Heat Exchanger
#
#  Computational Engineering Model inspired by LEAP71 ShapeKernel.
#  Geometry is *derived* from functional requirements, not chosen manually.
#
#  Usage:
#    include("cem_heat_exchanger.jl")
#    render_hx(5000, 1e-4, 50_000, 150)  # 5 kW, 0.1 L/s, ΔP<50 kPa, L=150 mm
#
#  Standalone file — does not depend on ga-sdf-3d.jl.
#
#  Dependencies:
#    pkg> add LinearAlgebra StaticArrays Meshing GeometryBasics FileIO MeshIO
#    pkg> add CUDA    # optional
#    pkg> add Metal   # optional
# ============================================================

include(joinpath(@__DIR__, "..", "src", "voxelizer.jl"))    # → ga_sdf.jl + gpu_backend.jl

using Meshing
using GeometryBasics
using FileIO
using MeshIO
using Printf

# ─────────────────────────────────────────────────────────────
# 1. FLUID PROPERTIES — water at ~60°C
# ─────────────────────────────────────────────────────────────

const ρ_W  = 983.2    # kg/m³     density
const μ_W  = 4.67e-4  # Pa·s      dynamic viscosity
const k_W  = 0.654    # W/(m·K)   thermal conductivity
const Pr_W = 2.98     #           Prandtl number
const cp_W = 4185.0   # J/(kg·K)  specific heat capacity

# ─────────────────────────────────────────────────────────────
# 2. PHYSICS → GEOMETRY
# ─────────────────────────────────────────────────────────────

"""
    dittus_boelter(Re, Pr, k, D) → h [W/(m²·K)]

Dittus-Boelter convective heat transfer coefficient (heating case).
Valid for turbulent flow (Re > 10 000) and Pr ∈ [0.6, 160].
"""
dittus_boelter(Re, Pr, k, D) = 0.023 * Re^0.8 * Pr^0.4 * k / D

"""
    hex_layout(n, pitch_mm) → Vector{Vec3}

XY positions of `n` tube centres in hexagonal close-pack, in mm.
Sorted by distance from the bundle axis; z = 0 for all points.
"""
function hex_layout(n::Int, pitch_mm::Float32)
    pts = Vec3[]
    r   = ceil(Int, sqrt(n) + 2)
    for i in -r:r, j in -r:r
        x = Float32(pitch_mm * (i + 0.5 * j))
        y = Float32(pitch_mm * (sqrt(3.0) / 2.0 * j))
        push!(pts, Vec3(x, y, 0f0))
    end
    sort!(pts, by = p -> p[1]^2 + p[2]^2)
    return pts[1:n]
end

"""
    size_hx(Q_W, flow_m3s, dp_max_Pa, length_mm; dT_lm=40, wall_t=0.5) → NamedTuple

Derive shell-and-tube heat exchanger geometry from functional requirements.

**Inputs** (SI units):
- `Q_W`       : required thermal load [W]
- `flow_m3s`  : total volumetric flow [m³/s]
- `dp_max_Pa` : maximum allowable pressure drop [Pa]
- `length_mm` : tube length [mm]
- `dT_lm`     : log-mean temperature difference [K]
- `wall_t`    : tube wall thickness [mm]

**Returns** a NamedTuple with mm-scale geometry fields for SDF assembly,
plus physics summary fields for the sizing report.
"""
function size_hx(Q_W, flow_m3s, dp_max_Pa, length_mm;
                 dT_lm::Float64 = 40.0,
                 wall_t::Float64 = 0.5)

    # — SI reference sizing with D_i = 4 mm hypothesis —
    D_i = 4e-3                      # m — initial inner diameter
    D_o = D_i + 2 * wall_t * 1e-3  # m — outer diameter
    L   = length_mm * 1e-3          # m

    A  = π * (D_i / 2)^2
    v  = flow_m3s / A               # flow velocity [m/s]
    Re = ρ_W * v * D_i / μ_W

    # Pressure drop — Darcy-Weisbach, Blasius friction (turbulent)
    f_bl     = 0.316 * Re^(-0.25)
    Δp_1tube = f_bl * (L / D_i) * (ρ_W * v^2 / 2)
    n_tubes_dp = Int(ceil(Δp_1tube / dp_max_Pa))

    # Heat transfer — Dittus-Boelter
    h      = dittus_boelter(Re, Pr_W, k_W, D_i)
    Q_1t   = h * π * D_i * L * dT_lm
    n_tubes_Q = Int(ceil(Q_W / Q_1t))

    n_tubes = max(n_tubes_dp, n_tubes_Q, 1)

    # — Geometry in mm (for SDF) —
    D_i_mm  = Float32(D_i * 1e3)
    D_o_mm  = Float32(D_o * 1e3)
    pitch   = Float32(1.25f0 * D_o_mm)           # standard pitch = 1.25 × OD
    centers = hex_layout(n_tubes, pitch)
    R_bundle = n_tubes == 1 ? 0f0 :
               maximum(sqrt(c[1]^2 + c[2]^2) for c in centers)
    R_bundle += pitch / 2f0
    R_shell   = R_bundle + 2f0 * D_o_mm          # 2-tube-diameter clearance

    # — Baffles (shell-side flow enhancement) —
    # Baffle spacing ≈ 0.4 × D_shell is a standard industrial starting point.
    D_shell_mm = 2f0 * R_shell
    B_spacing  = D_shell_mm * 0.4f0
    n_baffles  = max(1, round(Int, Float32(length_mm) / B_spacing) - 1)

    # — Nozzle sizing from shell-side flow (same fluid, target velocity ~1 m/s) —
    v_noz     = 1.0                              # m/s
    r_noz_m   = sqrt(flow_m3s / (π * v_noz))    # m
    r_noz_mm  = Float32(max(r_noz_m * 1e3, 3.0))  # mm, minimum 3 mm
    noz_len   = 3f0 * 2f0 * r_noz_mm            # length = 3 × outer diameter

    (n_tubes     = n_tubes,
     D_i         = D_i_mm,
     D_o         = D_o_mm,
     L           = Float32(length_mm),
     pitch       = pitch,
     R_shell     = R_shell,
     wall_t      = Float32(wall_t),
     tube_centers = centers,
     n_baffles   = n_baffles,
     baffle_cut  = 0.25f0,
     r_nozzle    = r_noz_mm,
     nozzle_len  = noz_len,
     # physics summary
     Re          = Re,
     v_tube      = v,
     h           = h,
     Δp_1tube    = Δp_1tube,
     Q_1tube     = Q_1t,
     n_tubes_dp  = n_tubes_dp,
     n_tubes_Q   = n_tubes_Q)
end

# ─────────────────────────────────────────────────────────────
# 3. SDF ASSEMBLY
# ─────────────────────────────────────────────────────────────

"""Hollow cylindrical shell : outer radius R_shell, wall thickness wall_t [mm]."""
function hx_shell(p::Vec3, R_shell::Float32, L::Float32, wall_t::Float32)
    outer = sdf_cylinder(p, R_shell, L / 2f0)
    inner = sdf_cylinder(p, R_shell - wall_t, L / 2f0)
    sdf_subtract(outer, inner)
end

"""Single hollow tube centred at XY position `center` (z-component ignored)."""
function hx_tube(p::Vec3, center::Vec3, r_i::Float32, r_o::Float32, L::Float32)
    lp    = p - Vec3(center[1], center[2], 0f0)
    outer = sdf_cylinder(lp, r_o, L / 2f0)
    inner = sdf_cylinder(lp, r_i, L / 2f0)
    sdf_subtract(outer, inner)
end

"""Tube bundle : union of all N hollow tubes."""
function hx_tubes(p::Vec3, centers::Vector{Vec3}, r_i::Float32, r_o::Float32, L::Float32)
    sdfs = Float32[hx_tube(p, c, r_i, r_o, L) for c in centers]
    sdf_union(sdfs)
end

"""
    hx_tubesheet(p, R_shell, L, wall_t, tube_centers, r_i) → Float32

Flat circular tube sheets at each end of the shell.
Each sheet is a solid disk with the tube bore holes subtracted,
so the tube openings are visible from outside.
"""
function hx_tubesheet(p::Vec3, R_shell::Float32, L::Float32, wall_t::Float32,
                      tube_centers::Vector{Vec3}, r_i::Float32)
    t = wall_t * 4f0    # sheet thickness

    function one_sheet(plocal::Vec3)
        d = sdf_cylinder(plocal, R_shell, t / 2f0)
        for c in tube_centers
            hole = sdf_cylinder(plocal - Vec3(c[1], c[2], 0f0), r_i, t / 2f0 + 0.5f0)
            d    = sdf_subtract(d, hole)
        end
        d
    end

    sdf_union(
        one_sheet(p - Vec3(0f0, 0f0,  L / 2f0 + t / 2f0)),   # front
        one_sheet(p + Vec3(0f0, 0f0,  L / 2f0 + t / 2f0)),   # back
    )
end

"""
Single baffle plate at axial position `z_pos`.
Disk of radius 0.97 × R_shell (small clearance) with a segment cut away.
`cut_frac = 0.25` removes 25 % of the shell diameter.
`flip` alternates the cut between top and bottom.
"""
function hx_baffle(p::Vec3, z_pos::Float32, R_shell::Float32, wall_t::Float32,
                   cut_frac::Float32, flip::Bool)
    lp   = p - Vec3(0f0, 0f0, z_pos)
    t    = wall_t * 2f0                          # plate thickness = 2 × wall_t
    disk = sdf_cylinder(lp, R_shell * 0.97f0, t / 2f0)
    # Distance from centre to the cut boundary (measured along Y)
    cut_h   = R_shell * (1f0 - 2f0 * cut_frac)  # e.g. 0.5 R for 25 % cut
    sign_y  = flip ? -1f0 : 1f0
    cut_sdf = sign_y * lp[2] - cut_h            # > 0 in the region to remove
    sdf_subtract(disk, cut_sdf)
end

"""All `n_baffles` baffles evenly spaced along the tube length, cuts alternating."""
function hx_baffles(p::Vec3, L::Float32, R_shell::Float32, wall_t::Float32,
                    n_baffles::Int, cut_frac::Float32)
    spacing = L / Float32(n_baffles + 1)
    sdfs = Float32[
        hx_baffle(p, -L/2f0 + Float32(i)*spacing, R_shell, wall_t,
                  cut_frac, iseven(i))
        for i in 1:n_baffles
    ]
    sdf_union(sdfs)
end

"""
Bore cylinder punching radially through the shell wall at `(z_pos, angle)`.
Used to subtract from the shell so the nozzle has an open passage.
"""
function hx_nozzle_bore(p::Vec3, z_pos::Float32, R_shell::Float32,
                        r_bore::Float32, angle::Float32, wall_t::Float32)
    nx = Float32(cos(angle)); ny = Float32(sin(angle))
    # Motor: origin at shell mid-wall, pointing radially outward
    M  = Motor(Vec3(R_shell * nx, R_shell * ny, z_pos), Vec3(nx, ny, 0f0))
    lp = motor_to_local(M, p)
    sdf_cylinder(lp, r_bore, wall_t * 1.5f0)    # depth = 1.5 × wall_t
end

"""
Hollow nozzle stub protruding from the shell at `(z_pos, angle)`.
Uses a Motor to orient the cylinder radially outward — no manual trig.
"""
function hx_nozzle(p::Vec3, z_pos::Float32, R_shell::Float32,
                   r_noz::Float32, len::Float32, angle::Float32, wall_t::Float32)
    nx = Float32(cos(angle)); ny = Float32(sin(angle))
    dir    = Vec3(nx, ny, 0f0)
    origin = Vec3((R_shell + len/2f0)*nx, (R_shell + len/2f0)*ny, z_pos)
    M  = Motor(origin, dir)
    lp = motor_to_local(M, p)
    outer = sdf_cylinder(lp, r_noz,          len / 2f0)
    inner = sdf_cylinder(lp, r_noz - wall_t, len / 2f0 + wall_t)  # bore into shell
    sdf_subtract(outer, inner)
end

"""
    hx_scene(params) → (p::Vec3 → Float32)

Full heat exchanger SDF :
- hollow cylindrical shell with nozzle bores subtracted
- tube bundle extended to protrude beyond the tube sheets
- flat tube sheets with bore holes
- baffle plates (alternating cut, evenly spaced)
- inlet nozzle (z = −L/4, angle 0°) and outlet nozzle (z = +L/4, angle 180°)
"""
function hx_scene(params)
    r_i  = params.D_i / 2f0
    r_o  = params.D_o / 2f0
    L    = params.L
    Rs   = params.R_shell
    wt   = params.wall_t
    r_n  = params.r_nozzle
    nzl  = params.nozzle_len

    sheet_t  = wt * 4f0
    stub_len = params.D_o * 3f0
    L_tubes  = L + 2f0 * (sheet_t + stub_len)

    p -> begin
        # Shell with nozzle bores subtracted so the passages are open
        sh = hx_shell(p, Rs, L, wt)
        sh = sdf_subtract(sh, hx_nozzle_bore(p, -L/4f0, Rs, r_n - wt, 0f0,       wt))
        sh = sdf_subtract(sh, hx_nozzle_bore(p,  L/4f0, Rs, r_n - wt, Float32(π), wt))

        sdf_union(Float32[
            sh,
            hx_tubes(p,     params.tube_centers, r_i, r_o, L_tubes),
            hx_tubesheet(p, Rs, L, wt, params.tube_centers, r_i),
            hx_baffles(p,   L, Rs, wt, params.n_baffles, params.baffle_cut),
            hx_nozzle(p, -L/4f0, Rs, r_n, nzl, 0f0,       wt),
            hx_nozzle(p,  L/4f0, Rs, r_n, nzl, Float32(π), wt),
        ])
    end
end

# ─────────────────────────────────────────────────────────────
# LOCAL PIPELINE (standalone — no dependency on ga-sdf-3d.jl)
# ─────────────────────────────────────────────────────────────

function _export_stl(grid, xs, ys, zs, filename::String)
    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = GeometryBasics.Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris]
    )
    save(filename, mesh)
    println("STL exported : $filename  ($(length(coordinates(mesh))) vertices, $(length(faces(mesh))) faces)")
end

function _run_pipeline(scene_fn, output::String;
                       bbox_min::Vec3, bbox_max::Vec3,
                       resolution::Float32, use_gpu::Bool,
                       tolerance::Float32=0f0)
    println("\n=== SDF → Voxels → Marching Cubes → STL ===")
    println("Volume     : $bbox_min → $bbox_max mm")
    println("Resolution : $resolution mm")
    tolerance != 0f0 && @printf("Tolerance  : %+.3f mm\n", tolerance)
    t0 = time()
    grid, xs, ys, zs = voxelize(scene_fn, bbox_min, bbox_max, resolution; use_gpu=use_gpu)
    println("Voxelization   : $(round(time()-t0, digits=2))s")
    tolerance != 0f0 && (grid = offset(grid, tolerance))
    t1 = time()
    _export_stl(grid, xs, ys, zs, output)
    println("Marching Cubes : $(round(time()-t1, digits=2))s")
    println("Total          : $(round(time()-t0, digits=2))s")
end

# ─────────────────────────────────────────────────────────────
# 4. CEM ENTRY POINT
# ─────────────────────────────────────────────────────────────

"""
    render_hx(Q_W, flow_m3s, dp_max_Pa, length_mm; kwargs...)

Full CEM pipeline: functional requirements → thermal sizing → SDF → STL.

**Functional inputs:**
- `Q_W`       : thermal load [W]
- `flow_m3s`  : total volumetric flow [m³/s]
- `dp_max_Pa` : maximum pressure drop [Pa]
- `length_mm` : tube length [mm]

**Options:**
- `resolution` : voxel step [mm]  (default 0.3)
- `output`     : STL filename     (default "hx.stl")
- `use_gpu`    : GPU acceleration (default true)
- `dT_lm`      : log-mean ΔT [K]  (default 40)

**Example:**
```julia
render_hx(5000, 1e-4, 50_000, 150)
```
"""
function render_hx(Q_W, flow_m3s, dp_max_Pa, length_mm;
                   resolution    = 0.3,
                   output        = "hx.stl",
                   use_gpu       = true,
                   dT_lm         = 40.0,
                   tolerance_mm  = 0.0)

    params = size_hx(Float64(Q_W), Float64(flow_m3s),
                     Float64(dp_max_Pa), Float64(length_mm);
                     dT_lm = Float64(dT_lm))

    # ── Sizing report ──────────────────────────────────────────
    println("\n╔══════════════════════════════════════════╗")
    println(  "║  Shell-and-tube HX  —  Sizing Report    ║")
    println(  "╚══════════════════════════════════════════╝")
    println("  ── Requirements ────────────────────────")
    @printf("  Thermal load    Q    : %8.0f W\n",   Q_W)
    @printf("  Flow rate       V̇   : %8.2e m³/s\n", flow_m3s)
    @printf("  Max pressure drop    : %8.0f Pa\n",   dp_max_Pa)
    @printf("  Tube length     L    : %8.0f mm\n",   length_mm)
    println("  ── Per-tube Physics ────────────────────")
    regime = params.Re > 4000 ? "turbulent" :
             params.Re > 2300 ? "transitional" : "laminar"
    @printf("  Reynolds number Re   : %8.0f  [%s]\n", params.Re, regime)
    @printf("  Flow velocity   v    : %8.3f m/s\n",   params.v_tube)
    @printf("  Conv. coeff.    h    : %8.0f W/(m²·K)\n", params.h)
    @printf("  ΔP  (1 tube)         : %8.0f Pa\n",   params.Δp_1tube)
    @printf("  Q   (1 tube)         : %8.1f W\n",    params.Q_1tube)
    println("  ── Sizing Decision ─────────────────────")
    @printf("  n_tubes  (ΔP limit)  : %d\n", params.n_tubes_dp)
    @printf("  n_tubes  (Q  limit)  : %d\n", params.n_tubes_Q)
    constraint = params.n_tubes_dp >= params.n_tubes_Q ? "ΔP-limited" : "Q-limited"
    @printf("  n_tubes  (final)     : %d  [%s]\n", params.n_tubes, constraint)
    println("  ── Geometry ────────────────────────────")
    @printf("  D_i / D_o            : %.1f / %.1f mm\n", params.D_i, params.D_o)
    @printf("  Tube pitch           : %.2f mm\n",    params.pitch)
    @printf("  Shell radius         : %.1f mm\n",    params.R_shell)
    println("  ── Baffles & Nozzles ───────────────────")
    @printf("  Baffles              : %d  (cut %.0f%%)\n", params.n_baffles,
                                                            params.baffle_cut * 100)
    @printf("  Nozzle radius        : %.1f mm\n",    params.r_nozzle)
    @printf("  Nozzle length        : %.1f mm\n",    params.nozzle_len)
    println()

    # ── SDF → STL ─────────────────────────────────────────────
    fn       = hx_scene(params)
    sheet_t  = params.wall_t * 4f0
    stub_len = params.D_o * 3f0
    Lh       = params.L / 2f0 + sheet_t + stub_len + 3f0
    # Bounding box must cover nozzle protrusions in XY
    margin   = params.R_shell + params.nozzle_len + 5f0

    _run_pipeline(fn, output;
        bbox_min   = Vec3(-margin, -margin, -Lh),
        bbox_max   = Vec3( margin,  margin,  Lh),
        resolution = Float32(resolution),
        use_gpu    = use_gpu,
        tolerance  = Float32(tolerance_mm))
end
