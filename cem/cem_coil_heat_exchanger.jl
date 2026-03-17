# ============================================================
#  cem_coil_heat_exchanger.jl — CEM Helical Coil Heat Exchanger
#
#  Computational Engineering Model inspired by LEAP71 ShapeKernel.
#  Coil geometry is *derived* from functional requirements — not chosen manually.
#
#  Usage:
#    include("cem_coil_heat_exchanger.jl")
#    render_coil(5000, 1e-4, 50_000)      # 5 kW, 0.1 L/s, ΔP < 50 kPa
#
#  Standalone file — does not depend on cem_heat_exchanger.jl.
#
#  Dependencies:
#    pkg> add LinearAlgebra StaticArrays Meshing GeometryBasics FileIO MeshIO
#    pkg> add CUDA    # optional — NVIDIA GPU acceleration
#    pkg> add Metal   # optional — Apple Silicon / AMD Mac
# ============================================================

include(joinpath(@__DIR__, "..", "src", "voxelizer.jl"))   # → ga_sdf.jl + gpu_backend.jl

using Meshing
using GeometryBasics
using FileIO
using MeshIO
using Printf

# ─────────────────────────────────────────────────────────────
# 2. PHYSICS → GEOMETRY
# ─────────────────────────────────────────────────────────────

"""
    size_coil(Q_W, flow_m3s, dp_max_Pa; kwargs...) → NamedTuple

Derive helical coil heat exchanger geometry from functional requirements.

**Inputs (SI):**
- `Q_W`       : required thermal load [W]
- `flow_m3s`  : volumetric flow through the tube [m³/s]
- `dp_max_Pa` : maximum allowable pressure drop [Pa]

**Options:**
- `D_coil_mm` : coil centre-line diameter [mm]  (default 80)
- `D_i_mm`    : tube inner diameter [mm]         (default 8)
- `wall_t_mm` : tube wall thickness [mm]         (default 0.5)
- `dT_lm`     : log-mean temperature difference [K] (default 40)

**Physics model:**
- Dittus-Boelter baseline + Seban-McLaughlin coil-curvature correction
  for both Nusselt number and friction factor.
- `η_Nu = 1 + 3.5 κ`,  `η_f = 1 + 3.5 √κ`  where `κ = D_i / D_coil`.

**Returns** a NamedTuple with mm-scale geometry fields and physics summary.
"""
function size_coil(Q_W, flow_m3s, dp_max_Pa;
                   D_coil_mm = 80.0,
                   D_i_mm    = 8.0,
                   wall_t_mm = 0.5,
                   dT_lm     = 40.0)

    # ── Fluid properties — water at ~60°C ──────────────────────
    ρ = 983.2;  μ = 4.67e-4;  k = 0.654;  Pr = 2.98

    # ── Tube geometry ───────────────────────────────────────────
    D_i    = D_i_mm   * 1e-3            # m
    D_o    = D_i + 2 * wall_t_mm * 1e-3
    R_coil = D_coil_mm / 2 * 1e-3      # coil centreline radius [m]

    A  = π * (D_i / 2)^2
    v  = flow_m3s / A
    Re = ρ * v * D_i / μ

    Re < 10_000 && @warn "Re=$(round(Int,Re)) < 10 000 — Dittus-Boelter may be inaccurate"

    # ── Dean number & curvature enhancement ─────────────────────
    κ    = D_i / (2 * R_coil)          # curvature ratio
    De   = Re * sqrt(κ)
    η_Nu = 1.0 + 3.5 * κ              # Nusselt enhancement (Seban-McLaughlin)
    η_f  = 1.0 + 3.5 * sqrt(κ)        # friction enhancement

    # ── Heat transfer → required tube length ────────────────────
    h_straight = 0.023 * Re^0.8 * Pr^0.4 * k / D_i   # Dittus-Boelter [W/(m²·K)]
    h_coil     = h_straight * η_Nu

    A_req     = Q_W / (h_coil * dT_lm)    # heat transfer area [m²]
    L_tube_Q  = A_req / (π * D_i)          # tube length for heat transfer [m]
    n_turns_Q = L_tube_Q / (2π * R_coil)

    # ── Pressure drop → maximum tube length ─────────────────────
    f_straight = 0.316 * Re^(-0.25)        # Blasius friction factor
    f_coil     = f_straight * η_f
    Δp_per_m   = f_coil * (ρ * v^2 / 2) / D_i   # [Pa/m]
    L_max_dp   = dp_max_Pa / Δp_per_m
    n_turns_dp = L_max_dp / (2π * R_coil)

    # ── Design choice: minimum turns for heat transfer ───────────
    n_turns   = max(1, Int(ceil(n_turns_Q)))
    L_actual  = n_turns * 2π * R_coil
    Δp_actual = f_coil * (L_actual / D_i) * (ρ * v^2 / 2)

    # ── Geometry in mm (for SDF) ─────────────────────────────────
    D_i_f     = Float32(D_i_mm)
    D_o_f     = Float32(D_o * 1e3)
    R_coil_f  = Float32(R_coil * 1e3)
    wt_f      = Float32(wall_t_mm)
    pitch_f   = D_o_f + 2f0                        # 2 mm gap between turns
    H_coil_f  = Float32(n_turns) * pitch_f

    R_shell_f = R_coil_f + D_o_f / 2f0 + max(2f0 * D_o_f, 5f0)   # 2-tube clearance
    L_shell_f = H_coil_f + 4f0 * D_o_f                            # top/bottom clearance

    # ── Shell-side nozzle: target ~1 m/s ────────────────────────
    r_noz_m   = sqrt(flow_m3s / (π * 1.0))
    r_noz_f   = Float32(max(r_noz_m * 1e3, 3.0))
    noz_len_f = 3f0 * 2f0 * r_noz_f

    # ── Tube exit angle at the top (θ = 0 for integer n_turns) ──
    θ_exit_f  = Float32(mod(2π * n_turns, 2π))

    (n_turns    = n_turns,
     D_i        = D_i_f,
     D_o        = D_o_f,
     R_coil     = R_coil_f,
     pitch      = pitch_f,
     H_coil     = H_coil_f,
     R_shell    = R_shell_f,
     L_shell    = L_shell_f,
     wall_t     = wt_f,
     r_nozzle   = r_noz_f,
     nozzle_len = noz_len_f,
     θ_exit     = θ_exit_f,
     # physics summary
     Re         = Re,
     De         = De,
     v_tube     = v,
     h_coil     = h_coil,
     η_Nu       = η_Nu,
     Δp_actual  = Δp_actual,
     n_turns_Q  = n_turns_Q,
     n_turns_dp = n_turns_dp)
end

# ─────────────────────────────────────────────────────────────
# 3. SDF ASSEMBLY
# ─────────────────────────────────────────────────────────────

"""Hollow cylindrical shell (open ends — closed by `coil_end_disk`)."""
function coil_shell(p::Vec3, R_shell::Float32, L_shell::Float32, wall_t::Float32)
    outer = sdf_cylinder(p, R_shell, L_shell / 2f0)
    inner = sdf_cylinder(p, R_shell - wall_t, L_shell / 2f0)
    sdf_subtract(outer, inner)
end

"""
Hollow helical coil tube.
`sdf_subtract(outer_helix, inner_helix)` gives the tube wall:
the region inside the outer radius and outside the inner radius.
"""
function coil_tube(p::Vec3, R_coil::Float32, r_i::Float32, r_o::Float32,
                   pitch::Float32, n_turns::Int)
    n_f   = Float32(n_turns)
    outer = sdf_helix(p, R_coil, r_o, pitch, n_f)
    inner = sdf_helix(p, R_coil, r_i, pitch, n_f)
    sdf_subtract(outer, inner)
end

"""
Flat end disk (solid) closing one end of the shell.
A bore of radius `r_bore` is cut at `(R_coil·cos θ, R_coil·sin θ)`
for the tube pass-through.
"""
function coil_end_disk(p::Vec3, R_shell::Float32, z_center::Float32, wall_t::Float32,
                       R_coil::Float32, r_bore::Float32, θ_bore::Float32)
    t  = wall_t * 4f0
    lp = p - Vec3(0f0, 0f0, z_center)
    disk = sdf_cylinder(lp, R_shell, t / 2f0)
    bx   = R_coil * Float32(cos(θ_bore))
    by   = R_coil * Float32(sin(θ_bore))
    bore = sdf_cylinder(lp - Vec3(bx, by, 0f0), r_bore, t / 2f0 + 0.5f0)
    sdf_subtract(disk, bore)
end

"""
Hollow tube-side connector stub extending axially from an end disk.
`z0` is the outer face of the end disk; the stub extends `len` mm beyond it.
`upward=true` → points in +Z; `upward=false` → points in −Z.
"""
function coil_connector(p::Vec3, R_coil::Float32, θ::Float32, z0::Float32,
                        r_i::Float32, r_o::Float32, wall_t::Float32,
                        len::Float32, upward::Bool)
    dir_z  = upward ? 1f0 : -1f0
    x0     = R_coil * Float32(cos(θ))
    y0     = R_coil * Float32(sin(θ))
    origin = Vec3(x0, y0, z0 + dir_z * len / 2f0)
    M  = Motor(origin, Vec3(0f0, 0f0, dir_z))
    lp = motor_to_local(M, p)
    outer = sdf_cylinder(lp, r_o,          len / 2f0)
    inner = sdf_cylinder(lp, r_i, len / 2f0 + wall_t)   # bore extends into disk
    sdf_subtract(outer, inner)
end

"""Bore punched radially through the shell wall for a shell-side nozzle."""
function coil_nozzle_bore(p::Vec3, z_pos::Float32, R_shell::Float32,
                          r_bore::Float32, angle::Float32, wall_t::Float32)
    nx = Float32(cos(angle)); ny = Float32(sin(angle))
    M  = Motor(Vec3(R_shell * nx, R_shell * ny, z_pos), Vec3(nx, ny, 0f0))
    lp = motor_to_local(M, p)
    sdf_cylinder(lp, r_bore, wall_t * 1.5f0)
end

"""Hollow radial nozzle stub on the shell (shell-side inlet or outlet)."""
function coil_nozzle(p::Vec3, z_pos::Float32, R_shell::Float32,
                     r_noz::Float32, len::Float32, angle::Float32, wall_t::Float32)
    nx = Float32(cos(angle)); ny = Float32(sin(angle))
    dir    = Vec3(nx, ny, 0f0)
    origin = Vec3((R_shell + len / 2f0) * nx, (R_shell + len / 2f0) * ny, z_pos)
    M  = Motor(origin, dir)
    lp = motor_to_local(M, p)
    outer = sdf_cylinder(lp, r_noz,          len / 2f0)
    inner = sdf_cylinder(lp, r_noz - wall_t, len / 2f0 + wall_t)
    sdf_subtract(outer, inner)
end

"""
    coil_scene(params) → (p::Vec3 → Float32)

Full helical coil HX SDF.  Components:
- Hollow cylindrical shell with shell-side nozzle bores subtracted
- Hollow helical coil tube (wall = outer helix − inner helix)
- Bottom end disk (tube enters at θ = 0)
- Top end disk (tube exits at θ = θ_exit)
- Tube-side inlet connector (downward stub at bottom)
- Tube-side outlet connector (upward stub at top)
- Shell-side inlet nozzle  (z = +L_shell/4, angle 0°)
- Shell-side outlet nozzle (z = −L_shell/4, angle 180°)
"""
function coil_scene(params)
    r_i  = params.D_i / 2f0
    r_o  = params.D_o / 2f0
    Rc   = params.R_coil
    Rs   = params.R_shell
    Ls   = params.L_shell
    wt   = params.wall_t
    n    = params.n_turns
    pt   = params.pitch
    r_n  = params.r_nozzle
    nzl  = params.nozzle_len
    θ_top = params.θ_exit    # tube exit angle at top cap

    cap_t    = wt * 4f0
    stub_len = r_o * 10f0   # connector = 5 tube outer diameters

    # end disk centres (just outside the shell extent)
    z_bot_disk = -Ls / 2f0 - cap_t / 2f0
    z_top_disk =  Ls / 2f0 + cap_t / 2f0

    # connector starts at outer face of each disk
    z_bot_outer = z_bot_disk - cap_t / 2f0
    z_top_outer = z_top_disk + cap_t / 2f0

    r_bore = r_o + 0.2f0    # bore slightly larger than tube OD

    p -> begin
        # Shell with shell-side nozzle bores removed
        sh = coil_shell(p, Rs, Ls, wt)
        sh = sdf_subtract(sh, coil_nozzle_bore(p,  Ls/4f0, Rs, r_n - wt, 0f0,       wt))
        sh = sdf_subtract(sh, coil_nozzle_bore(p, -Ls/4f0, Rs, r_n - wt, Float32(π), wt))

        sdf_union(Float32[
            sh,
            coil_tube(p, Rc, r_i, r_o, pt, n),
            # end disks (close the shell top and bottom)
            coil_end_disk(p, Rs, z_bot_disk, wt, Rc, r_bore, 0f0),
            coil_end_disk(p, Rs, z_top_disk, wt, Rc, r_bore, θ_top),
            # tube-side connectors (visible inlet/outlet stubs)
            coil_connector(p, Rc, 0f0,   z_bot_outer, r_i, r_o, wt, stub_len, false),
            coil_connector(p, Rc, θ_top, z_top_outer, r_i, r_o, wt, stub_len, true),
            # shell-side nozzles
            coil_nozzle(p,  Ls/4f0, Rs, r_n, nzl, 0f0,       wt),
            coil_nozzle(p, -Ls/4f0, Rs, r_n, nzl, Float32(π), wt),
        ])
    end
end

# ─────────────────────────────────────────────────────────────
# LOCAL PIPELINE (standalone — no dependency on ga-sdf-3d.jl)
# ─────────────────────────────────────────────────────────────

function _coil_export_stl(grid, xs, ys, zs, filename::String)
    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = GeometryBasics.Mesh(
        [Point3f(v...) for v in verts],
        [TriangleFace{Int}(t...) for t in tris]
    )
    save(filename, mesh)
    println("STL exported : $filename  ($(length(coordinates(mesh))) vertices, $(length(faces(mesh))) faces)")
end

function _coil_run_pipeline(scene_fn, output::String;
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
    _coil_export_stl(grid, xs, ys, zs, output)
    println("Marching Cubes : $(round(time()-t1, digits=2))s")
    println("Total          : $(round(time()-t0, digits=2))s")
end

# ─────────────────────────────────────────────────────────────
# 4. CEM ENTRY POINT
# ─────────────────────────────────────────────────────────────

"""
    render_coil(Q_W, flow_m3s, dp_max_Pa; kwargs...)

Full CEM pipeline: functional requirements → thermal sizing → SDF → STL.

**Functional inputs:**
- `Q_W`       : thermal load [W]
- `flow_m3s`  : volumetric flow through tube [m³/s]
- `dp_max_Pa` : maximum pressure drop [Pa]

**Options:**
- `D_coil_mm`  : coil centre-line diameter [mm]  (default 80)
- `D_i_mm`     : tube inner diameter [mm]         (default 8)
- `dT_lm`      : log-mean ΔT [K]                 (default 40)
- `resolution`  : voxel step [mm]                (default 0.5)
- `output`      : STL filename                   (default "coil.stl")
- `use_gpu`     : GPU acceleration               (default true)

**Example:**
```julia
render_coil(5000, 1e-4, 50_000)
render_coil(10_000, 2e-4, 30_000; D_coil_mm=120, D_i_mm=10)
```
"""
function render_coil(Q_W, flow_m3s, dp_max_Pa;
                     D_coil_mm    = 80.0,
                     D_i_mm       = 8.0,
                     dT_lm        = 40.0,
                     resolution   = 0.5,
                     output       = "coil.stl",
                     use_gpu      = true,
                     tolerance_mm = 0.0)

    params = size_coil(Float64(Q_W), Float64(flow_m3s), Float64(dp_max_Pa);
                       D_coil_mm = Float64(D_coil_mm),
                       D_i_mm    = Float64(D_i_mm),
                       dT_lm     = Float64(dT_lm))

    # ── Sizing report ───────────────────────────────────────────
    println("\n╔══════════════════════════════════════════╗")
    println(  "║  Helical Coil HX  —  Sizing Report      ║")
    println(  "╚══════════════════════════════════════════╝")
    println("  ── Requirements ────────────────────────")
    @printf("  Thermal load    Q    : %8.0f W\n",    Q_W)
    @printf("  Flow rate       V̇   : %8.2e m³/s\n",  flow_m3s)
    @printf("  Max ΔP               : %8.0f Pa\n",    dp_max_Pa)
    println("  ── Flow Physics ────────────────────────")
    regime = params.Re > 4000 ? "turbulent" :
             params.Re > 2300 ? "transitional" : "laminar"
    @printf("  Reynolds   Re        : %8.0f  [%s]\n", params.Re, regime)
    @printf("  Dean       De        : %8.0f\n",        params.De)
    @printf("  Velocity   v         : %8.3f m/s\n",    params.v_tube)
    @printf("  Nu enhancement η     : %8.3f×\n",       params.η_Nu)
    @printf("  Conv. coeff. h_coil  : %8.0f W/(m²·K)\n", params.h_coil)
    println("  ── Sizing Decision ─────────────────────")
    @printf("  n_turns  (Q  limit)  : %.2f\n",  params.n_turns_Q)
    @printf("  n_turns  (ΔP limit)  : %.2f\n",  params.n_turns_dp)
    feasible = params.Δp_actual <= dp_max_Pa * 1.01   # 1 % tolerance
    @printf("  n_turns  (final)     : %d\n",  params.n_turns)
    @printf("  ΔP actual            : %8.0f Pa  [%s]\n",
            params.Δp_actual,
            feasible ? "OK" : "EXCEEDS BUDGET — increase D_coil or D_i")
    println("  ── Geometry ────────────────────────────")
    @printf("  D_i / D_o            : %.1f / %.1f mm\n", params.D_i, params.D_o)
    @printf("  Coil ⌀ (centreline)  : %.0f mm\n",        2 * params.R_coil)
    @printf("  Pitch per turn       : %.2f mm\n",          params.pitch)
    @printf("  Number of turns      : %d\n",                params.n_turns)
    @printf("  Coil height H        : %.1f mm\n",          params.H_coil)
    @printf("  Shell radius         : %.1f mm\n",          params.R_shell)
    @printf("  Shell length         : %.1f mm\n",          params.L_shell)
    @printf("  Shell-side nozzle r  : %.1f mm\n",          params.r_nozzle)
    println()

    # ── SDF → STL ──────────────────────────────────────────────
    fn      = coil_scene(params)
    cap_t   = params.wall_t * 4f0
    stub_len = params.D_o / 2f0 * 10f0
    Lz      = params.L_shell / 2f0 + cap_t + stub_len + 5f0
    margin  = params.R_shell + params.nozzle_len + 5f0

    _coil_run_pipeline(fn, output;
        bbox_min   = Vec3(-margin, -margin, -Lz),
        bbox_max   = Vec3( margin,  margin,  Lz),
        resolution = Float32(resolution),
        use_gpu    = use_gpu,
        tolerance  = Float32(tolerance_mm))
end
