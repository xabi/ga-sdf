# ============================================================
#  cem_aerospike.jl — CEM Aerospike Rocket Engine
#
#  Computational Engineering Model: functional requirements
#  (thrust, chamber pressure, propellants) → geometry → STL.
#
#  Usage:
#    include("cem_aerospike.jl")
#    render_aerospike(10_000, 5e6)   # 10 kN, 50 bar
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
# 1. PHYSICS → PARAMETERS
# ─────────────────────────────────────────────────────────────

const R_univ = 8.314472   # J/(mol·K)  universal gas constant
const g0     = 9.80665    # m/s²       standard gravity

"""
    prandtl_meyer(M, γ) → ν [rad]

Prandtl-Meyer expansion function: turning angle from M=1 to M.
"""
function prandtl_meyer(M::Float64, γ::Float64)
    r = sqrt((γ+1)/(γ-1))
    r * atan(sqrt((γ-1)/(γ+1) * (M^2 - 1))) - atan(sqrt(M^2 - 1))
end

"""
    mach_from_area_ratio(AR, γ) → M (supersonic)

Solve A/A* = AR for M > 1 via Newton iteration.
"""
function mach_from_area_ratio(AR::Float64, γ::Float64)
    # A/A* = (1/M)*((2/(γ+1))*(1+(γ-1)/2*M²))^((γ+1)/(2(γ-1)))
    area_star_ratio(M) = begin
        ex = (γ+1)/(2*(γ-1))
        (1/M) * ((2/(γ+1)) * (1 + (γ-1)/2 * M^2))^ex
    end
    M = 3.0   # initial guess (supersonic)
    for _ in 1:50
        f  = area_star_ratio(M) - AR
        dM = 1e-6
        df = (area_star_ratio(M+dM) - area_star_ratio(M-dM)) / (2dM)
        M -= f / df
        M  = max(M, 1.001)
        abs(f) < 1e-10 && break
    end
    M
end

"""
    gamma_function(γ) → Γ

Vandenkerckhove function Γ = √γ·(2/(γ+1))^((γ+1)/(2(γ-1))).
Used in mass flow and thrust coefficient formulas.
"""
gamma_function(γ::Float64) = sqrt(γ) * (2/(γ+1))^((γ+1)/(2*(γ-1)))

"""
    mach_from_pm(ν, γ) → M > 1

Inverse Prandtl-Meyer: find supersonic M such that prandtl_meyer(M, γ) = ν.
Uses Newton iteration with analytic derivative dν/dM = √(M²−1) / (M·(1+(γ−1)/2·M²)).
"""
function mach_from_pm(ν::Float64, γ::Float64)
    ν < 1e-12 && return 1.0001
    M = 1.0 + 1.2*ν   # linear initial guess
    for _ in 1:60
        f  = prandtl_meyer(M, γ) - ν
        dν = sqrt(M^2 - 1) / (M * (1 + (γ-1)/2 * M^2))
        M -= f / dν
        M  = max(M, 1.0001)
        abs(f) < 1e-12 && break
    end
    M
end

"""
    size_aerospike(F_N, p_c; kwargs...) → NamedTuple

Derive aerospike engine geometry from functional requirements.

**Inputs:**
- `F_N`             : thrust [N]
- `p_c`             : chamber pressure [Pa]

**Keyword options:**
- `gamma`           : specific heat ratio (default 1.22 — LOX/RP-1)
- `T_c`             : chamber temperature [K] (default 3500)
- `M_mol`           : propellant molar mass [kg/mol] (default 0.022)
- `expansion_ratio` : A_exit/A_throat (default 25)
- `truncation`      : fraction of ideal spike length kept (default 0.40)
- `wall_t`          : wall thickness [mm] (default 2.0)
- `L_star`          : characteristic chamber length [m] (default 1.2)
- `contraction_ratio`: A_chamber/A_throat (default 5.0)

**Returns** a NamedTuple with mm-scale geometry fields plus physics summary.
"""
function size_aerospike(F_N::Float64, p_c::Float64;
                        gamma            = 1.22,
                        T_c              = 3500.0,
                        M_mol            = 0.022,
                        expansion_ratio  = 25.0,
                        truncation       = 0.40,
                        wall_t           = 2.0,
                        L_star           = 1.2,
                        contraction_ratio = 5.0)

    γ   = Float64(gamma)
    Γ   = gamma_function(γ)

    # Exit Mach number and pressure ratio
    M_e   = mach_from_area_ratio(Float64(expansion_ratio), γ)
    p_e_ratio = (1 + (γ-1)/2 * M_e^2)^(-γ/(γ-1))  # p_e / p_c
    p_e   = p_e_ratio * p_c

    # Thrust coefficient (vacuum, p_a = 0)
    C_F = Γ * sqrt(2γ/(γ-1) * (1 - p_e_ratio^((γ-1)/γ))) +
          p_e_ratio * Float64(expansion_ratio)

    # Throat area and radius (equivalent circular)
    A_t    = F_N / (p_c * C_F)   # m²
    R_t_eq = sqrt(A_t / π) * 1e3  # mm

    # Isp (vacuum)
    R_gas = R_univ / Float64(M_mol)
    c_star = sqrt(R_gas * Float64(T_c)) / Γ
    Isp   = C_F * c_star / g0

    # Annular throat geometry (cowl factor: R_cowl = 1.5 × R_t_eq)
    annular_factor = 1.5
    R_cowl_t  = R_t_eq * annular_factor                 # mm — cowl at throat
    R_spike_t = sqrt(R_cowl_t^2 - R_t_eq^2)            # mm — spike at throat

    # Chamber
    R_c  = sqrt(A_t * Float64(contraction_ratio) / π) * 1e3  # mm
    L_c  = Float64(L_star) * A_t / (π * (R_c * 1e-3)^2) * 1e3  # mm

    # Wall angle at throat (Rao approximation)
    ν_e        = prandtl_meyer(M_e, γ)
    θ_throat   = clamp(ν_e * 0.45, π/12, 2π/9)   # radians, 15°→40°

    # ── Angelino ideal spike sizing ──────────────────────────────
    # Expansion on the spike covers ν ∈ [0, ν_max] where ν_max = min(θ_throat, ν_e).
    # Beyond ν_max the flow would turn outward — the atmosphere continues the expansion.
    ν_max          = min(θ_throat, ν_e)
    M_exit_spike   = mach_from_pm(ν_max, γ)
    ρ_ref          = R_cowl_t - R_spike_t   # radial gap at throat [mm]

    # M_star: the characteristic is purely radial (φ = π/2)
    # φ(M) ≡ (θ_throat − ν(M)) + arcsin(1/M) = π/2  →  bisection
    M_star = let
        f(M) = (θ_throat - prandtl_meyer(M, γ)) + asin(1/M) - π/2
        M_lo, M_hi = 1.0001, M_exit_spike
        for _ in 1:60
            Mm = (M_lo + M_hi) / 2
            f(Mm) > 0 ? (M_lo = Mm) : (M_hi = Mm)
        end
        (M_lo + M_hi) / 2
    end

    # Compute Angelino points via MOC (C+ from cowl ∩ C- from prev spike point)
    # At each step: s = (−z_prev·sin(α) + (R_cowl−r_prev)·cos(α)) / sin(φ+α)
    # where φ = (θ_throat−ν_next)+μ_next  (C+ direction),
    #       α = (θ_throat−ν_prev)−μ_prev  (C- direction from spike surface)
    _ang_N   = 200   # fine grid for accurate L_ideal / R_spike_exit
    _ang_Ms  = range(M_star, M_exit_spike; length=_ang_N+1)
    _ang_z   = [0.0]
    _ang_r   = [R_spike_t]
    _ν_prev  = prandtl_meyer(M_star, γ)
    _M_prev  = M_star
    for _M in _ang_Ms[2:end]
        _ν  = prandtl_meyer(_M, γ);      _μ  = asin(1/_M)
        _φ  = (θ_throat - _ν)  + _μ
        _μp = asin(1/_M_prev)
        _α  = (θ_throat - _ν_prev) - _μp
        _zp = _ang_z[end];  _rp = _ang_r[end]
        _den = sin(_φ + _α)
        abs(_den) < 1e-8 && break
        _s = (-_zp * sin(_α) + (R_cowl_t - _rp) * cos(_α)) / _den
        _zn = -_s * cos(_φ);  _rn = R_cowl_t - _s * sin(_φ)
        (_s ≤ 0.0 || _zn > _zp || _rn ≥ _rp) && break
        push!(_ang_z, _zn);  push!(_ang_r, max(_rn, 0.1))
        _ν_prev = _ν;  _M_prev = _M
    end
    L_spike_ideal = -_ang_z[end]
    L_spike       = Float64(truncation) * L_spike_ideal

    # R_spike_exit: linear interpolation at z = −L_spike
    _idx = findlast(z -> z >= -L_spike, _ang_z)
    _idx = isnothing(_idx) ? length(_ang_z)-1 : min(_idx, length(_ang_z)-1)
    _dz  = _ang_z[_idx+1] - _ang_z[_idx]
    _s   = abs(_dz) > 1e-9 ? (-L_spike - _ang_z[_idx]) / _dz : 0.0
    R_spike_exit = _ang_r[_idx] + _s * (_ang_r[_idx+1] - _ang_r[_idx])

    # Convergent cowl length (45° half-angle)
    L_conv = (R_c - R_cowl_t) / tan(π/4)   # mm

    wt_mm = Float64(wall_t)

    (# ── Geometry (Float32, mm) ──────────────────────────
     R_t_eq        = Float32(R_t_eq),
     R_cowl_t      = Float32(R_cowl_t),
     R_spike_t     = Float32(R_spike_t),
     R_spike_exit  = Float32(max(R_spike_exit, 0.1)),
     R_c           = Float32(R_c),
     L_c           = Float32(L_c),
     L_conv        = Float32(max(L_conv, 2.0)),
     L_spike       = Float32(L_spike),
     θ_throat      = Float32(θ_throat),
     wall_t        = Float32(wt_mm),
     # ── Angelino precomputed (reused in _angelino_spike_pts) ──
     M_star        = M_star,
     M_exit_spike  = M_exit_spike,
     # ── Physics summary ──────────────────────────────────
     F_N           = F_N,
     p_c           = p_c,
     gamma         = γ,
     M_e           = M_e,
     p_e           = p_e,
     C_F           = C_F,
     Isp           = Isp,
     A_t           = A_t,
     expansion_ratio = Float64(expansion_ratio),
     truncation    = Float64(truncation))
end

# ─────────────────────────────────────────────────────────────
# 2. SDF ASSEMBLY
# ─────────────────────────────────────────────────────────────

"""Translate p to `z0` on the Z axis."""
@inline _at_z(p::Vec3, z0::Float32) = Vec3(p[1], p[2], p[3] - z0)

"""
    _angelino_spike_pts(params; N=40) → (zp, rp)

Compute the ideal Angelino aerospike contour via the method of characteristics.

Algorithm: march from M_star to M_exit_spike in N steps.
At each step, the new spike point is the intersection of:
  • C+ characteristic from the cowl lip at the new expansion level
  • C- characteristic from the previous spike surface point

Correct algorithm (method of characteristics):
  P_{i+1} = intersection of
    • C+ characteristic from cowl lip at level ν_{i+1}:   direction φ = (θ_t−ν)+μ
    • C- characteristic from previous spike point P_i:     direction α = (θ_t−ν_prev)−μ_prev

  s = (−z_prev·sin(α) + (R_cowl−r_prev)·cos(α)) / sin(φ+α)
  z_new = −s·cos(φ),   r_new = R_cowl − s·sin(φ)

The contour is truncated at `params.truncation` × L_ideal.
Returns (zp, rp) as Float32 vectors.
"""
function _angelino_spike_pts(params; N::Int=40)
    γ      = params.gamma
    θ_t    = Float64(params.θ_throat)
    R_cowl = Float64(params.R_cowl_t)
    trunc  = params.truncation

    Ms     = range(params.M_star, params.M_exit_spike; length=N+1)
    zp     = Float64[0.0]
    rp     = Float64[Float64(params.R_spike_t)]
    ν_prev = prandtl_meyer(params.M_star, γ)
    M_prev = params.M_star

    for M in Ms[2:end]
        ν  = prandtl_meyer(M, γ);  μ  = asin(1/M)
        φ  = (θ_t - ν)      + μ       # C+ direction from cowl
        μp = asin(1/M_prev)
        α  = (θ_t - ν_prev) - μp      # C- direction from previous spike point
        zp_, rp_ = zp[end], rp[end]
        den = sin(φ + α)
        abs(den) < 1e-8 && break       # C+ ∥ C- → contour ends
        s = (-zp_ * sin(α) + (R_cowl - rp_) * cos(α)) / den
        z_new = -s * cos(φ)
        r_new = R_cowl - s * sin(φ)
        # Stop if geometry is invalid: spike must extend downstream and shrink
        (s ≤ 0.0 || z_new > zp_ || r_new ≥ rp_) && break
        push!(zp, z_new)
        push!(rp, max(r_new, 0.1))
        ν_prev = ν;  M_prev = M
    end

    # Truncate at fraction `trunc` of ideal spike length
    L_ideal = -zp[end]
    L_trunc = trunc * L_ideal
    idx = findlast(z -> z >= -L_trunc, zp)
    idx = isnothing(idx) ? length(zp)-1 : min(idx, length(zp)-1)
    dz  = zp[idx+1] - zp[idx]
    s   = abs(dz) > 1e-9 ? (-L_trunc - zp[idx]) / dz : 0.0
    r_exit = max(rp[idx] + s * (rp[idx+1] - rp[idx]), 0.1)

    Float32.(vcat(zp[1:idx], [-L_trunc])),
    Float32.(vcat(rp[1:idx], [r_exit]))
end

"""
    aerospike_spike(p, params)

Central aerospike (plug nozzle) — contour derived from the Angelino
method of characteristics (Prandtl-Meyer expansion fan from the cowl lip).
"""
function aerospike_spike(p::Vec3, params)
    zp, rp = _angelino_spike_pts(params; N=40)
    n  = length(zp)
    L  = -zp[end]

    pts = [Vec3(0f0, 0f0, zp[i]) for i in 1:n]

    # Arc-length fractions: ts[i] = |zp[i]| / L  (zp is ≤ 0, monotone decreasing)
    ts = Float32[-zp[i] / L for i in 1:n]

    # Piecewise-linear radius modulation from Angelino contour
    function spike_mod(t::Float32)
        lo = searchsortedlast(ts, t)
        lo = clamp(lo, 1, n-1)
        dt = ts[lo+1] - ts[lo]
        dt < 1f-6 && return rp[lo]
        s = (t - ts[lo]) / dt
        max(rp[lo] + s * (rp[lo+1] - rp[lo]), 0.1f0)
    end

    sdf_pipe(p, pts, spike_mod; smooth_k=0.02f0)
end

"""
    _cowl_profile(r, z, params)

2D radial profile for the convergent cowl annular wall.
z ∈ [−L_conv, 0] (throat at z=0).  Returns SDF < 0 inside wall material.
"""
function _cowl_profile(r::Float32, z::Float32, params)
    L_conv   = params.L_conv
    R_c      = params.R_c
    R_cowl_t = params.R_cowl_t
    wt       = params.wall_t

    t = clamp(-z / L_conv, 0f0, 1f0)
    r_inner = R_cowl_t + (R_c - R_cowl_t) * (1f0 - t)
    r_outer = r_inner + wt
    # inside wall material when r_inner ≤ r ≤ r_outer
    max(r - r_outer, r_inner - r)
end

"""
    aerospike_chamber(p, params)

Hollow cylindrical combustion chamber, open at both ends (shell only).
z ∈ [0, L_c].
"""
function aerospike_chamber(p::Vec3, params)
    lp    = _at_z(p, params.L_c / 2f0)
    wt    = params.wall_t
    outer = sdf_cylinder(lp, params.R_c,        params.L_c / 2f0)
    inner = sdf_cylinder(lp, params.R_c - wt,   params.L_c / 2f0)
    sdf_subtract(outer, inner)
end

"""
    aerospike_injector(p, params)

Flat circular end-plate at z = L_c + wall_t/2.
"""
function aerospike_injector(p::Vec3, params)
    wt   = params.wall_t
    z0   = params.L_c + wt / 2f0
    lp   = _at_z(p, z0)
    sdf_cylinder(lp, params.R_c, wt / 2f0)
end

"""
    aerospike_cowl(p, params)

Convergent cowl — annular wall between chamber and annular throat.
z ∈ [−L_conv, 0].
"""
function aerospike_cowl(p::Vec3, params)
    sdf_revolve(p, (r, z) -> _cowl_profile(r, z, params))
end

"""
    aerospike_throat_lip(p, params)

Thin annular lip at the cowl exit (z ≈ 0) to close the geometry.
"""
function aerospike_throat_lip(p::Vec3, params)
    wt   = params.wall_t
    z0   = -wt / 2f0
    lp   = _at_z(p, z0)
    R_o  = params.R_cowl_t + wt
    R_i  = params.R_cowl_t
    outer = sdf_cylinder(lp, R_o, wt / 2f0)
    inner = sdf_cylinder(lp, R_i, wt / 2f0)
    sdf_subtract(outer, inner)
end

"""
    aerospike_scene(params)

Full aerospike assembly: chamber + injector + cowl + spike.
"""
function aerospike_scene(params)
    p -> sdf_union(Float32[
        aerospike_chamber(p, params),
        aerospike_injector(p, params),
        aerospike_cowl(p, params),
        aerospike_throat_lip(p, params),
        aerospike_spike(p, params),
    ])
end

# ─────────────────────────────────────────────────────────────
# LOCAL PIPELINE (same pattern as cem_heat_exchanger.jl)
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
# 3. CEM ENTRY POINT
# ─────────────────────────────────────────────────────────────

"""
    render_aerospike(F_N, p_c; kwargs...)

Full CEM pipeline: functional requirements → aerospike sizing → SDF → STL.

**Functional inputs:**
- `F_N`  : thrust [N]
- `p_c`  : chamber pressure [Pa]

**Physics options:**
- `gamma`            : specific heat ratio  (default 1.22 — LOX/RP-1)
- `T_c`              : chamber temperature [K]  (default 3500)
- `M_mol`            : propellant molar mass [kg/mol]  (default 0.022)
- `expansion_ratio`  : A_exit/A_throat  (default 25)
- `truncation`       : spike truncation fraction  (default 0.40)
- `wall_t`           : wall thickness [mm]  (default 2.0)
- `L_star`           : characteristic length [m]  (default 1.2)
- `contraction_ratio`: A_c/A_t  (default 5.0)

**Render options:**
- `resolution`  : voxel size [mm]  (default 0.5)
- `output`      : STL filename  (default "aerospike.stl")
- `use_gpu`     : GPU acceleration  (default true)
- `tolerance_mm`: SDF offset for shell thickness compensation  (default 0.0)

**Example:**
```julia
render_aerospike(10_000, 5e6)          # 10 kN, 50 bar
render_aerospike(10_000, 5e6, expansion_ratio=50)   # longer spike
render_aerospike(10_000, 5e6, truncation=0.2)       # short spike
```
"""
function render_aerospike(F_N, p_c;
                          gamma            = 1.22,
                          T_c              = 3500.0,
                          M_mol            = 0.022,
                          expansion_ratio  = 25.0,
                          truncation       = 0.40,
                          wall_t           = 2.0,
                          L_star           = 1.2,
                          contraction_ratio = 5.0,
                          resolution       = 0.5,
                          output           = "aerospike.stl",
                          use_gpu          = true,
                          tolerance_mm     = 0.0)

    params = size_aerospike(Float64(F_N), Float64(p_c);
                            gamma            = gamma,
                            T_c              = T_c,
                            M_mol            = M_mol,
                            expansion_ratio  = expansion_ratio,
                            truncation       = truncation,
                            wall_t           = wall_t,
                            L_star           = L_star,
                            contraction_ratio = contraction_ratio)

    # ── Sizing report ───────────────────────────────────────
    println("\n╔══════════════════════════════════════════════╗")
    println(  "║  Aerospike Engine  —  Sizing Report          ║")
    println(  "╚══════════════════════════════════════════════╝")
    println("  ── Requirements ──────────────────────────────")
    @printf("  Thrust          F    : %10.0f N\n",    F_N)
    @printf("  Chamber pressure p_c : %10.0f Pa  (%.1f bar)\n",
            p_c, p_c/1e5)
    println("  ── Thermochemistry ───────────────────────────")
    @printf("  γ (specific heat ratio)  : %.3f\n",    params.gamma)
    @printf("  Exit Mach number  M_e   : %.3f\n",     params.M_e)
    @printf("  Exit pressure     p_e   : %.0f Pa\n",  params.p_e)
    @printf("  Thrust coefficient C_F  : %.4f\n",     params.C_F)
    @printf("  Vacuum Isp              : %.1f s\n",   params.Isp)
    println("  ── Throat ────────────────────────────────────")
    @printf("  Throat area       A_t   : %.4f cm²\n", params.A_t * 1e4)
    @printf("  R_t equivalent          : %.2f mm\n",  params.R_t_eq)
    @printf("  R_cowl (throat)         : %.2f mm\n",  params.R_cowl_t)
    @printf("  R_spike (throat)        : %.2f mm\n",  params.R_spike_t)
    println("  ── Chamber ───────────────────────────────────")
    @printf("  Chamber radius    R_c   : %.2f mm\n",  params.R_c)
    @printf("  Chamber length    L_c   : %.1f mm\n",  params.L_c)
    @printf("  Convergent length L_conv: %.1f mm\n",  params.L_conv)
    println("  ── Spike ─────────────────────────────────────")
    @printf("  Wall angle at throat    : %.1f°\n",    rad2deg(params.θ_throat))
    @printf("  Spike length (full)     : %.1f mm\n",  params.L_spike / Float32(params.truncation))
    @printf("  Spike length (trunc.)   : %.1f mm  (%.0f%%)\n",
            params.L_spike, params.truncation * 100)
    @printf("  R_spike at exit         : %.2f mm\n",  params.R_spike_exit)
    println()

    # ── Bounding box ────────────────────────────────────────
    margin  = params.R_c + params.wall_t + 5f0
    z_min   = -(params.L_spike + params.L_conv + 5f0)
    z_max   =   params.L_c + params.wall_t + 5f0

    _run_pipeline(aerospike_scene(params), output;
        bbox_min   = Vec3(-margin, -margin, z_min),
        bbox_max   = Vec3( margin,  margin, z_max),
        resolution = Float32(resolution),
        use_gpu    = use_gpu,
        tolerance  = Float32(tolerance_mm))
end
