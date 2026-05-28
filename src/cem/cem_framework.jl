# ============================================================
#  cem_framework.jl — Composable CEM problem/solution framework
# ============================================================
using LinearAlgebra: svd, dot
using JuMP
import Ipopt

# ─────────────────────────────────────────────────────────────
# ABSTRACT ROOTS
# ─────────────────────────────────────────────────────────────

abstract type CEMProblem end
abstract type CEMSolution end

# ─────────────────────────────────────────────────────────────
# SOLUTION PROTOCOL
#
# Every CEMSolution is expected to implement these functions.
# Fallbacks return `nothing`; downstream solvers check and error.
# ─────────────────────────────────────────────────────────────

"""
    geometry_sdf(sol) → p::Vec3 → Float32

The solid SDF of the part (walls, body).  Negative inside material.
"""
geometry_sdf(sol::CEMSolution) = error("geometry_sdf not implemented for $(typeof(sol))")

"""
    bbox(sol) → (Vec3, Vec3)   [mm, mm]

Axis-aligned bounding box, inferred from the sizing.
"""
bbox(sol::CEMSolution) = error("bbox not implemented for $(typeof(sol))")

"""
    entry_sdf(sol) → (p::Vec3 → Float32) or nothing

SDF of the entry/inlet zone (φ = 0 for harmonic map).
"""
entry_sdf(::CEMSolution) = nothing

"""
    exit_sdf(sol) → (p::Vec3 → Float32) or nothing

SDF of the exit/outlet zone (φ = 1 for harmonic map).
"""
exit_sdf(::CEMSolution) = nothing

"""
    port_positions(sol) → Vector{Vec3}

Physical connection points (channel inlets).
Used by ManifoldProblem to know where to route pipes.
"""
port_positions(::CEMSolution) = Vec3[]

"""
    port_exits(sol) → Vector{Vec3}

Physical connection points (channel outlets).
Used by ManifoldProblem(:collect, ...) to route the return manifold.
"""
port_exits(::CEMSolution) = Vec3[]

"""
    channel_radius(sol) → Float32 or nothing

Radius of coolant channels [mm].  Used by ManifoldProblem to size pipes.
"""
channel_radius(::CEMSolution) = nothing

"""
    remaining_solid(sol) → Function (p::Vec3 → Float32)

SDF of the solid after applying this solution's carvings.
Used by downstream problems to know the available space.

Default: delegates to geometry_sdf (no additional carving).
"""
remaining_solid(sol::CEMSolution) = geometry_sdf(sol)

"""
    base_solid(sol) → Function (p::Vec3 → Float32)

SDF of the original solid before any carving (channels, manifolds…).
Used to constrain geometry so it never breaks through the outer wall,
without being restricted by upstream carvings (channels, other manifolds).
"""
base_solid(sol::CEMSolution) = geometry_sdf(sol)

"""
    physics(sol) → NamedTuple

All scalar physics results (Isp, h, dp, wall thickness...).
"""
physics(sol::CEMSolution) = error("physics not implemented for $(typeof(sol))")

# ─────────────────────────────────────────────────────────────
# FLUID PRESETS
# ─────────────────────────────────────────────────────────────

"""
Named tuple describing a coolant fluid.
Fields: ρ [kg/m³], μ [Pa·s], k [W/mK], Pr [-], cp [J/kgK]
"""
const WATER_60C = (name=:water, ρ=983.2, μ=4.67e-4, k=0.654, Pr=2.98, cp=4185.0)
const LOX = (name=:lox, ρ=1141.0, μ=1.95e-4, k=0.152, Pr=2.30, cp=1700.0)
const RP1 = (name=:rp1, ρ=810.0, μ=1.6e-3, k=0.130, Pr=25.0, cp=2000.0)
const LH2 = (name=:lh2, ρ=70.8, μ=1.3e-5, k=0.099, Pr=1.25, cp=9668.0)

# ─────────────────────────────────────────────────────────────
# MATERIAL PRESETS
# ─────────────────────────────────────────────────────────────

"""
Named tuple describing a structural material.
Fields: name, σ_y_Pa [yield strength], safety_factor [-], λ_W_mK [thermal conductivity]
"""
const INCONEL718 = (name=:inconel718, σ_y_Pa=900e6, safety_factor=1.5, λ_W_mK=11.0)
const STEEL316L  = (name=:steel316L,  σ_y_Pa=170e6, safety_factor=2.0, λ_W_mK=16.0)
const AL6061     = (name=:al6061,     σ_y_Pa=55e6,  safety_factor=2.5, λ_W_mK=167.0)

# ─────────────────────────────────────────────────────────────
# COMBUSTION GAS PRESETS
# ─────────────────────────────────────────────────────────────

"""
Named tuple describing combustion gas properties at typical O/F ratio.
Fields: name, gamma [-], T_c_K [K], M_mol [kg/mol],
        mu_g [Pa·s], cp_g [J/(kg·K)], Pr_g [-], c_star [m/s]
"""
const LOX_RP1 = (name=:LOX_RP1, gamma=1.22, T_c_K=3500.0, M_mol=0.022,
                 mu_g=8.0e-5, cp_g=2500.0, Pr_g=0.75, c_star=1750.0)
const LOX_LH2 = (name=:LOX_LH2, gamma=1.26, T_c_K=3550.0, M_mol=0.012,
                 mu_g=5.0e-5, cp_g=4500.0, Pr_g=0.72, c_star=2360.0)
const LOX_CH4 = (name=:LOX_CH4, gamma=1.19, T_c_K=3600.0, M_mol=0.021,
                 mu_g=7.5e-5, cp_g=2600.0, Pr_g=0.74, c_star=1850.0)

# ─────────────────────────────────────────────────────────────
# PROBLEM TYPES
# ─────────────────────────────────────────────────────────────

"""
    SpikeProblem(thrust_N, p_c_Pa; kwargs...)

Size an aerospike nozzle from thrust and chamber pressure.
Shape (Angelino MOC contour) is already known; this determines scale.

# Keyword arguments
- `gamma`             : specific heat ratio (default 1.22)
- `T_c_K`             : chamber temperature [K] (default 3500)
- `M_mol`             : propellant molar mass [kg/mol] (default 0.022)
- `expansion_ratio`   : A_exit/A_throat (default 25)
- `truncation`        : spike truncation fraction 0–1 (default 0.40)
- `wall_t_mm`         : wall thickness [mm] (default 2.0)
"""
struct SpikeProblem <: CEMProblem
    thrust_N::Float64
    p_c_Pa::Float64
    gamma::Float64
    T_c_K::Float64
    M_mol::Float64
    expansion_ratio::Float64
    truncation::Float64
    wall_t_mm::Float64
    L_star_m::Float64
    contraction_ratio::Float64
end

function SpikeProblem(thrust_N, p_c_Pa;
    combustion=LOX_RP1,
    gamma=combustion.gamma, T_c_K=combustion.T_c_K, M_mol=combustion.M_mol,
    expansion_ratio=25.0, truncation=0.40,
    wall_t_mm=2.0, L_star_m=1.2, contraction_ratio=5.0)
    SpikeProblem(Float64(thrust_N), Float64(p_c_Pa),
        gamma, T_c_K, M_mol, expansion_ratio,
        truncation, wall_t_mm, L_star_m, contraction_ratio)
end

# ─────────────────────────────────────────────────────────────

"""
    CoolingProblem(Q_flow_m3s, T_fluid_K, dp_max_Pa, hot_surface_sdf; kwargs...)

Place cooling channels that uniformly **cover a surface** using geodesic harmonic
coverage paths.

Unlike volume-traversal cooling, the harmonic map is solved on a thin shell at
constant `channel_depth_mm` below the hot surface.  The paths therefore follow
the surface contour (geodesic flow), giving the best thermal coverage.

## Convention for `hot_surface_sdf`

    hot_surface_sdf(p) = 0     on the hot surface to cool
    hot_surface_sdf(p) > 0     in the wall material (channel side)
    hot_surface_sdf(p) < 0     in the hot zone (gas / combustion products)

Examples:
  - Combustion chamber (hot inside sphere of radius R):
      `p -> sdf_sphere(p, R)`   — naturally satisfies the convention
  - Aerospike spike (hot gas outside, material inside):
      `p -> -geometry_sdf(spike_sol)(p)` — flip sign so wall = positive

## Required keyword arguments
- `entry_zone`    : SDF of coolant inlet region on the shell (< 0 inside)
- `exit_zone`     : SDF of coolant outlet region on the shell (< 0 inside)

## Optional keyword arguments
- `solid`            : SDF or CEMSolution of the body to carve channels into
                       (default: `hot_surface_sdf` if it is a CEMSolution,
                        otherwise required)
- `fluid`            : coolant — NamedTuple preset (e.g. `LOX`, `WATER_60C`) or `FluidProps`
                       from the physics library (e.g. `fluid(:lox)`, `fluid(:water_60C)`)
- `channel_d_mm`     : channel inner diameter [mm] (default 1.5)
- `channel_depth_mm` : depth of channel CL below hot surface [mm]
                       (default = channel_d/2 + 0.5 mm)
- `n_channels`       : minimum channels; auto-increased if dp > dp_max (default 8)
- `bbox_min/max`     : bounding box (required when hot_surface_sdf is a raw function)
    - `resolution`       : voxel size [mm] (default 1.0)
    - `spiral_strength` : number of helical turns for `:screw`; tangential bias weight for `:field` (default 0)
    - `spiral_dir`      : spiral direction (+1 or -1) (default 1)
    - `pitch_factor`    : tube diameters of axial advance per revolution (default 1.5) [`:field`]
"""
struct CoolingProblem <: CEMProblem
    Q_flow_m3s::Float64       # total volumetric flow [m³/s]
    T_fluid_K::Float64       # inlet temperature [K]
    dp_max_Pa::Float64       # max pressure drop [Pa]
    channel_d_mm::Float64       # channel inner diameter [mm] (0.0 = auto from dp)
    channel_depth_mm::Float64       # depth of channel CL below hot surface [mm]
    fluid::Any    # NamedTuple or FluidProps — must have .ρ .μ .k .Pr
    hot_surface_sdf::Any           # SDF or CEMSolution — hot surface convention above
    solid::Any           # SDF or CEMSolution to carve (nothing → hot_surface_sdf)
    n_channels::Int
    entry_zone::Any           # SDF of inlet region
    exit_zone::Any           # SDF of outlet region
    bbox_min::Union{Vec3,Nothing}
    bbox_max::Union{Vec3,Nothing}
    resolution::Float32
    spiral_strength::Float32
    spiral_dir::Float32
    path_method::Symbol                  # :screw (default) | :field
    profile_fn::Any                      # R(z) radius profile — required for :screw
    z_base::Union{Float64,Nothing}       # axial start of channel coverage [mm]
    z_tip::Union{Float64,Nothing}        # axial end of channel coverage [mm]
    pitch_factor::Float64          # tube diameters per revolution (:field method)
    Re_min::Float64          # min Reynolds for turbulent HT (0 = dp-only sizing)
    auto_n_channels::Bool             # true = deduce n from geometry + pitch_factor
    cross_section::Any       # profile fn (x,y)->Float32 for sdf_sweep; nothing = profile_circle
end

function CoolingProblem(Q_flow_m3s, T_fluid_K, dp_max_Pa, hot_surface_sdf;
    channel_d_mm=nothing,   # nothing = auto-size from dp_max + Re_min
    channel_depth_mm=nothing,
    fluid=WATER_60C,
    solid=nothing,
    n_channels=8,        # nothing = auto from profile_fn + pitch_factor
    entry_zone=nothing,
    exit_zone=nothing,
    bbox_min=nothing,
    bbox_max=nothing,
    resolution=1.0f0,
    spiral_strength=0.0,
    spiral_dir=1.0,
    path_method=:screw,
    profile_fn=nothing,
    z_base=nothing,
    z_tip=nothing,
    pitch_factor=1.5,
    Re_min=5000.0,
    cross_section=nothing)
    auto_n = n_channels === nothing
    n_ch = auto_n ? 8 : Int(n_channels)   # 8 = placeholder when auto
    d_mm = channel_d_mm !== nothing ? Float64(channel_d_mm) : 0.0  # 0.0 = auto
    depth = channel_depth_mm !== nothing ? Float64(channel_depth_mm) :
            d_mm > 0 ? d_mm / 2.0 + 0.5 : 1.5   # placeholder depth, corrected in solve()
    CoolingProblem(Float64(Q_flow_m3s), Float64(T_fluid_K), Float64(dp_max_Pa),
        d_mm, depth, fluid,
        hot_surface_sdf, solid, n_channels,
        entry_zone, exit_zone,
        bbox_min isa Vec3 ? bbox_min : nothing,
        bbox_max isa Vec3 ? bbox_max : nothing,
        Float32(resolution),
        Float32(spiral_strength), Float32(spiral_dir),
        Symbol(path_method),
        profile_fn,
        z_base !== nothing ? Float64(z_base) : nothing,
        z_tip !== nothing ? Float64(z_tip) : nothing,
        Float64(pitch_factor),
        Float64(Re_min),
        auto_n, cross_section)
end

# ─────────────────────────────────────────────────────────────

"""
    ManifoldProblem(direction, flow_rate_m3s, trunk_pos, sinks; kwargs...)

Route fluid from one trunk point to/from N branch points via straight pipes.

- `direction = :distribute` : one inlet → N outlets
- `direction = :collect`    : N inlets → one outlet

`sinks` can be a `CoolingSolution` (port positions extracted automatically)
or a `Vector{Vec3}`.

# Keyword arguments
- `pipe_wall_t`  : pipe wall thickness [mm] (default 0.5)
- `dp_max_Pa`    : pressure drop budget per branch [Pa] (default 50 000)
"""
struct ManifoldProblem <: CEMProblem
    direction::Symbol                      # :distribute or :collect
    flow_rate_m3s::Float64
    trunk_pos::Vec3
    sinks::Any                         # CoolingSolution | Vector{Vec3}
    pipe_wall_t::Float64
    dp_max_Pa::Float64
    topology::Symbol                      # :star | :mst | :plenum | :annular | :auto
    upstream::Union{CEMSolution,Nothing} # previous solution constraining available space
    wall_margin::Float32                     # min wall thickness to preserve [mm] (plenum only)
    z_ring_offset::Float32                     # décalage z du ring annulaire vs z_mean des ports [mm]
    trunk_exit::Union{Vec3,Nothing}          # IK exit point for trunk (nothing = straight stub)
    trunk_exit_dir::Union{Vec3,Nothing}      # exit direction of IK trunk
    coaxial_inner_r::Float32                 # >0 → annular trunk wrapping a coaxial inner pipe [mm]
end

function ManifoldProblem(direction, flow_rate_m3s, trunk_pos, sinks;
    pipe_wall_t=0.5, dp_max_Pa=50_000.0, topology=:mst,
    upstream=nothing, wall_margin=1.0, z_ring_offset_mm=0.0,
    trunk_exit=nothing, trunk_exit_dir=nothing,
    coaxial_inner_r=0.0)
    direction ∈ (:distribute, :collect) ||
        error("ManifoldProblem direction must be :distribute or :collect")
    topology ∈ (:star, :mst, :steiner, :annular, :plenum, :dome, :auto) ||
        error("ManifoldProblem topology must be :star | :mst | :steiner | :annular | :plenum | :dome | :auto")
    up = upstream !== nothing ? upstream :
         sinks isa CEMSolution ? sinks : nothing
    ManifoldProblem(direction, Float64(flow_rate_m3s), Vec3(trunk_pos),
        sinks, Float64(pipe_wall_t), Float64(dp_max_Pa), topology, up, Float32(wall_margin),
        Float32(z_ring_offset_mm),
        trunk_exit     !== nothing ? Vec3(trunk_exit)     : nothing,
        trunk_exit_dir !== nothing ? Vec3(trunk_exit_dir) : nothing,
        Float32(coaxial_inner_r))
end

"""
    _manifold_auto_trunk(pts, direction, offset) → (trunk_pos, planarity, suggested_topology)

Calcule automatiquement la position du trunk d'un manifold depuis les positions
des ports via SVD du nuage de points.

- Normale du plan moyen = vecteur singulier associé à la plus petite valeur singulière
- Trunk = centroïde ± offset × normale (+ pour :collect, − pour :distribute)
- `planarity` ≈ 0 → ports coplanaires ; > 0.1 → non-coplanaires
- `suggested_topology` : :annular (anneau régulier), :dome (cluster), :mst (non-coplanaire)
"""
function _manifold_auto_trunk(pts::Vector{Vec3}, direction::Symbol, offset::Float64)
    n = length(pts)
    cx = Float64(sum(p[1] for p in pts)) / n
    cy = Float64(sum(p[2] for p in pts)) / n
    cz = Float64(sum(p[3] for p in pts)) / n
    centroid = Vec3(Float32(cx), Float32(cy), Float32(cz))

    # Matrice centrée 3×n
    A = Matrix{Float64}(undef, 3, n)
    for (i, p) in enumerate(pts)
        A[1, i] = p[1] - cx
        A[2, i] = p[2] - cy
        A[3, i] = p[3] - cz
    end
    U, S, _ = svd(A)

    # Normale = 3e vecteur singulier (variance minimale)
    nv = Vec3(Float32(U[1, 3]), Float32(U[2, 3]), Float32(U[3, 3]))
    nv = nv[3] < 0 ? -nv : nv   # orienter vers +z par convention

    # Trunk : centroïde décalé le long de la normale
    sign = direction == :collect ? 1.0f0 : -1.0f0
    trunk_pos = centroid + nv * (Float32(offset) * sign)

    # Planéité (0 = plan parfait)
    planarity = S[end] / (S[1] + 1e-8)

    # Topologie suggérée
    suggested = if planarity < 0.05
        # Ports coplanaires — anneau ou cluster ?
        e1 = Vec3(Float32(U[1, 1]), Float32(U[2, 1]), Float32(U[3, 1]))
        e2 = Vec3(Float32(U[1, 2]), Float32(U[2, 2]), Float32(U[3, 2]))
        radii = [sqrt(dot(p - centroid, e1)^2 + dot(p - centroid, e2)^2) for p in pts]
        r_mean = sum(radii) / n
        r_cv = sqrt(sum((r - r_mean)^2 for r in radii) / n) / (r_mean + 1e-6)
        r_cv < 0.15 ? :annular : :dome
    else
        :mst   # ports non-coplanaires → topologie 3D
    end

    return trunk_pos, planarity, suggested
end

"""
    ManifoldProblem(direction, flow_rate_m3s, sinks; trunk_z_offset=4.0, kwargs...)

Constructeur sans `trunk_pos` explicite.

Le trunk est calculé via SVD du nuage de ports :
- normale du plan moyen → direction du décalage `trunk_z_offset`
- si `topology=:auto` (défaut), la topologie est déduite automatiquement
  (:annular si anneau coplanaire, :dome si cluster coplanaire, :mst sinon)
"""
function ManifoldProblem(direction, flow_rate_m3s, sinks;
    trunk_z_offset=4.0,
    pipe_wall_t=0.5,
    dp_max_Pa=50_000.0,
    topology=:auto,
    upstream=nothing,
    wall_margin=1.0,
    z_ring_offset_mm=0.0,
    coaxial_inner_r=0.0)
    pts = sinks isa CEMSolution ?
          (direction == :collect ? port_exits(sinks) : port_positions(sinks)) :
          (sinks isa Vector{Vec3} ? sinks : Vec3[])
    isempty(pts) && error("ManifoldProblem auto-trunk: sinks is empty")

    trunk_pos, planarity, suggested = _manifold_auto_trunk(pts, direction, Float64(trunk_z_offset))
    topo = topology == :auto ? suggested : topology

    @printf("  auto-trunk : planarity=%.3f  topology=%s  trunk=(%.1f,%.1f,%.1f)\n",
        planarity, topo, trunk_pos[1], trunk_pos[2], trunk_pos[3])

    ManifoldProblem(direction, flow_rate_m3s, trunk_pos, sinks;
        pipe_wall_t=pipe_wall_t, dp_max_Pa=dp_max_Pa,
        topology=topo, upstream=upstream, wall_margin=wall_margin,
        z_ring_offset_mm=z_ring_offset_mm, coaxial_inner_r=coaxial_inner_r)
end

# ─────────────────────────────────────────────────────────────

"""
    StructuralProblem(internal_pressure_Pa, volume; material=INCONEL718)

Compute minimum wall thickness to withstand `internal_pressure_Pa`
using Lamé's thin-wall formula, then return the thickened geometry.
`volume` must be a `CEMSolution` (to read bbox and inner radius).
"""
struct StructuralProblem <: CEMProblem
    internal_pressure_Pa::Float64
    material::NamedTuple
    volume::CEMSolution
end

function StructuralProblem(internal_pressure_Pa, volume::CEMSolution;
    material=INCONEL718)
    StructuralProblem(Float64(internal_pressure_Pa), material, volume)
end

# ─────────────────────────────────────────────────────────────
# SOLUTION TYPES
# ─────────────────────────────────────────────────────────────

struct SpikeSolution <: CEMSolution
    problem::SpikeProblem
    params::NamedTuple       # output of size_aerospike
    _sdf::Function         # full aerospike geometry
    _wall_sdf::Function         # wall layer only (to be cooled)
    _entry_sdf::Function         # outer surface of wall (φ = 0)
    _exit_sdf::Function         # inner surface of wall (φ = 1)
    _bbox_min::Vec3
    _bbox_max::Vec3
end

geometry_sdf(s::SpikeSolution) = s._sdf
entry_sdf(s::SpikeSolution) = s._entry_sdf
exit_sdf(s::SpikeSolution) = s._exit_sdf
bbox(s::SpikeSolution) = (s._bbox_min, s._bbox_max)
physics(s::SpikeSolution) = s.params

# ─────────────────────────────────────────────────────────────

struct CoolingSolution <: CEMSolution
    problem::CEMProblem
    channel_radius_mm::Float32
    n_channels::Int
    dp_Pa::Float64
    h_W_m2K::Float64
    paths::Vector{Vector{Vec3}}
    frames::Vector{Vector{Motor}}  # pre-built motors; from screw_motors (:screw) or pts_to_motors (:field)
    _geometry_sdf::Function    # cooled volume (original − channels)
    _channel_sdf::Function    # channels alone
    _solid_sdf::Function    # original solid (before channel subtraction)
    _carve!::Function          # per-motor local-bbox carver
    _bbox_min::Vec3
    _bbox_max::Vec3
    _ports_entry::Vector{Vec3}
    _ports_exit::Vector{Vec3}
end

geometry_sdf(s::CoolingSolution) = s._geometry_sdf
bbox(s::CoolingSolution) = (s._bbox_min, s._bbox_max)
port_positions(s::CoolingSolution) = s._ports_entry   # inlets by convention
channel_radius(s::CoolingSolution) = s.channel_radius_mm
physics(s::CoolingSolution) = (channel_radius_mm=s.channel_radius_mm,
    n_channels=s.n_channels,
    dp_Pa=s.dp_Pa,
    h_W_m2K=s.h_W_m2K)

port_exits(s::CoolingSolution) = s._ports_exit
base_solid(s::CoolingSolution) = s._solid_sdf
remaining_solid(s::CoolingSolution) =
    let solid = s._solid_sdf, ch = s._channel_sdf
        p -> sdf_subtract(solid(p), ch(p))
    end

# ─────────────────────────────────────────────────────────────

struct ManifoldSolution <: CEMSolution
    problem::ManifoldProblem
    pipe_radius_mm::Float32
    dp_Pa::Float32                    # perte de charge effective [Pa]
    branches::Vector{Tuple{Vec3,Vec3}}   # (from, to) per branch
    _geometry_sdf::Function
    _trunk_outer_sdf::Function   # solid pipe wall (ring+trunk, clipped to exterior)
    _bbox_min::Vec3
    _bbox_max::Vec3
    carved::Bool     # true = subtract from solid; false = additive pipe
end

geometry_sdf(s::ManifoldSolution) = s._geometry_sdf
trunk_outer_sdf(s::ManifoldSolution) = s._trunk_outer_sdf
bbox(s::ManifoldSolution) = (s._bbox_min, s._bbox_max)
physics(s::ManifoldSolution) = (n_branches=length(s.branches),
    pipe_radius_mm=s.pipe_radius_mm,
    dp_Pa=s.dp_Pa)

# Ports covered by this manifold (used to skip port_connectors in render_all)
function covered_ports(s::ManifoldSolution)
    prob = s.problem
    if prob.sinks isa CoolingSolution
        prob.direction == :distribute ? prob.sinks._ports_entry : prob.sinks._ports_exit
    elseif prob.sinks isa CEMSolution
        prob.direction == :distribute ? port_positions(prob.sinks) : port_exits(prob.sinks)
    else
        Vec3[]
    end
end

function remaining_solid(s::ManifoldSolution)
    up_sdf = s.problem.upstream !== nothing ? remaining_solid(s.problem.upstream) : nothing
    up_sdf === nothing && return geometry_sdf(s)
    s.carved ? (
        let u = up_sdf, g = s._geometry_sdf
            p -> sdf_subtract(u(p), g(p))
        end
    ) : up_sdf
end
base_solid(s::ManifoldSolution) = s.problem.upstream !== nothing ? base_solid(s.problem.upstream) : geometry_sdf(s)

# ─────────────────────────────────────────────────────────────


# ─────────────────────────────────────────────────────────────

"""
    InfillProblem(upstream, wall_margin_mm; min_volume_mm3, lattice_fn, lattice_t)

Fill the deep interior of the upstream solid with a lattice structure.
Only fills connected volumes that are:
  - entirely more than `wall_margin_mm` away from all surfaces
    (outer wall, channels, manifold cavities)
  - of total volume ≥ `min_volume_mm3` (filters out slivers)

The lattice is applied in voxel-space after all other carvings, so the
analysis is done on the actual remaining solid — no need for an analytical
`remaining_solid` SDF.

# Keyword arguments
- `min_volume_mm3` : minimum eligible zone volume [mm³] (default 500)
- `lattice_fn`     : `(p::Vec3, t::Float32) -> Float32`, negative inside
                     strut material.  Default: octet truss with L=4mm.
- `lattice_t`      : lattice thickness parameter (default 0f0)
"""
struct InfillProblem <: CEMProblem
    upstream::CEMSolution
    wall_margin_mm::Float32
    min_volume_mm3::Float32
    lattice_fn::Any     # (p::Vec3, t::Float32) -> Float32
    lattice_t::Float32
end

function InfillProblem(upstream, wall_margin;
    min_volume_mm3=500.0,
    lattice_fn=(p, t) -> sdf_octet_truss(p, 4.0f0, t),
    lattice_t=0.0)
    InfillProblem(upstream, Float32(wall_margin), Float32(min_volume_mm3),
        lattice_fn, Float32(lattice_t))
end

struct InfillSolution <: CEMSolution
    problem::InfillProblem
    _bbox_min::Vec3
    _bbox_max::Vec3
end

geometry_sdf(s::InfillSolution) = error("InfillSolution has no analytical SDF — use apply_infill!")
bbox(s::InfillSolution) = (s._bbox_min, s._bbox_max)
physics(s::InfillSolution) = (wall_margin_mm=s.problem.wall_margin_mm,
    min_volume_mm3=s.problem.min_volume_mm3)

# ─────────────────────────────────────────────────────────────

struct StructuralSolution <: CEMSolution
    problem::StructuralProblem
    wall_thickness_mm::Float32
    _source::CEMSolution   # original solution, unthickened
    _geometry_sdf::Function      # thickened geometry
    _bbox_min::Vec3
    _bbox_max::Vec3
end

geometry_sdf(s::StructuralSolution) = s._geometry_sdf
bbox(s::StructuralSolution) = (s._bbox_min, s._bbox_max)
# Delegate port protocol to the wrapped source
entry_sdf(s::StructuralSolution) = entry_sdf(s._source)
exit_sdf(s::StructuralSolution) = exit_sdf(s._source)
port_positions(s::StructuralSolution) = port_positions(s._source)
port_exits(s::StructuralSolution) = port_exits(s._source)
channel_radius(s::StructuralSolution) = channel_radius(s._source)
remaining_solid(s::StructuralSolution) = s._geometry_sdf
base_solid(s::StructuralSolution) = s._geometry_sdf
physics(s::StructuralSolution) = (wall_thickness_mm=s.wall_thickness_mm,
    safety_factor=s.problem.material.safety_factor)

# ─────────────────────────────────────────────────────────────

"""
    ChamberProblem(F_N, p_c_Pa; kwargs...)

Size the annular combustion chamber geometry and structural wall (no channels).
Use `ChamberCoolingProblem` to add cooling channels.

# Keyword arguments
- `wall_t_min_mm` : absolute minimum wall thickness floor [mm] (default 2.0, manufacturing)
- `R_max_ratio`   : dome max radius / cowl radius (default 1.5)
- `n_pts`         : path resolution hint (default 80)
- `σ_y_Pa`        : room-temperature yield strength [Pa] (default 1100e6 — Inconel 718)
- `safety_factor` : structural safety factor (default 2.5)
- `T_wall_K`      : operational hot-face temperature for σ_y knockdown [K] (default 1100)
- `cowl_factor`   : R_cowl_t / R_t_eq (default 1.5)
- `z_exit_offset_mm` / `z_entry_offset_mm` : channel path end offsets [mm]
"""
struct ChamberProblem <: CEMProblem
    F_N::Float64
    p_c_Pa::Float64
    wall_t_min_mm::Float64
    R_max_ratio::Float64
    n_pts::Int
    σ_y_Pa::Float64
    safety_factor::Float64
    T_wall_K::Float64
    z_exit_offset_mm::Float64
    z_entry_offset_mm::Float64
    cowl_factor::Float64
    dome_shape::Symbol
    L_star::Float64
end

function ChamberProblem(F_N, p_c_Pa;
    wall_t_min_mm=2.0,
    R_max_ratio=1.5,
    n_pts=80,
    σ_y_Pa=1100e6,
    safety_factor=2.5,
    T_wall_K=1100.0,
    z_exit_offset_mm=1.0,
    z_entry_offset_mm=1.0,
    cowl_factor=1.5,
    dome_shape=:cosine,
    L_star=1.2)
    ChamberProblem(Float64(F_N), Float64(p_c_Pa),
        Float64(wall_t_min_mm), Float64(R_max_ratio),
        Int(n_pts), Float64(σ_y_Pa), Float64(safety_factor),
        Float64(T_wall_K),
        Float64(z_exit_offset_mm), Float64(z_entry_offset_mm),
        Float64(cowl_factor), Symbol(dome_shape), Float64(L_star))
end

"""
    _interp_linear(x, xs, ys) → Float32

Piecewise-linear interpolation with clamp at both ends.
"""
@inline function _interp_linear(x::Float32, xs, ys)::Float32
    n = length(xs)
    x <= xs[1] && return ys[1]
    x >= xs[n] && return ys[n]
    lo, hi = 1, n
    while lo < hi - 1
        mid = (lo + hi) >>> 1
        xs[mid] <= x ? (lo = mid) : (hi = mid)
    end
    t = (x - xs[lo]) / (xs[lo+1] - xs[lo])
    ys[lo] + t * (ys[lo+1] - ys[lo])
end

# Inconel 718 yield strength knockdown vs temperature
# Data points: room temp → high temp degradation
function _inconel718_σy_knockdown(T_K::Float64)
    T_pts = Float32[293, 600, 700, 800, 900, 1000, 1100, 1200]
    k_pts = Float32[1.000, 0.950, 0.870, 0.750, 0.600, 0.430, 0.250, 0.120]
    Float64(_interp_linear(Float32(clamp(T_K, 293.0, 1200.0)), T_pts, k_pts))
end

struct ChamberSolution <: CEMSolution
    problem::ChamberProblem
    _geometry_sdf::Function   # chamber shell (walls only, no channels)
    _bbox_min::Vec3
    _bbox_max::Vec3
    _params::NamedTuple   # wall_t_mm, R_c_mm, R_cowl_t_mm, z_exit_mm, z_fond_mm
end

geometry_sdf(s::ChamberSolution) = s._geometry_sdf
bbox(s::ChamberSolution) = (s._bbox_min, s._bbox_max)
base_solid(s::ChamberSolution) = s._geometry_sdf
remaining_solid(s::ChamberSolution) = s._geometry_sdf
physics(s::ChamberSolution) = s._params


# ─────────────────────────────────────────────────────────────
# ChamberCoolingProblem — NLP cooling design for annular chamber
# ─────────────────────────────────────────────────────────────

"""
    ChamberCoolingProblem(chamber::ChamberSolution; kwargs...)

NLP cooling design for an annular combustion chamber.
Optimises `(n_channels, spiral_turns, channel_height)` to minimise wall temperature
under dp and T_wall constraints.  Returns a `CoolingSolution`.

Channel height `b_ch` is a free NLP variable in `[b_ch_min_mm, b_ch_max_mm]`.
Final wall thickness: `max(structural_t_lame, 2·e_land_min_mm + b_ch_opt)`.

# Keyword arguments
- `combustion`          : combustion gas preset (default `LOX_RP1`)
- `fluid`               : coolant preset (default `LOX`)
- `Q_flow_m3s`          : total coolant flow rate [m³/s] (default 8e-5)
- `dp_max_Pa_ch`        : max pressure drop across channels [Pa] (default 10_000)
- `T_wall_max_K`        : max hot-face wall temperature [K] (default 1150)
- `T_cool_in_K`         : coolant inlet temperature [K] (default 293)
- `n_channels`          : number of channels (nothing = auto NLP)
- `pitch_factor`        : max pitch / channel_width (default 1.5)
- `channel_aspect_ratio`: width/height ratio (1.0 = circular, default 4.0)
- `e_land_min_mm`       : minimum land thickness each side of channel [mm] (default 0.8)
- `b_ch_min_mm`         : minimum channel height [mm] (default 0.5)
- `b_ch_max_mm`         : maximum channel height [mm] (default 6.0)
- `n_pts`               : path resolution (default 80)
- `λ_wall_W_mK`         : wall thermal conductivity [W/(m·K)] (default 326 — GRCop-42)
"""
struct ChamberCoolingProblem <: CEMProblem
    chamber::ChamberSolution
    combustion::Any
    fluid::Any
    Q_flow_m3s::Float64
    dp_max_Pa_ch::Float64
    T_wall_max_K::Float64
    T_cool_in_K::Float64
    n_channels::Int          # 0 = auto
    pitch_factor::Float64
    channel_aspect_ratio::Float64
    e_land_min_mm::Float64
    b_ch_min_mm::Float64
    b_ch_max_mm::Float64
    n_pts::Int
    λ_wall_W_mK::Float64
end

function ChamberCoolingProblem(chamber::ChamberSolution;
    combustion=LOX_RP1,
    fluid=LOX,
    Q_flow_m3s=8e-5,
    dp_max_Pa_ch=10_000.0,
    T_wall_max_K=1150.0,
    T_cool_in_K=293.0,
    n_channels=nothing,
    pitch_factor=1.5,
    channel_aspect_ratio=4.0,
    e_land_min_mm=0.8,
    b_ch_min_mm=0.5,
    b_ch_max_mm=6.0,
    n_pts=80,
    λ_wall_W_mK=326.0)
    n_ch = n_channels !== nothing ? Int(n_channels) : 0
    ChamberCoolingProblem(chamber, combustion, fluid,
        Float64(Q_flow_m3s), Float64(dp_max_Pa_ch),
        Float64(T_wall_max_K), Float64(T_cool_in_K),
        n_ch, Float64(pitch_factor), Float64(channel_aspect_ratio),
        Float64(e_land_min_mm), Float64(b_ch_min_mm), Float64(b_ch_max_mm),
        Int(n_pts), Float64(λ_wall_W_mK))
end

# ─────────────────────────────────────────────────────────────
# SpikeCoolingProblem — NLP-optimised cooling for aerospike
# ─────────────────────────────────────────────────────────────

"""
    SpikeCoolingProblem(F_N, p_c_Pa; kwargs...)

NLP-optimised cooling layout for an aerospike spike body.
Optimises `(n_channels, channel_radius_mm, channel_depth_mm)` via JuMP/Ipopt
to minimise wall temperature under pressure-drop and packing constraints.

The solve method delegates to `CoolingProblem` with the optimised parameters,
returning a standard `CoolingSolution`.
"""
struct SpikeCoolingProblem <: CEMProblem
    # Engine
    F_N::Float64
    p_c_Pa::Float64
    cowl_factor::Float64
    gamma_c::Float64
    T_c_K::Float64
    mu_g::Float64
    cp_g_gas::Float64
    Pr_g::Float64
    c_star::Float64
    # Coolant
    fluid::Any
    Q_flow_m3s::Float64
    T_cool_in_K::Float64
    # Constraints
    dp_max_Pa::Float64
    T_wall_max_K::Float64
    # Variable bounds
    n_min::Int
    n_max::Int              # 0 = auto from packing
    r_min_mm::Float64
    r_max_mm::Float64
    d_min_mm::Float64
    d_max_mm::Float64
    # Manual overrides (0 = NLP decides)
    n_channels::Int
    channel_radius_mm::Float64
    channel_depth_mm::Float64
    # Wall material
    λ_wall_W_mK::Float64
    # Path generation
    path_method::Symbol
    resolution::Float32
    cap_h_entry::Float32
    cap_h_exit::Float32
    # Chamber coupling: spike body height = chamber z_fond (required)
    chamber_z_fond_mm::Float64
    # Spiral turns for :screw path method (signed: positive = CCW)
    spiral_turns::Float64
end

function SpikeCoolingProblem(F_N, p_c_Pa, chamber_z_fond_mm::Real;
    combustion      = LOX_RP1,
    cowl_factor     = 1.5,
    gamma_c         = combustion.gamma,
    T_c_K           = combustion.T_c_K,
    mu_g            = combustion.mu_g,
    cp_g_gas        = combustion.cp_g,
    Pr_g            = combustion.Pr_g,
    c_star          = combustion.c_star,
    fluid           = LOX,
    Q_flow_m3s      = 2e-5,
    T_cool_in_K     = 90.0,
    dp_max_Pa       = 50_000.0,
    T_wall_max_K    = 1150.0,
    n_min           = 0,        # 0 = auto
    n_max           = 0,        # 0 = auto
    r_min_mm        = 0.3,
    r_max_mm        = 3.0,
    d_min_mm        = 0.5,
    d_max_mm        = 5.0,
    n_channels      = 0,        # 0 = NLP decides
    channel_radius_mm = 0.0,    # 0 = NLP decides
    channel_depth_mm  = 0.0,    # 0 = NLP decides
    λ_wall_W_mK     = 11.0,
    path_method      = :screw,
    resolution       = 0.5f0,
    cap_h_entry      = 8.0f0,
    cap_h_exit       = 3.0f0,
    spiral_turns     = 1.0)

    SpikeCoolingProblem(
        Float64(F_N), Float64(p_c_Pa), Float64(cowl_factor),
        Float64(gamma_c), Float64(T_c_K), Float64(mu_g),
        Float64(cp_g_gas), Float64(Pr_g), Float64(c_star),
        fluid, Float64(Q_flow_m3s), Float64(T_cool_in_K),
        Float64(dp_max_Pa), Float64(T_wall_max_K),
        Int(n_min), Int(n_max),
        Float64(r_min_mm), Float64(r_max_mm),
        Float64(d_min_mm), Float64(d_max_mm),
        Int(n_channels), Float64(channel_radius_mm), Float64(channel_depth_mm),
        Float64(λ_wall_W_mK),
        Symbol(path_method), Float32(resolution),
        Float32(cap_h_entry), Float32(cap_h_exit),
        Float64(chamber_z_fond_mm),
        Float64(spiral_turns))
end

# Convenience constructor: derive chamber_z_fond_mm from a ChamberSolution
function SpikeCoolingProblem(F_N, p_c_Pa, chamber::CEMSolution; kwargs...)
    SpikeCoolingProblem(F_N, p_c_Pa, Float64(physics(chamber).z_fond_mm); kwargs...)
end

# ─────────────────────────────────────────────────────────────
# JunctionProblem / JunctionSolution
# ─────────────────────────────────────────────────────────────

"""
    JunctionProblem(spike, chamber; smooth_k=2.0)

Assemblage géométrique spike ↔ chambre de combustion.
Les deux solutions doivent partager le même repère (z=0 au col/bec).

`smooth_k` (mm) : rayon de lissage pour la smooth union des SDFs.
0 = union dure (min).
"""
struct JunctionProblem <: CEMProblem
    spike::CEMSolution
    chamber::CEMSolution
    smooth_k::Float32
end

JunctionProblem(spike::CEMSolution, chamber::CEMSolution; smooth_k=2.0) =
    JunctionProblem(spike, chamber, Float32(smooth_k))

struct JunctionSolution <: CEMSolution
    problem::JunctionProblem
    _geometry_sdf::Function   # smooth union des solides complets
    _remaining_sdf::Function   # smooth union des remaining_solids (canaux creusés)
    _bbox_min::Vec3
    _bbox_max::Vec3
    params::NamedTuple
end

geometry_sdf(s::JunctionSolution) = s._geometry_sdf
remaining_solid(s::JunctionSolution) = s._remaining_sdf
bbox(s::JunctionSolution) = (s._bbox_min, s._bbox_max)
physics(s::JunctionSolution) = s.params

function solve(prob::JunctionProblem; verbose=true)
    sp = prob.spike
    ch = prob.chamber
    k = prob.smooth_k

    sp_geo = geometry_sdf(sp)
    ch_geo = geometry_sdf(ch)
    sp_rem = remaining_solid(sp)
    ch_rem = remaining_solid(ch)

    geo_sdf = k > 0.0f0 ? let a = sp_geo, b = ch_geo, k = k
        p -> sdf_smooth_union(a(p), b(p), k)
    end :
              let a = sp_geo, b = ch_geo
        p -> min(a(p), b(p))
    end
    rem_sdf = k > 0.0f0 ? let a = sp_rem, b = ch_rem, k = k
        p -> sdf_smooth_union(a(p), b(p), k)
    end :
              let a = sp_rem, b = ch_rem
        p -> min(a(p), b(p))
    end

    sp_bmin, sp_bmax = bbox(sp)
    ch_bmin, ch_bmax = bbox(ch)
    bmin = Vec3(min(sp_bmin[1], ch_bmin[1]), min(sp_bmin[2], ch_bmin[2]), min(sp_bmin[3], ch_bmin[3]))
    bmax = Vec3(max(sp_bmax[1], ch_bmax[1]), max(sp_bmax[2], ch_bmax[2]), max(sp_bmax[3], ch_bmax[3]))

    if verbose
        ch_p = physics(ch)
        sp_p = physics(sp)
        @printf("JunctionSolution — z=[%.1f, %.1f]mm  smooth_k=%.1fmm\n", bmin[3], bmax[3], k)
        if haskey(ch_p, :R_cowl_t_mm) && haskey(sp_p, :R_spike_t)
            gap = Float32(ch_p.R_cowl_t_mm) - Float32(sp_p.R_spike_t)
            @printf("  R_spike_t=%.2fmm  R_cowl_t=%.2fmm  throat_gap=%.2fmm%s\n",
                sp_p.R_spike_t, ch_p.R_cowl_t_mm, gap,
                gap < 0 ? "  ⚠ PÉNÉTRATION" : "  ✓")
        end
    end

    params = (smooth_k_mm=k,)
    JunctionSolution(prob, geo_sdf, rem_sdf, bmin, bmax, params)
end

function render_all(sol::JunctionSolution;
    prefix="junction",
    resolution=0.5f0,
    output_dir="output",
    carved_manifolds=ManifoldSolution[])

    solid_path = joinpath(output_dir, "$(prefix)_solid.stl")
    ch_path = joinpath(output_dir, "$(prefix)_channels.stl")
    bmin, bmax = bbox(sol)

    println("\n=== render JunctionSolution → $solid_path ===")
    grid, xs, ys, zs = voxelize(sol._remaining_sdf, bmin, bmax, Float32(resolution); sparse=false)
    ch_grid = fill(1.0f0, size(grid))

    for mani in carved_manifolds
        mani.carved || continue
        (mbmin, mbmax) = bbox(mani)
        paint_sdf!(grid, xs, ys, zs, mani._trunk_outer_sdf, mbmin, mbmax)
        carve_sdf!(grid, xs, ys, zs, mani._geometry_sdf, mbmin, mbmax)
        paint_sdf!(ch_grid, xs, ys, zs, mani._geometry_sdf, mbmin, mbmax)
    end
    export_stl(grid, xs, ys, zs, solid_path)

    # Canaux : paint depuis les deux sous-solutions
    sp = sol.problem.spike
    ch = sol.problem.chamber
    if sp isa CoolingSolution
        paint_sdf!(ch_grid, xs, ys, zs, sp._channel_sdf, bmin, bmax)
    end
    if ch isa CoolingSolution
        paint_sdf!(ch_grid, xs, ys, zs, ch._channel_sdf, bmin, bmax)
    end
    export_stl(ch_grid, xs, ys, zs, ch_path)
    println("STL : $ch_path")

    return sol
end

function Base.show(io::IO, s::JunctionSolution)
    bmin, bmax = bbox(s)
    @printf(io, "JunctionSolution  z=[%.1f, %.1f]mm  smooth_k=%.1fmm",
        bmin[3], bmax[3], s.params.smooth_k_mm)
end

# ─────────────────────────────────────────────────────────────
# PRIVATE HELPERS
# ─────────────────────────────────────────────────────────────

# Extract SDF from any source: CEMSolution or raw function
_as_sdf(s::CEMSolution) = geometry_sdf(s)
_as_sdf(f) = f

# Inner radius representative of the part (for Lamé's formula)
_inner_radius_mm(s::SpikeSolution) = Float64(s.params.R_c)
_inner_radius_mm(s::StructuralSolution) = _inner_radius_mm(s._source)
_inner_radius_mm(::CEMSolution) = error("Cannot infer inner radius from this solution type")

# ─── Cooling channel sizing ───────────────────────────────────────────────────
# D is a design choice (from CoolingProblem.channel_d_mm).
# n_ch is increased from n_ch_min until dp ≤ dp_max.
# Returns (d_mm, n_ch, dp_Pa, h_W_m2K).
function _size_cooling_channels(Q_flow_m3s, dp_max_Pa, n_ch_min,
    D_m, ρ, μ, k_f, Pr, L_m)
    n_ch = n_ch_min
    for _ in 1:20
        Q_ch = Q_flow_m3s / n_ch
        v = Q_ch / (π * (D_m / 2)^2)
        Re = ρ * v * D_m / μ
        f = Re > 2300 ? 0.316 * Re^(-0.25) : 64 / max(Re, 1.0)
        dp = f * (L_m / D_m) * (ρ * v^2 / 2)
        if dp <= dp_max_Pa
            Nu = 0.023 * max(Re, 10.0)^0.8 * Pr^0.4
            h = Nu * k_f / D_m
            return D_m * 1e3, n_ch, dp, h
        end
        n_ch += 1
    end
    error("Cannot satisfy dp_max starting from n=$n_ch_min channels — increase channel_d_mm or dp_max_Pa")
end

# Auto channel count: distribute channels around the mean circumference given
# a target channel radius r_mm [mm].  Falls back to prob.n_channels when
# auto_n_channels is false or profile_fn is not set.
function _auto_n_channels(prob::CoolingProblem, r_mm::Float64, bmin::Vec3, bmax::Vec3)
    prob.auto_n_channels && prob.profile_fn !== nothing || return prob.n_channels
    zb = prob.z_base !== nothing ? prob.z_base : Float64(bmin[3])
    zt = prob.z_tip  !== nothing ? prob.z_tip  : Float64(bmax[3])
    R_mean = mean(prob.profile_fn(z) for z in range(zt, zb; length=50))
    max(1, floor(Int, 2π * R_mean / (2 * r_mm * prob.pitch_factor)))
end

# ─── Fluid property extraction ────────────────────────────────────────────────
# Works with both NamedTuple presets (LOX, WATER_60C…) and FluidProps structs.
_fluid_ρμ(f) = (f.ρ, f.μ)
_get_fluid(p::CoolingProblem) = p.fluid
_get_fluid(p::ChamberCoolingProblem) = p.fluid
_get_fluid(::CEMProblem) = nothing
_fluid_from_sinks(sinks) =
    sinks isa CoolingSolution ? _get_fluid(sinks.problem) :
    sinks isa CEMSolution ? nothing : nothing

# ─── Manifold pipe sizing ─────────────────────────────────────────────────────
# Returns inner radius [mm] satisfying dp ≤ dp_max_Pa.
function _size_manifold_pipe(Q_m3s, dp_max_Pa, L_m, ρ, μ)
    # NLP 1D (JuMP/Ipopt) : rayon minimal r [m] tel que dp(r) ≤ dp_max_Pa
    #
    # Darcy-Weisbach (Blasius, turbulent) :
    #   v(r)  = Q / (π r²)         vitesse dans le tuyau
    #   Re(r) = 2ρvr/μ             Reynolds (D_h = 2r pour section circulaire)
    #   f(r)  = 0.316 Re⁻⁰·²⁵     facteur de friction Blasius
    #   dp(r) = f × (L/2r) × ρv²/2  perte de charge Darcy-Weisbach
    #
    # dp est monotone décroissant en r → le minimum de r actif sur la contrainte
    # dp(r) = dp_max est bien posé pour Ipopt.

    _v = r -> Q_m3s / (π * r^2)
    _Re = r -> 2.0 * ρ * _v(r) * r / μ
    _f = r -> 0.316 * _Re(r)^(-0.25)
    _dp = r -> _f(r) * (L_m / (2.0 * r)) * ρ * _v(r)^2 / 2.0

    model = Model(Ipopt.Optimizer)
    set_silent(model)

    @variable(model, 5e-4 <= r <= 0.1, start = 5e-3)   # 0.5 mm … 100 mm

    @operator(model, op_dp_pipe, 1, _dp)
    @constraint(model, op_dp_pipe(r) <= dp_max_Pa)
    @objective(model, Min, r)

    optimize!(model)

    stat = termination_status(model)
    conv = stat ∈ (JuMP.MOI.LOCALLY_SOLVED, JuMP.MOI.OPTIMAL, JuMP.MOI.ALMOST_LOCALLY_SOLVED) &&
           has_values(model)
    Float32(clamp(conv ? value(r) : 5e-3, 5e-4, 0.1) * 1e3)   # → mm
end

# ─────────────────────────────────────────────────────────────
# SOLVERS
# ─────────────────────────────────────────────────────────────

"""
    solve(::SpikeProblem; verbose=true) → SpikeSolution

Sizes the aerospike and builds its SDF geometry.
Requires `cem_aerospike.jl` to be included.
"""
function solve(prob::SpikeProblem; verbose=true)
    params = size_aerospike(prob.thrust_N, prob.p_c_Pa;
        gamma=prob.gamma,
        T_c=prob.T_c_K,
        M_mol=prob.M_mol,
        expansion_ratio=prob.expansion_ratio,
        truncation=prob.truncation,
        wall_t=prob.wall_t_mm,
        L_star=prob.L_star_m,
        contraction_ratio=prob.contraction_ratio)

    sdf_full = aerospike_scene(params)

    # Wall layer: spike body minus its inner core (shrunk by wall_t)
    wt = Float32(prob.wall_t_mm)
    entry_fn = p -> aerospike_spike(p, params)
    # Inner core: spike with a smaller plug radius
    shrunk = merge(params, (
        R_t=params.R_t - wt / 1000.0f0,
        R_cowl_in=params.R_cowl_in - wt / 1000.0f0,
    ))
    exit_fn = p -> aerospike_spike(p, shrunk)
    wall_fn = p -> sdf_subtract(entry_fn(p), exit_fn(p))

    margin = Float32(params.R_c + params.wall_t + 5.0)
    bmin = Vec3(-margin, -margin,
        Float32(-(params.L_spike + params.L_conv + 5.0)))
    bmax = Vec3(margin, margin,
        Float32(params.L_c + params.wall_t + 5.0))

    verbose && @printf(
        "SpikeProblem solved\n  R_throat = %.2f mm  L_spike = %.2f mm  Isp = %.1f s\n",
        params.R_t * 1000, params.L_spike * 1000, params.Isp)

    SpikeSolution(prob, params, sdf_full, wall_fn, entry_fn, exit_fn, bmin, bmax)
end

# ─────────────────────────────────────────────────────────────

"""
    solve(::CoolingProblem; verbose) → CoolingSolution

Sizes channels (Dittus-Boelter / Darcy-Weisbach) then places them as geodesic
surface-coverage paths via harmonic map on a thin shell.
"""
function solve(prob::CoolingProblem; verbose::Bool=true)

    # ── Entry / exit zones ────────────────────────────────────────────────────
    entry_fn = prob.entry_zone !== nothing ? prob.entry_zone :
               prob.hot_surface_sdf isa CEMSolution ? entry_sdf(prob.hot_surface_sdf) : nothing
    exit_fn = prob.exit_zone !== nothing ? prob.exit_zone :
              prob.hot_surface_sdf isa CEMSolution ? exit_sdf(prob.hot_surface_sdf) : nothing

    entry_fn !== nothing || error("CoolingProblem: no entry zone — provide entry_zone=")
    exit_fn !== nothing || error("CoolingProblem: no exit zone  — provide exit_zone=")

    # ── Bounding box ──────────────────────────────────────────────────────────
    (bmin, bmax) = if prob.bbox_min !== nothing
        (prob.bbox_min, prob.bbox_max)
    elseif prob.hot_surface_sdf isa CEMSolution
        bbox(prob.hot_surface_sdf)
    else
        error("bbox_min/bbox_max required when hot_surface_sdf is a raw SDF function")
    end

    # ── Channel sizing ────────────────────────────────────────────────────────
    fl = prob.fluid
    L_m = Float64(norm(bmax - bmin)) * 1e-3   # rough path length estimate

    # Auto n_channels: pre-size with placeholder diameter, then refine with solved D_m
    r_pre  = prob.channel_d_mm > 0 ? prob.channel_d_mm / 2 : 1.0
    n_pre  = _auto_n_channels(prob, r_pre, bmin, bmax)

    Q_ch_est = prob.Q_flow_m3s / max(n_pre, 1)
    D_m = if prob.channel_d_mm > 0
        prob.channel_d_mm * 1e-3
    else
        D_dp = channel_diameter_from_dp(Q_ch_est, prob.dp_max_Pa, L_m, fl.ρ, fl.μ)
        # D_re = max D for Re ≥ Re_min; optimal choice is D_dp (min D → max Re → max h)
        # warn only if dp forces D > D_re (laminar flow unavoidable at this budget)
        D_re = prob.Re_min > 0 ? 4 * fl.ρ * Q_ch_est / (π * prob.Re_min * fl.μ) : Inf
        D_dp > D_re && @warn "Spike: dp budget forces laminar Re; increase dp_max_Pa or n_channels"
        D_dp
    end

    n_target = _auto_n_channels(prob, D_m * 1e3 / 2, bmin, bmax)

    d_mm, n_ch, dp, h = _size_cooling_channels(
        prob.Q_flow_m3s, prob.dp_max_Pa, n_target,
        D_m, fl.ρ, fl.μ, fl.k, fl.Pr, L_m)

    verbose && @printf(
        "CoolingProblem — d=%.2f mm  depth=%.1f mm  n=%d  dp=%.0f Pa  h=%.0f W/m²K\n",
        d_mm, prob.channel_depth_mm, n_ch, dp, h)

    # ── Surface coverage paths (geodesic on thin shell) ───────────────────────
    hot_sdf = _as_sdf(prob.hot_surface_sdf)
    solid_fn = prob.solid !== nothing ? _as_sdf(prob.solid) :
               prob.hot_surface_sdf isa CEMSolution ? geometry_sdf(prob.hot_surface_sdf) :
               nothing
    paths      = Vector{Vec3}[]
    all_frames = Vector{Motor}[]
    if prob.path_method === :screw
        prob.profile_fn !== nothing ||
            error("CoolingProblem: profile_fn= required for path_method=:screw")
        zb = Float32(prob.z_base !== nothing ? prob.z_base : Float64(bmin[3]))
        zt = Float32(prob.z_tip  !== nothing ? prob.z_tip  : Float64(bmax[3]))
        depth  = Float32(prob.channel_depth_mm)
        r_ch   = Float32(d_mm / 2)
        # Clamp zt so profile_fn(zt) ≥ depth + 2*r_ch + 1mm (channel fits without going negative)
        r_threshold = depth + 2f0 * r_ch + 1.0f0
        if prob.profile_fn !== nothing
            z_scan = zt
            while z_scan < zb - Float32(d_mm) && Float32(prob.profile_fn(Float64(z_scan))) < r_threshold
                z_scan += Float32(d_mm)
            end
            zt = z_scan
        end
        n_pts  = max(50, round(Int, abs(zt - zb) / Float32(d_mm) * 4))
        dz     = (zt - zb) / Float32(n_pts - 1)
        turns  = Float64(prob.spiral_strength) * Float64(prob.spiral_dir)
        dθ     = Float32(2π * turns / (n_pts - 1))
        # ── Build ref channel via screw_motors (radial offset) ──────
        # clip_sdf in carve_sdf_local! handles surface clipping,
        # so a simple radial offset is sufficient here.
        D_off  = Float64(depth + r_ch)
        pf_fn  = prob.profile_fn
        r_fn   = k -> Float32(pf_fn(Float64(zb) + k * Float64(dz)) - D_off)
        p0     = Vec3(r_fn(0), 0f0, zb)
        ref_motors = screw_motors(p0, n_pts - 1, pga_zaxis()..., dθ, dz, r_fn)
        all_motors = radial_motors(ref_motors, n_ch - 1, pga_zaxis()...)
        all_frames = Vector{Motor}[ms for ms in all_motors]
        paths      = [Vec3[motor_origin(M) for M in ms] for ms in all_motors]
    elseif prob.path_method === :field
        _pw_field = let D = Float32(d_mm), nc = n_ch, pf = Float32(prob.pitch_factor)
            p -> pf * nc * D / (2.0f0 * π * max(sqrt(p[1]^2 + p[2]^2), D))
        end
        _L_field = Float32(bmax[3] - bmin[3])
        _r_path = Float32((bmax[1] - bmin[1]) / 2)
        _n_steps = max(10_000,
            ceil(Int, 1.5f0 * (_L_field / Float32(d_mm)) *
                      (2.0f0 * π * _r_path) / (prob.resolution * 0.4f0)))
        paths = field_coverage_paths(
            hot_sdf, entry_fn, exit_fn, n_ch;
            channel_depth=Float32(prob.channel_depth_mm),
            channel_d=Float32(d_mm),
            bbox_min=bmin,
            bbox_max=bmax,
            resolution=prob.resolution,
            solid_sdf=solid_fn,
            progress_weight=_pw_field,
            spiral_dir=Float32(prob.spiral_dir >= 0 ? 1.0 : -1.0),
            n_steps=_n_steps)
        fixed_up_field = prob.cross_section !== nothing
        all_frames = Vector{Motor}[pts_to_motors(p; up=Vec3(0f0,0f0,1f0), fixed_up=fixed_up_field)
                                   for p in paths if length(p) >= 2]
    else
        error("CoolingProblem: unknown path_method=$(prob.path_method), use :screw or :field")
    end

    # ── Carve channels into solid ─────────────────────────────────────────────
    solid_sdf = if solid_fn !== nothing
        solid_fn
    else
        error("solid= required to carve channels when hot_surface_sdf is a raw function")
    end

    prof = prob.cross_section !== nothing ? prob.cross_section : profile_circle(Float32(d_mm / 2))
    ch_sdf_raw = channels_sdf(all_frames, prof)
    # Clip channel SDF to solid boundary so visualisation doesn't protrude outside
    ch_sdf = let s=solid_sdf, c=ch_sdf_raw; p -> max(s(p), c(p)) end
    cooled = p -> sdf_subtract(solid_sdf(p), ch_sdf_raw(p))

    ports_in  = [path[1]   for path in paths]
    ports_out = [path[end] for path in paths]

    r_bound_ch = prob.cross_section !== nothing ? Float32(d_mm) : Float32(d_mm / 2)
    cm = 3f0 * prob.resolution
    _carve_fn = let ps=paths, r=Float32(d_mm / 2), cs=solid_sdf, clip_m=cm
        (sg, cg, xss, yss, zss) -> carve_channels_cps!(sg, cg, xss, yss, zss, ps, r;
                                                         wall_t=0.1, clip_sdf=cs, clip_margin=clip_m)
    end

    CoolingSolution(prob, Float32(d_mm / 2), n_ch, dp, h,
        paths, all_frames, cooled, ch_sdf, solid_sdf, _carve_fn, bmin, bmax,
        ports_in, ports_out)
end

# ─────────────────────────────────────────────────────────────

"""
    solve(::ManifoldProblem; verbose=true) → ManifoldSolution

Routes straight hollow pipe segments from trunk to each sink port.
"""
function solve(prob::ManifoldProblem; verbose=true)
    # ── 1. Extract sink positions ─────────────────────────────────────────────
    raw_sinks = if prob.sinks isa CoolingSolution
        prob.direction == :distribute ? prob.sinks._ports_entry :
        prob.sinks._ports_exit
    elseif prob.sinks isa CEMSolution
        prob.direction == :distribute ? port_positions(prob.sinks) :
        port_exits(prob.sinks)
    else
        collect(Vec3, prob.sinks)
    end
    isempty(raw_sinks) && error("ManifoldProblem: no sink positions found")

    # ── 2. Pipe sizing ────────────────────────────────────────────────────────
    n = length(raw_sinks)
    Q_ch = prob.flow_rate_m3s / n
    fl = _fluid_from_sinks(prob.sinks)
    ρ_f, μ_f = fl !== nothing ? _fluid_ρμ(fl) : (1000.0, 1e-3)  # fallback: water

    # ── 3. Topology ───────────────────────────────────────────────────────────
    topo = prob.topology
    carved = topo === :plenum || topo === :annular || topo === :dome

    if carved
        # Effective hydraulic length depends on topology:
        # - :annular  → half circumference of the torus (π·R_ring) — fluid distributes around ring
        # - :plenum   → trunk length (axial tube feeds a sphere)
        # - :dome     → trunk length (axial tube feeds a dome)
        L_trunk = Float64(norm(prob.trunk_pos - Vec3(0.0f0, 0.0f0,
            Float32(sum(s[3] for s in raw_sinks) / n)))) * 1e-3
        L_eff = if topo === :annular
            R_ring_est = sum(sqrt(s[1]^2 + s[2]^2) for s in raw_sinks) / n * 1e-3   # m
            π * max(R_ring_est, 1e-3)
        else
            max(L_trunk, 1e-3)
        end
        r_in = _size_manifold_pipe(prob.flow_rate_m3s, prob.dp_max_Pa, L_eff, ρ_f, μ_f)
        # Manifold tube must be at least as wide as the channels it feeds
        r_ch = prob.sinks isa CEMSolution ? Float32(channel_radius(prob.sinks)) : 0f0
        r_in = max(r_in, r_ch)
        r_out = Float32(r_in)   # carved topology: no separate wall

        # Use base_solid so the collector can overlap channels
        # but is still prevented from breaking through the outer wall.
        up_base = prob.upstream !== nothing ? base_solid(prob.upstream) : nothing

        r_wall = Float32(prob.pipe_wall_t)

        if topo === :plenum
            cavity_sdf, branches, pcenter, r_coll = manifold_plenum(prob.trunk_pos, raw_sinks, Float32(r_in);
                solid_sdf=up_base,
                wall_margin=prob.wall_margin)
            all_pts = vcat([prob.trunk_pos, pcenter], raw_sinks)
            pad = r_coll + 2.0f0
            trunk_seg = (pcenter, prob.trunk_pos)
        elseif topo === :annular
            torus_inner_sdf, trunk_seg_ann, ring_center, R_ring, elbow_outer =
                manifold_annular(prob.trunk_pos, raw_sinks, Float32(r_in);
                    solid_sdf=up_base,
                    wall_margin=prob.wall_margin,
                    z_ring_offset=prob.z_ring_offset,
                    trunk_exit=prob.trunk_exit,
                    trunk_exit_dir=prob.trunk_exit_dir,
                    wall_t=r_wall,
                    coaxial_inner_r=prob.coaxial_inner_r)
            # cavity_sdf = fluid channel (torus inner + trunk inner, already unioned)
            cavity_sdf = torus_inner_sdf
            branches = [trunk_seg_ann]
            trunk_seg = trunk_seg_ann
            all_pts = vcat([prob.trunk_pos, ring_center], raw_sinks)
            pad = R_ring + Float32(r_in) + r_wall + prob.coaxial_inner_r + 4.0f0
        else  # :dome
            cavity_sdf, branches, dcenter, R_dome = manifold_dome(prob.trunk_pos, raw_sinks, Float32(r_in);
                solid_sdf=up_base,
                wall_margin=prob.wall_margin)
            all_pts = vcat([prob.trunk_pos, dcenter], raw_sinks)
            pad = R_dome + 2.0f0
            trunk_seg = (dcenter, prob.trunk_pos)
        end
        sdf_fn = cavity_sdf

        # Solid walled pipe painted before carving — clipped to exterior of body.
        # For :annular: union of torus outer shell + trunk capsule, both exterior-clipped.
        # For :plenum/:dome: just the trunk capsule, exterior-clipped.
        r_outer_val = Float32(r_in) + r_wall
        trunk_outer_fn = if topo === :annular
            let rc = ring_center, R = R_ring, r_o = r_outer_val,
                A = trunk_seg[1], B = trunk_seg[2], bs = up_base, eo = elbow_outer

                function (p::Vec3)
                    # Torus outer shell (r = r_in + wall_t) — always circular at the ring
                    q = p - rc
                    d_tor = sqrt((sqrt(q[1]^2 + q[2]^2) - R)^2 + q[3]^2) - r_o
                    # Trunk exit: elbow_outer (circular or coaxial annular) or straight capsule
                    d_cap = eo !== nothing ? eo(p) : sdf_capsule(p, A, B, r_o)
                    # Union, clipped to exterior
                    d_pipe = min(d_tor, d_cap)
                    bs !== nothing ? max(d_pipe, -bs(p)) : d_pipe
                end
            end
        elseif up_base !== nothing
            let A = trunk_seg[1], B = trunk_seg[2], r = r_outer_val, bs = up_base
                p -> max(sdf_capsule(p, A, B, r), -bs(p))
            end
        else
            let A = trunk_seg[1], B = trunk_seg[2], r = r_outer_val
                p -> sdf_capsule(p, A, B, r)
            end
        end

    else
        branches = if topo === :star
            manifold_star(prob.trunk_pos, raw_sinks)
        elseif topo === :mst || topo === :auto
            manifold_mst(prob.trunk_pos, raw_sinks)
        else
            @warn "ManifoldProblem: topology :$topo not yet implemented, falling back to :mst"
            manifold_mst(prob.trunk_pos, raw_sinks)
        end

        L_eff = Float64(mean(norm(b - a) for (a, b) in branches)) * 1e-3
        r_in = _size_manifold_pipe(Q_ch, prob.dp_max_Pa, L_eff, ρ_f, μ_f)
        r_ch = prob.sinks isa CEMSolution ? Float32(channel_radius(prob.sinks)) : 0f0
        r_in = max(r_in, r_ch)
        r_out = Float32(r_in + Float32(prob.pipe_wall_t))

        sdf_fn = let branches = branches, r_in = r_in, r_out = r_out
            p -> begin
                d = typemax(Float32)
                for (A, B) in branches
                    outer = sdf_capsule(p, A, B, r_out)
                    inner = sdf_capsule(p, A, B, r_in)
                    d = sdf_union(d, sdf_subtract(outer, inner))
                end
                d
            end
        end
        trunk_outer_fn = sdf_fn   # non-carved: sdf_fn is already a hollow pipe wall

        all_pts = vcat([prob.trunk_pos], raw_sinks)
        pad = r_out + 2.0f0
    end

    # ── 4. Bbox ───────────────────────────────────────────────────────────────
    bmin = Vec3(minimum(p[1] for p in all_pts) - pad,
        minimum(p[2] for p in all_pts) - pad,
        minimum(p[3] for p in all_pts) - pad)
    bmax = Vec3(maximum(p[1] for p in all_pts) + pad,
        maximum(p[2] for p in all_pts) + pad,
        maximum(p[3] for p in all_pts) + pad)

    # Effective pressure drop (Darcy-Weisbach at the optimised operating point)
    r_m = Float64(r_in) * 1e-3
    Q_eff = carved ? prob.flow_rate_m3s : Q_ch   # annular/plenum = total flow; branches = per-channel flow
    v_eff = Q_eff / (π * r_m^2)
    Re_eff = 2.0 * ρ_f * v_eff * r_m / μ_f
    f_eff = Re_eff > 1.0 ? 0.316 * Re_eff^(-0.25) : 64.0 / Re_eff
    dp_eff = Float32(f_eff * (L_eff / (2.0 * r_m)) * ρ_f * v_eff^2 / 2.0)

    verbose && @printf(
        "ManifoldProblem (%s, :%s) — %d sinks  pipe r=%.2f mm  dp=%.0f Pa\n",
        prob.direction, prob.topology, n, r_in, dp_eff)

    ManifoldSolution(prob, Float32(r_in), dp_eff, branches, sdf_fn, trunk_outer_fn, bmin, bmax, carved)
end

# ─────────────────────────────────────────────────────────────

"""
    solve(::InfillProblem; verbose=true) → InfillSolution

Records infill parameters.  Actual voxel-space work is done in `apply_infill!`
(called from `render_all`) once the grid is fully carved.
"""
function solve(prob::InfillProblem; verbose=true)
    (bmin, bmax) = bbox(prob.upstream)
    verbose && @printf("InfillProblem — wall_margin=%.1f mm  min_vol=%.0f mm³\n",
        prob.wall_margin_mm, prob.min_volume_mm3)
    InfillSolution(prob, bmin, bmax)
end

"""
    apply_infill!(grid, xs, ys, zs, infill)

Voxel-space infill: find connected deep-interior zones then carve lattice.

Steps:
  1. Erode by wall_margin → eligible voxels via the analytic SDF of `remaining_solid`
  2. DFS to find connected components
  3. Keep components ≥ min_volume_mm3
  4. Carve lattice_fn into those voxels

Eligibility uses `remaining_solid(prob.upstream)` — the analytic SDF of the remaining
solid (outer wall minus all carved channels).  This avoids recomputing distances over
the entire grid: the analytic SDF is exact and requires no preprocessing.
"""
function apply_infill!(grid::Array{Float32,3}, xs, ys, zs, infill::InfillSolution)
    prob = infill.problem
    m = prob.wall_margin_mm
    nx, ny, nz = size(grid)
    res = length(xs) > 1 ? xs[2] - xs[1] : 1.0f0

    # ── 1. Eligible voxels ────────────────────────────────────────────────────
    # Uses the grid SDF values computed by recompute_sdf! (called from render_all).
    # grid[i,j,k] = signed distance to the nearest surface (all carvings included).
    # grid < -m → voxel is more than wall_margin from any surface → eligible.
    eligible = falses(nx, ny, nz)
    Threads.@threads for k in 1:nz
        for j in 1:ny, i in 1:nx
            @inbounds grid[i, j, k] < -m && (@inbounds eligible[i, j, k] = true)
        end
    end

    # ── 2. DFS connected components ───────────────────────────────────────────
    labels = zeros(Int32, nx, ny, nz)
    comp_size = Int32[]
    stack = Tuple{Int,Int,Int}[]
    cur_label = Int32(0)

    for k0 in 1:nz, j0 in 1:ny, i0 in 1:nx
        (@inbounds eligible[i0, j0, k0] && @inbounds labels[i0, j0, k0] == 0) || continue
        cur_label += Int32(1)
        push!(comp_size, Int32(0))
        push!(stack, (i0, j0, k0))
        @inbounds labels[i0, j0, k0] = cur_label
        while !isempty(stack)
            i, j, k = pop!(stack)
            @inbounds comp_size[cur_label] += Int32(1)
            for (di, dj, dk) in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
                ii, jj, kk = i + di, j + dj, k + dk
                (ii < 1 || ii > nx || jj < 1 || jj > ny || kk < 1 || kk > nz) && continue
                (@inbounds eligible[ii, jj, kk] && @inbounds labels[ii, jj, kk] == 0) || continue
                @inbounds labels[ii, jj, kk] = cur_label
                push!(stack, (ii, jj, kk))
            end
        end
    end

    # ── 3. Filter by minimum volume ───────────────────────────────────────────
    min_vox = max(1, ceil(Int, prob.min_volume_mm3 / res^3))
    valid = BitVector(undef, length(comp_size))
    for l in 1:length(comp_size)
        valid[l] = comp_size[l] >= min_vox
    end
    n_valid = count(valid)
    @printf("Infill: %d/%d zones ≥ %.0f mm³  (vox_min=%d)\n",
        n_valid, cur_label, prob.min_volume_mm3, min_vox)
    n_valid == 0 && return

    # ── 4. Carve lattice in valid zones ───────────────────────────────────────
    lf = prob.lattice_fn
    lt = prob.lattice_t
    Threads.@threads for k in 1:nz
        for j in 1:ny, i in 1:nx
            lbl = @inbounds labels[i, j, k]
            (lbl > 0 && valid[lbl]) || continue
            sval = @inbounds grid[i, j, k]
            sval >= 0.0f0 && continue
            p = Vec3(xs[i], ys[j], zs[k])
            lval = Float32(lf(p, lt))
            lval > sval && (@inbounds grid[i, j, k] = lval)
        end
    end
end

# ─────────────────────────────────────────────────────────────

"""
    solve(::StructuralProblem; verbose=true) → StructuralSolution

Computes minimum wall thickness (Lamé thin-wall) and returns the
thickened geometry.  The thickening is an SDF offset: sdf(p) - t_mm.
"""
function solve(prob::StructuralProblem; verbose=true)
    mat = prob.material
    σ_adm = mat.σ_y_Pa / mat.safety_factor               # [Pa]
    R_mm = _inner_radius_mm(prob.volume)
    R_m = R_mm * 1e-3
    t_m = prob.internal_pressure_Pa * R_m / σ_adm      # Lamé thin-wall
    t_mm = Float32(t_m * 1e3)

    verbose && @printf(
        "StructuralProblem — wall t=%.3f mm  (P=%.1f MPa  σ_y=%.0f MPa  SF=%.1f)\n",
        t_mm, prob.internal_pressure_Pa / 1e6,
        mat.σ_y_Pa / 1e6, mat.safety_factor)

    base_sdf = geometry_sdf(prob.volume)
    # SDF offset: expanding outward by t_mm thickens the walls
    thick_sdf = p -> base_sdf(p) - t_mm

    (bmin, bmax) = bbox(prob.volume)
    margin = Vec3(t_mm + 1.0f0, t_mm + 1.0f0, t_mm + 1.0f0)

    StructuralSolution(prob, t_mm, prob.volume,
        thick_sdf, bmin - margin, bmax + margin)
end

# ─────────────────────────────────────────────────────────────

"""
    solve(::ChamberProblem; verbose=true) → ChamberSolution

Build the annular combustion chamber geometry (structural wall only, no channels).
"""
function solve(prob::ChamberProblem; verbose=true)
    params = size_aerospike(prob.F_N, prob.p_c_Pa; cowl_factor=prob.cowl_factor)

    # Lamé thick-wall structural sizing with temperature knockdown on σ_y
    knockdown = _inconel718_σy_knockdown(prob.T_wall_K)
    σ_y_hot   = prob.σ_y_Pa * knockdown
    σ_adm     = σ_y_hot / prob.safety_factor
    R_c_m     = Float64(params.R_c) * 1e-3
    p         = prob.p_c_Pa
    # Lamé thick-wall: t = R_i*(sqrt((σ_adm+p)/(σ_adm-p)) - 1)
    t_lame = R_c_m * (sqrt((σ_adm + p) / (σ_adm - p)) - 1.0) * 1e3   # mm
    wall_t_mm = max(t_lame, prob.wall_t_min_mm)

    verbose && @printf(
        "ChamberProblem — Lamé t=%.2fmm (σ_y=%.0fMPa×%.2f=%.0fMPa/SF%.1f at %.0fK)  wall_t=%.2fmm\n",
        t_lame, prob.σ_y_Pa/1e6, knockdown, σ_y_hot/1e6, prob.safety_factor,
        prob.T_wall_K, wall_t_mm)

    ch = chamber_setup(params;
        n_channels=0,
        wall_t_mm=wall_t_mm,
        R_max_ratio=prob.R_max_ratio,
        n_pts=prob.n_pts,
        z_exit_offset_mm=prob.z_exit_offset_mm,
        z_entry_offset_mm=prob.z_entry_offset_mm,
        dome_shape=prob.dome_shape,
        L_star=prob.L_star)

    verbose && @printf(
        "ChamberProblem  F=%.0fN  p_c=%.2fMPa  wall_t=%.2fmm  z_fond=%.1fmm\n",
        prob.F_N, prob.p_c_Pa / 1e6, wall_t_mm, Float64(ch.z_fond))

    geom_params = (wall_t_mm=Float32(wall_t_mm),
                   R_c_mm=ch.R_c,
                   R_cowl_t_mm=ch.R_cowl_t,
                   z_exit_mm=ch.z_exit,
                   z_fond_mm=ch.z_fond)
    ChamberSolution(prob, ch.chamber_sdf, ch.bbox_min, ch.bbox_max, geom_params)
end

# ─────────────────────────────────────────────────────────────

"""
    solve(::ChamberCoolingProblem; verbose=true) → CoolingSolution

NLP (n_channels, spiral_turns) thermal co-optimisation for the annular combustion chamber.
"""
function solve(prob::ChamberCoolingProblem; verbose=true)
    ch_sol  = prob.chamber
    ch_prob = ch_sol.problem
    p_geom  = physics(ch_sol)   # (wall_t_mm, R_c_mm, R_cowl_t_mm, z_exit_mm, z_fond_mm)

    params          = size_aerospike(ch_prob.F_N, ch_prob.p_c_Pa; cowl_factor=ch_prob.cowl_factor)
    wall_t_struct   = Float64(p_geom.wall_t_mm)  # structural minimum from ChamberProblem

    # ── Bartz HTC at throat ──────────────────────────────────────────────────
    D_t_m = 2.0 * Float64(params.R_t_eq) / 1000.0
    comb  = prob.combustion
    h_g, T_aw = bartz_htc(ch_prob.p_c_Pa, D_t_m, comb.c_star,
        comb.mu_g, comb.cp_g, comb.Pr_g, comb.T_c_K, comb.gamma)

    fl        = prob.fluid
    L_m       = (Float64(params.L_c) + Float64(params.L_conv)) * 1e-3
    R_c_m     = Float64(params.R_c) / 1000.0
    AR        = prob.channel_aspect_ratio
    e_land    = prob.e_land_min_mm          # minimum land each side [mm]
    t_w_eff   = e_land * 1e-3              # effective conduction depth: inner land [m]

    # ── Channel cross-section — functions of channel height b [mm] ───────────
    _a_ch   = b -> AR > 1.0 ? AR * b : 2.0 * b
    _A_ch_m = b -> AR > 1.0 ? (_a_ch(b) * b * 1e-6) : (π * (b * 1e-3)^2)
    _D_h_m  = b -> AR > 1.0 ? (2.0 * _a_ch(b) * b / (_a_ch(b) + b) * 1e-3) : (2.0 * b * 1e-3)

    # ── n bounds — use smallest channel for max, largest for min ────────────
    a_ch_max   = _a_ch(prob.b_ch_max_mm)
    a_ch_min   = _a_ch(prob.b_ch_min_mm)
    n_min_cov  = max(1, ceil(Int, 2π * Float64(params.R_c) / (prob.pitch_factor * a_ch_max)))
    n_max_geom = max(n_min_cov, floor(Int, 2π * Float64(params.R_c) / a_ch_min))

    Q         = max(prob.Q_flow_m3s, 1e-8)
    λ_w       = prob.λ_wall_W_mK
    T_cool_in = prob.T_cool_in_K

    # Thermal and hydraulic kernels — 3 variables: (n, b, st)
    _v      = (n, b) -> Q / (n * _A_ch_m(b))
    _Re     = (n, b) -> fl.ρ * _v(n, b) * _D_h_m(b) / fl.μ
    _h0     = (n, b) -> 0.023 * _Re(n, b)^0.8 * fl.Pr^0.4 * fl.k / _D_h_m(b)
    _R_hx   = st    -> (R_c_m^2 + (L_m / (2π * st))^2) / R_c_m
    _κ      = (b, st) -> _D_h_m(b) / (2.0 * _R_hx(st))
    _h_cool = (n, b, st) -> _h0(n, b) * (1.0 + 3.5 * _κ(b, st))
    _U      = (n, b, st) -> 1.0 / (1.0 / h_g + t_w_eff / λ_w + 1.0 / _h_cool(n, b, st))
    _T_wall = (n, b, st) -> T_aw - _U(n, b, st) * (T_aw - T_cool_in) / h_g
    _f_bl   = (n, b)    -> 0.316 * _Re(n, b)^(-0.25)
    _L_hx   = st        -> sqrt(L_m^2 + (st * 2π * R_c_m)^2)
    _dp     = (n, b, st) -> _f_bl(n, b) * (_L_hx(st) / _D_h_m(b)) * fl.ρ * _v(n, b)^2 / 2.0

    model = Model(Ipopt.Optimizer)
    verbose || set_silent(model)

    n_start  = Float64(clamp(div(n_min_cov + n_max_geom, 2), n_min_cov, n_max_geom))
    st_start = 0.1
    b_start  = clamp(2.0, prob.b_ch_min_mm, prob.b_ch_max_mm)

    @variable(model, Float64(n_min_cov) <= n  <= Float64(n_max_geom), start = n_start)
    @variable(model, 1e-3              <= st  <= 1.0,                 start = st_start)
    @variable(model, prob.b_ch_min_mm  <= b   <= prob.b_ch_max_mm,   start = b_start)

    @operator(model, op_T_wall, 3, _T_wall)
    @operator(model, op_dp,     3, _dp)

    # Coverage constraint: n × a_ch(b) ≥ circumference / pitch_factor
    # Ensures channels cover ≥ 1/pitch_factor of the circumference at any b
    circ = 2π * Float64(params.R_c)
    _coverage = (n_val, b_val) -> n_val * _a_ch(b_val) - circ / prob.pitch_factor
    @operator(model, op_cov, 2, _coverage)

    @constraint(model, op_T_wall(n, b, st) <= prob.T_wall_max_K)
    @constraint(model, op_dp(n, b, st)     <= prob.dp_max_Pa_ch)
    @constraint(model, op_cov(n, b)        >= 0.0)

    @objective(model, Min, op_T_wall(n, b, st))

    optimize!(model)

    stat_nlp = termination_status(model)
    conv_nlp = stat_nlp ∈ (JuMP.MOI.LOCALLY_SOLVED, JuMP.MOI.OPTIMAL,
        JuMP.MOI.ALMOST_LOCALLY_SOLVED) && has_values(model)

    if conv_nlp
        n_opt  = clamp(round(Int, value(n)), n_min_cov, n_max_geom)
        st     = clamp(value(st), 1e-3, 1.0)
        b_opt  = clamp(value(b), prob.b_ch_min_mm, prob.b_ch_max_mm)
    else
        @warn "ChamberCoolingProblem NLP: $(stat_nlp) — fallback n=$(n_max_geom), st=0.1, b=$(b_start)"
        n_opt = n_max_geom
        st    = 0.1
        b_opt = b_start
    end

    n_ch  = prob.n_channels > 0 ? prob.n_channels : n_opt
    b_ch  = b_opt
    a_ch  = _a_ch(b_ch)
    D_h_m = _D_h_m(b_ch)
    r_mm  = D_h_m * 1e3 / 2.0

    # Final wall thickness: max of structural minimum and channel geometry requirement
    # (inner land + channel height + outer land)
    wall_t_mm = max(wall_t_struct, 2.0 * e_land + b_ch)
    # Path centre depth from hot face: inner land + b_ch/2
    cd_mm = e_land + b_ch / 2.0

    Tw_sol = _T_wall(Float64(n_ch), b_ch, st)
    dp_sol = _dp(Float64(n_ch), b_ch, st)

    if verbose
        shape_str = AR > 1.0 ?
            @sprintf("rect %.0f:1 (a=%.2fmm b=%.2fmm D_h=%.2fmm)", AR, a_ch, b_ch, D_h_m * 1e3) :
            @sprintf("circ r=%.2fmm", b_ch)
        @printf("  ChamberCoolingProblem NLP %s\n", string(stat_nlp))
        @printf("  n=%d [%d…%d]  spiral=%.3f  %s\n",
            n_ch, n_min_cov, n_max_geom, st, shape_str)
        @printf("  land=%.2fmm | channel=%.2fmm | land=%.2fmm  →  wall_t=%.2fmm\n",
            e_land, b_ch, e_land, wall_t_mm)
        @printf("  T_wall=%.0fK (max=%.0fK)  dp=%.0fPa (max=%.0fPa)\n",
            Tw_sol, prob.T_wall_max_K, dp_sol, prob.dp_max_Pa_ch)
        @printf("  Bartz: h_g=%.0f W/m²K  T_aw=%.0fK\n", h_g, T_aw)
    end

    ch = chamber_setup(params;
        n_channels=n_ch,
        wall_t_mm=wall_t_mm,
        channel_r_mm=r_mm,
        channel_depth_mm=cd_mm,
        R_max_ratio=ch_prob.R_max_ratio,
        spiral_turns=st,
        n_pts=prob.n_pts,
        z_exit_offset_mm=ch_prob.z_exit_offset_mm,
        z_entry_offset_mm=ch_prob.z_entry_offset_mm,
        dome_shape=ch_prob.dome_shape,
        L_star=ch_prob.L_star)

    cr = Float32(ch.channel_r_mm)

    # Analytic channel SDF: untwist helix → repeat_radial → profile in (tangential, radial)
    ch_sdf = let
        ze   = ch.cooling_paths[1][1][3]   # z_entry (injector side)
        zx   = Float32(ch.z_exit)
        Lch  = ze - zx
        stf  = Float32(st)
        nch  = n_ch
        zpts = ch.z_pts
        rin  = ch.r_inner
        zt   = Float32(ch.z_throat)
        cdf  = Float32(cr)
        hw   = AR > 1.0 ? Float32(a_ch) / 2.0f0 : cdf
        hh   = AR > 1.0 ? Float32(b_ch) / 2.0f0 : cdf
        cdd  = Float32(cd_mm)   # path centre depth from hot face = e_land + b_ch/2
        prof  = profile_rounded_rect(hw, hh, min(hw, hh) * 0.25f0)
        plane = Bivec3(1.0f0, 0.0f0, 0.0f0)
        function (p::Vec3)
            z  = p[3]
            (z < zx - hh || z > ze + hh) && return 1.0f0  # hors de la plage z du canal
            s  = clamp((ze - z) / Lch, 0.0f0, 1.0f0)
            Ru = make_rotor(plane, -2.0f0 * Float32(π) * stf * s)
            pu = apply_rotor(Ru, p)
            rq = sqrt(pu[1]^2 + pu[2]^2)
            θ  = atan(pu[2], pu[1])
            Δφ = 2.0f0 * Float32(π) / nch
            dθ = mod(θ + Δφ * 0.5f0, Δφ) - Δφ * 0.5f0
            Rw = _interp_linear(clamp(z, zt, ze), zpts, rin) + cdd  # r_inner + cd
            prof(rq * dθ, rq - Rw)
        end
    end

    # path[1] = z_entry (injector side), path[end] = z_exit (bec/throat side)
    # Physical flow: fluid enters at bec → path[end]; exits at injector → path[1]
    ports_in  = [path[end] for path in ch.cooling_paths]
    ports_out = [path[1]   for path in ch.cooling_paths]

    # Use the rebuilt geometry (wall_t_mm updated to wall_t_final = 2·e_land + b_ch)
    solid_sdf  = ch.chamber_sdf
    cooled_sdf = p -> sdf_subtract(solid_sdf(p), ch_sdf(p))
    h_cool_val = _h_cool(Float64(n_ch), b_ch, st)

    # Chamber channels are nearly vertical → fixed_up frame is ill-conditioned.
    # Use the analytical ch_sdf directly (cylindrical coords → correct orientation).
    _carve_fn_ch = let sdf=ch_sdf, bmin=ch.bbox_min, bmax=ch.bbox_max
        function (sg, cg, xss, yss, zss)
            carve_sdf!(sg, xss, yss, zss, sdf, bmin, bmax)
            paint_sdf!(cg, xss, yss, zss, sdf, bmin, bmax)
        end
    end

    CoolingSolution(prob, cr, n_ch, dp_sol, Float64(h_cool_val),
        ch.cooling_paths, Vector{Motor}[], cooled_sdf, ch_sdf, solid_sdf, _carve_fn_ch,
        ch.bbox_min, ch.bbox_max, ports_in, ports_out)
end

# ─────────────────────────────────────────────────────────────
# solve(SpikeCoolingProblem) — NLP-optimised spike cooling
# ─────────────────────────────────────────────────────────────

function solve(prob::SpikeCoolingProblem; verbose::Bool=true)
    # ── 1. Geometry ───────────────────────────────────────────────────────────
    params  = size_aerospike(prob.F_N, prob.p_c_Pa; cowl_factor=prob.cowl_factor)
    h_base  = Float32(prob.chamber_z_fond_mm)
    geo     = spike_setup(params; h_base=h_base)
    L_spike = geo.L_spike
    R_throat = Float64(geo.R_throat)   # mm — tightest radius → packing constraint

    # ── 2. Bartz HTC at throat (worst case) ──────────────────────────────────
    D_t_m = 2.0 * Float64(params.R_t_eq) / 1000.0
    h_g, T_aw = bartz_htc(prob.p_c_Pa, D_t_m, prob.c_star,
        prob.mu_g, prob.cp_g_gas, prob.Pr_g,
        prob.T_c_K, prob.gamma_c)

    fl = prob.fluid
    L_m = Float64(geo.L_spike + geo.h_base) * 1e-3   # approximate channel length [m]

    # ── 3. Bounds on n : coverage / packing on R_throat ──────────────────────
    n_min_auto = max(3, ceil(Int, 2π * R_throat / (2.0 * prob.r_max_mm * 3.0)))
    n_max_auto = max(n_min_auto, floor(Int, 2π * R_throat / (2.0 * prob.r_min_mm)))
    n_lo = prob.n_min > 0 ? prob.n_min : n_min_auto
    n_hi = prob.n_max > 0 ? prob.n_max : n_max_auto

    # ── 4. NLP JuMP/Ipopt — 3 variables (n, r, d) ────────────────────────────
    Q   = max(prob.Q_flow_m3s, 1e-8)
    λ_w = prob.λ_wall_W_mK
    T_cool_in = prob.T_cool_in_K

    # ForwardDiff-compatible kernels (no branches on variables)
    _A_ch   = r -> π * (r * 1e-3)^2
    _v      = (n, r) -> Q / (n * _A_ch(r))
    _Re     = (n, r) -> fl.ρ * _v(n, r) * (2.0 * r * 1e-3) / fl.μ
    _h_cool = (n, r) -> 0.023 * _Re(n, r)^0.8 * fl.Pr^0.4 * fl.k / (2.0 * r * 1e-3)
    _U      = (n, r, d) -> 1.0 / (1.0 / h_g + d * 1e-3 / λ_w + 1.0 / _h_cool(n, r))
    _T_wall = (n, r, d) -> T_aw - _U(n, r, d) * (T_aw - T_cool_in) / h_g
    _f_bl   = (n, r) -> 0.316 * _Re(n, r)^(-0.25)
    _dp     = (n, r) -> _f_bl(n, r) * (L_m / (2.0 * r * 1e-3)) * fl.ρ * _v(n, r)^2 / 2.0

    model = Model(Ipopt.Optimizer)
    verbose || set_silent(model)

    n_start = Float64(clamp(div(n_lo + n_hi, 2), n_lo, n_hi))
    r_start = (prob.r_min_mm + prob.r_max_mm) / 2.0
    d_start = (prob.d_min_mm + prob.d_max_mm) / 2.0

    @variable(model, Float64(n_lo) <= n <= Float64(n_hi), start = n_start)
    @variable(model, prob.r_min_mm <= r <= prob.r_max_mm, start = r_start)
    @variable(model, prob.d_min_mm <= d <= prob.d_max_mm, start = d_start)

    @operator(model, op_Tw, 3, _T_wall)
    @operator(model, op_dp, 2, _dp)

    @constraint(model, op_Tw(n, r, d) <= prob.T_wall_max_K)
    @constraint(model, op_dp(n, r) <= prob.dp_max_Pa)
    # Packing: 2·n·r ≤ 2π·R_throat
    @constraint(model, 2.0 * n * r <= 2π * R_throat)

    @objective(model, Min, op_Tw(n, r, d))

    optimize!(model)

    stat_nlp = termination_status(model)
    conv_nlp = stat_nlp ∈ (JuMP.MOI.LOCALLY_SOLVED, JuMP.MOI.OPTIMAL,
        JuMP.MOI.ALMOST_LOCALLY_SOLVED) && has_values(model)

    if conv_nlp
        n_opt = clamp(round(Int, value(n)), n_lo, n_hi)
        r_opt = clamp(value(r), prob.r_min_mm, prob.r_max_mm)
        d_opt = clamp(value(d), prob.d_min_mm, prob.d_max_mm)
    else
        @warn "SpikeCoolingProblem NLP: $(stat_nlp) — fallback max cooling"
        # Best-effort: max channels, min radius, min depth for maximum h_cool
        r_opt = prob.r_min_mm
        n_opt = min(n_hi, floor(Int, 2π * R_throat / (2.0 * r_opt)))
        d_opt = prob.d_min_mm
    end

    # ── 5. Manual overrides take priority ─────────────────────────────────────
    n_ch = prob.n_channels > 0 ? prob.n_channels : n_opt
    r_mm = prob.channel_radius_mm > 0.0 ? prob.channel_radius_mm : r_opt
    d_mm = prob.channel_depth_mm > 0.0 ? prob.channel_depth_mm : d_opt

    # Evaluate physics at final point
    Tw_sol = _T_wall(Float64(n_ch), r_mm, d_mm)
    dp_sol = _dp(Float64(n_ch), r_mm)

    if verbose
        @printf("  SpikeCoolingProblem NLP %s\n", string(stat_nlp))
        @printf("  n=%d [%d…%d]  r=%.2fmm [%.1f…%.1f]  d=%.2fmm [%.1f…%.1f]\n",
            n_ch, n_lo, n_hi, r_mm, prob.r_min_mm, prob.r_max_mm,
            d_mm, prob.d_min_mm, prob.d_max_mm)
        @printf("  T_wall=%.0fK (max=%.0fK)  dp=%.0fPa (max=%.0fPa)\n",
            Tw_sol, prob.T_wall_max_K, dp_sol, prob.dp_max_Pa)
        @printf("  Bartz: h_g=%.0f W/m²K  T_aw=%.0fK  R_throat=%.2fmm\n",
            h_g, T_aw, R_throat)
    end

    # ── 6. Delegate to CoolingProblem with optimised parameters ──────────────
    cap_h_entry = prob.cap_h_entry
    cap_h_exit  = prob.cap_h_exit
    entry_fn = p -> -(p[3] - (Float32(h_base) - cap_h_entry))
    exit_fn  = p ->   p[3] + (Float32(L_spike) - cap_h_exit)
    res = prob.resolution

    cool_sol = solve(CoolingProblem(
        prob.Q_flow_m3s, prob.T_cool_in_K, prob.dp_max_Pa, geo.spike_hot;
        solid            = geo.spike_sdf,
        channel_d_mm     = 2.0 * r_mm,
        channel_depth_mm = d_mm,
        fluid            = prob.fluid,
        n_channels       = n_ch,
        entry_zone       = entry_fn,
        exit_zone        = exit_fn,
        bbox_min         = geo.bbox_min,
        bbox_max         = geo.bbox_max,
        resolution       = res,
        path_method      = prob.path_method,
        profile_fn       = geo.profile_fn,
        z_base           = Float64(h_base - cap_h_entry),
        z_tip            = Float64(-L_spike + cap_h_exit),
        spiral_strength  = abs(prob.spiral_turns),
        spiral_dir       = prob.spiral_turns >= 0 ? 1.0 : -1.0);
        verbose=verbose)

    cool_sol
end

# ─────────────────────────────────────────────────────────────
# RENDERING
# ─────────────────────────────────────────────────────────────

# ── Mesh extraction (shared by STL / VTK writers) ─────────────
# Returns (verts::Vector{Point3f}, tris::Vector{TriangleFace{Int}}).
_grid_to_mesh(grid::SparseGrid, xs, ys, zs) = _isosurface_sparse(grid; iso=0f0)
function _grid_to_mesh(grid, xs, ys, zs)
    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    ([Point3f(v...) for v in verts], [TriangleFace{Int}(t...) for t in tris])
end

# ── Format writers ────────────────────────────────────────────
function _write_stl(verts, tris, filename::String)
    mesh = GeometryBasics.Mesh(verts, tris)
    save(filename, mesh)
    println("STL : $filename  ($(length(verts)) vertices, $(length(tris)) faces)")
end

# VTK UnstructuredGrid (.vtu): indexed vertices + zlib compression, ParaView-native.
function _write_vtk(verts, tris, filename::String)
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

Marching-cubes once, then write each requested format.
`path_base` has no extension; writers append `.stl` / `.vtu`.
`formats` ⊆ (:stl, :vtk).
"""
function export_mesh(grid, xs, ys, zs, path_base::String; formats=(:vtk,))
    verts, tris = _grid_to_mesh(grid, xs, ys, zs)
    grid isa SparseGrid &&
        println("  [sparse MC: $(n_active(grid)) blocks]")
    (:stl in formats) && _write_stl(verts, tris, path_base * ".stl")
    (:vtk in formats) && _write_vtk(verts, tris, path_base * ".vtu")
    nothing
end

# Back-compat: export_stl(grid, xs, ys, zs, "file.stl")
function export_stl(grid, xs, ys, zs, filename::String)
    verts, tris = _grid_to_mesh(grid, xs, ys, zs)
    _write_stl(verts, tris, filename)
end

# Convenience: export_vtk(grid, xs, ys, zs, "file.vtu")
function export_vtk(grid, xs, ys, zs, filename::String)
    verts, tris = _grid_to_mesh(grid, xs, ys, zs)
    _write_vtk(verts, tris, filename)
end

# ── Sparse marching cubes ─────────────────────────────────────
# Iterate over active blocks only. For each block we extract a (B+1)³ tile
# (the +1 voxel halo on the high side gives full MC cells; cross-block reads
# go through SparseGrid getindex which returns bg_value when absent).
#
# Cell ownership: each block produces cells whose LOW corner lies inside the
# block, so cells are never double-processed. Vertices on shared block faces
# can be produced by both neighbors, but STL doesn't index vertices so this
# is harmless. Peak RAM = O(threads × B³) for the tiles, not O(nx·ny·nz).

function _isosurface_sparse(g::SparseGrid; iso::Float32 = 0f0)
    B = g.block_size
    nx, ny, nz = g.dims

    keys_vec = collect(keys(g.blocks))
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
        # No zero-crossing inside this tile → MC would produce nothing.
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

    # Merge thread-local buffers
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

"""
    render(sol; output, resolution, tolerance)

Voxelize a `CEMSolution` and export to STL.
"""
function render(sol::CEMSolution;
    output::String="output.stl",
    resolution::Float32=0.5f0,
    tolerance::Float32=0.0f0)
    (bmin, bmax) = bbox(sol)
    sdf = geometry_sdf(sol)
    println("\n=== render $(typeof(sol)) → $output ===")
    println("Volume     : $bmin → $bmax mm")
    println("Resolution : $resolution mm")
    t0 = time()
    grid, xs, ys, zs = voxelize(sdf, bmin, bmax, resolution)
    println("Voxelization   : $(round(time()-t0, digits=2))s")
    tolerance != 0.0f0 && (grid = offset(grid, tolerance))
    t1 = time()
    export_stl(grid, xs, ys, zs, output)
    println("Marching Cubes : $(round(time()-t1, digits=2))s")
    println("Total          : $(round(time()-t0, digits=2))s")
end

"""
    render(prob; kwargs...)

Convenience: solve then render.
"""
function render(prob::CEMProblem; solve_kwargs=(), render_kwargs...)
    sol = solve(prob; solve_kwargs...)
    render(sol; render_kwargs...)
    sol
end

# ─────────────────────────────────────────────────────────────
# VOXELIZE_SCENE — high-level multi-pass voxelization
# ─────────────────────────────────────────────────────────────

# Shared: compute port connectors for uncovered ports
function _free_port_connectors(sol::CoolingSolution, manifolds::Vector{ManifoldSolution})
    plenum_covered = Set{Vec3}()
    for m in manifolds
        m.carved || continue
        for p in covered_ports(m); push!(plenum_covered, p); end
    end
    free = filter(p -> !any(q -> sqrt(sum((p - q) .^ 2)) < 0.5f0, plenum_covered),
        vcat(sol._ports_entry, sol._ports_exit))
    port_connectors(free, sol._solid_sdf, sol.channel_radius_mm)
end

# Shared: apply manifolds to grids
function _apply_manifolds!(grid, ch_grid, xs, ys, zs, manifolds::Vector{ManifoldSolution})
    for m in manifolds
        m.carved || continue
        (mbmin, mbmax) = bbox(m)
        paint_sdf!(grid,    xs, ys, zs, m._trunk_outer_sdf, mbmin, mbmax)
        carve_sdf!(grid,    xs, ys, zs, m._geometry_sdf,    mbmin, mbmax)
        paint_sdf!(ch_grid, xs, ys, zs, m._geometry_sdf,    mbmin, mbmax)
    end
end

"""
    voxelize_scene(sol::CoolingSolution, bmin, bmax, resolution; kwargs...)

Multi-pass voxelization: GPU solid + CPU channel carve + manifolds + infill.
Returns `(grid, ch_grid, xs, ys, zs)`.

Pipeline:
1. `_solid_sdf` → GPU (isbitstype)
2. `carve_channels!` → CPU segment-local (or CPS)
3. manifold paint/carve → CPU bbox-local
4. infill → CPU (with recompute_sdf! for correct distances)
"""
function voxelize_scene(sol::CoolingSolution, bmin::Vec3, bmax::Vec3, resolution;
    manifolds::Vector{ManifoldSolution}=ManifoldSolution[],
    infill::Union{InfillSolution,Nothing}=nothing,
    cps::Bool=false, cps_wall_t::Real=0.0)

    res = Float32(resolution)
    grid, xs, ys, zs = voxelize(sol._solid_sdf, bmin, bmax, res; sparse=false)
    ch_grid = fill(1.0f0, size(grid))

    if cps
        carve_channels_cps!(grid, ch_grid, xs, ys, zs, sol.paths, sol.channel_radius_mm;
            wall_t=cps_wall_t)
    else
        sol._carve!(grid, ch_grid, xs, ys, zs)
    end
    connectors = _free_port_connectors(sol, manifolds)
    carve_channels!(grid, ch_grid, xs, ys, zs, connectors, sol.channel_radius_mm)

    _apply_manifolds!(grid, ch_grid, xs, ys, zs, manifolds)

    if infill !== nothing
        recompute_sdf!(grid, res)
        apply_infill!(grid, xs, ys, zs, infill)
    end
    return grid, ch_grid, xs, ys, zs
end

"""
    voxelize_scene(sol::ChamberSolution, bmin, bmax, resolution; kwargs...)

Voxelization for geometry-only chamber (no channels).
Returns `(grid, ch_grid, xs, ys, zs)`.
"""
function voxelize_scene(sol::ChamberSolution, bmin::Vec3, bmax::Vec3, resolution;
    manifolds::Vector{ManifoldSolution}=ManifoldSolution[],
    infill::Union{InfillSolution,Nothing}=nothing)

    res = Float32(resolution)
    grid, xs, ys, zs = voxelize(sol._geometry_sdf, bmin, bmax, res; sparse=false)
    ch_grid = fill(1.0f0, size(grid))

    _apply_manifolds!(grid, ch_grid, xs, ys, zs, manifolds)

    if infill !== nothing
        recompute_sdf!(grid, res)
        apply_infill!(grid, xs, ys, zs, infill)
    end
    return grid, ch_grid, xs, ys, zs
end

# ─────────────────────────────────────────────────────────────
# RENDER_ALL — voxelize_scene + STL export
# ─────────────────────────────────────────────────────────────

"""
    render_all(sol::CoolingSolution; prefix, resolution, output_dir, carved_manifolds, infill)

Voxelize a `CoolingSolution` and export two STL files:
- `<output_dir>/<prefix>_solid.stl`   — solid body with channels carved
- `<output_dir>/<prefix>_channels.stl` — channels alone
"""
function render_all(sol::CoolingSolution;
    prefix::String="out",
    resolution::Float32=0.5f0,
    output_dir::String="output",
    carved_manifolds::Vector{ManifoldSolution}=ManifoldSolution[],
    infill::Union{InfillSolution,Nothing}=nothing,
    cps::Bool=false,
    cps_wall_t::Real=0.0)
    resolution = Float32(resolution)
    mkpath(output_dir)
    (bmin, bmax) = bbox(sol)

    solid_path = joinpath(output_dir, "$(prefix)_solid.stl")
    ch_path = joinpath(output_dir, "$(prefix)_channels.stl")
    println("\n=== render CoolingSolution → $solid_path ===")
    println("Volume     : $bmin → $bmax mm")
    println("Resolution : $resolution mm")
    t0 = time()

    grid, ch_grid, xs, ys, zs = voxelize_scene(sol, bmin, bmax, resolution;
        manifolds=carved_manifolds, infill=infill, cps=cps, cps_wall_t=cps_wall_t)
    println("Voxelization   : $(round(time()-t0, digits=2))s")

    t1 = time()
    export_stl(grid, xs, ys, zs, solid_path)
    println("Marching Cubes : $(round(time()-t1, digits=2))s")
    println("Total          : $(round(time()-t0, digits=2))s")

    export_stl(ch_grid, xs, ys, zs, ch_path)
end

"""
    render_all(sol::ChamberSolution; prefix, resolution, output_dir)

Voxelize a geometry-only `ChamberSolution` and export the solid STL.
- `<output_dir>/<prefix>_solid.stl`
"""
function render_all(sol::ChamberSolution;
    prefix::String="chamber",
    resolution::Float32=0.5f0,
    output_dir::String="output")
    resolution = Float32(resolution)
    mkpath(output_dir)
    (bmin, bmax) = bbox(sol)

    solid_path = joinpath(output_dir, "$(prefix)_solid.stl")
    println("\n=== render ChamberSolution → $solid_path ===")
    println("Volume     : $bmin → $bmax mm")
    println("Resolution : $resolution mm")
    t0 = time()

    grid, xs, ys, zs = voxelize(sol._geometry_sdf, bmin, bmax, resolution)
    println("Voxelization   : $(round(time()-t0, digits=2))s")

    t1 = time()
    export_stl(grid, xs, ys, zs, solid_path)
    println("Marching Cubes : $(round(time()-t1, digits=2))s")
    println("Total          : $(round(time()-t0, digits=2))s")
end

# ─────────────────────────────────────────────────────────────
# PRETTY-PRINT
# ─────────────────────────────────────────────────────────────

function Base.show(io::IO, s::SpikeSolution)
    p = s.params
    @printf(io, "SpikeSolution  R_t=%.2fmm  L_spike=%.1fmm  Isp=%.1fs",
        p.R_t * 1000, p.L_spike * 1000, p.Isp)
end
function Base.show(io::IO, s::CoolingSolution)
    @printf(io, "CoolingSolution  r=%.2fmm  n=%d  h=%.0fW/m²K  dp=%.0fPa",
        s.channel_radius_mm, s.n_channels, s.h_W_m2K, s.dp_Pa)
end
function Base.show(io::IO, s::ManifoldSolution)
    @printf(io, "ManifoldSolution  %d branches  r_pipe=%.2fmm",
        length(s.branches), s.pipe_radius_mm)
end
function Base.show(io::IO, s::StructuralSolution)
    @printf(io, "StructuralSolution  wall_t=%.3fmm  SF=%.1f",
        s.wall_thickness_mm, s.problem.material.safety_factor)
end
function Base.show(io::IO, s::ChamberSolution)
    p = physics(s)
    @printf(io, "ChamberSolution  wall_t=%.2fmm  z_fond=%.1fmm", p.wall_t_mm, p.z_fond_mm)
end
