module GaSdf

using LinearAlgebra
@static if Sys.isapple()
    using AppleAccelerate
end
using StaticArrays
using SparseArrays
using LinearSolve
using AlgebraicMultigrid
using Random
using Printf
using Statistics: mean
using Meshing
using GeometryBasics
using FileIO
using MeshIO

# ── GPU — conditional loading ─────────────────────────────────
const HAS_CUDA = try
    @eval using CUDA
    CUDA.functional()
catch
    false
end

const HAS_METAL = try
    Sys.isapple() || error("Metal only on macOS")
    @eval using Metal
    Metal.functional()
catch
    false
end

const GPU_BACKEND = HAS_CUDA ? :cuda : HAS_METAL ? :metal : :cpu

# ── Includes in dependency order ──────────────────────────────
include("pga.jl")
import .PGA: (∧), (∨)
include("ga_sdf.jl")
include("gpu_backend.jl")
include("sparse_grid.jl")
include("voxelizer.jl")
include("paint_helix_walls_gpu.jl")
include("harmonic_paths.jl")
include("surface_paths.jl")
include("ik_trunk.jl")
include("manifold_routing.jl")
include(joinpath("physics", "physics.jl"))
include(joinpath("topopt", "topopt.jl"))
include(joinpath("cem", "cem_framework.jl"))
include(joinpath("cem", "cem_hx.jl"))
include(joinpath("cem", "cem_aerospike.jl"))
include(joinpath("cem", "cem_topopt.jl"))
include(joinpath("cem", "cem_wiring.jl"))
include(joinpath("cem", "cem_thermal.jl"))
include(joinpath("cem", "cem_helix.jl"))
include(joinpath("cem", "cem_helix_chamber.jl"))
include(joinpath("cem", "cem_chain.jl"))

# ── Exports ───────────────────────────────────────────────────

# Types
export Vec3, Bivec3, Rotor, Motor, LocalFrame, FluidProps
export PGAMotor, pga, motor, motor_log, motor_exp, slerp_se3
export screw_bivector, motor_from_screw
export PGA, PGAMultivector, PGAPlane, PGALine
export PGAPoint, PGAIdealLine
export pga_multivector, pga_plane, pga_line, pga_point, pga_ideal_line, pga_ideal_point, pga_wedge
export pga_line_dx, pga_line_dy, pga_line_dz, pga_line_mx, pga_line_my, pga_line_mz
export pga_line_d, pga_line_m
export pga_point_x, pga_point_y, pga_point_z, pga_point_w
export pga_plane_e1, pga_plane_e2, pga_plane_e3, pga_plane_e0
export pga_zero_multivector, pga_zero_plane, pga_zero_line, pga_zero_point, pga_zero_ideal_line

# CEM types
export CEMProblem, CEMSolution
export SpikeProblem, SpikeSolution
export CoolingProblem, CoolingSolution
export ManifoldProblem, ManifoldSolution
export StructuralProblem, StructuralSolution
export InfillProblem, InfillSolution
export HeatExchangerProblem, HeatExchangerSolution
export TopOptProblem, TopOptSolution, RectDomain
export ChamberProblem, ChamberSolution, ChamberCoolingProblem
export SpikeCoolingProblem, HelixCoolingProblem, HelixCoolingSolution
export ChamberHelixCoolingProblem, ChamberHelixCoolingSolution
export JunctionProblem, JunctionSolution
export ThermalProblem, ThermalSolution
export ChainSolution, solve_chain

# GPU
export HAS_CUDA, HAS_METAL, GPU_BACKEND, gpu_info

# Sparse voxel storage
export SparseGrid, densify, sparsify, active_blocks, n_active, occupancy, memory_bytes
export sparse_min!, sparse_erase_where_negative!

# GA primitives
export hodge_dual, make_rotor, make_rotor_from_axis, rotor_reverse, apply_rotor
export motor_reverse, apply_motor, motor_to_local
export slerp, rotational_symmetry_centers, geodesic_centers, midpoint

# SDF primitives
export sdf_sphere, sdf_box, sdf_cylinder, sdf_torus, sdf_capsule, sdf_plane
export sdf_cone_iq, sdf_bicone, sdf_lens, sdf_pipe_segment, sdf_superellipsoid
export sdf_revolve

# SDF modulation + pipe
export mod_constant, mod_linear, mod_smooth, mod_wave
export sdf_capsule_mod, sdf_pipe

# TPMS + lattice
export sdf_gyroid, sdf_schwartz_p, sdf_schwartz_d, sdf_lidinoid, sdf_radial_gyroid
export sdf_octet_truss, sdf_voronoi, sdf_adaptive_lattice

# SDF booleans + transforms
export sdf_union, sdf_intersect, sdf_subtract, sdf_smooth_union
export sdf_translate, sdf_rotate, sdf_transform

# SDF repetition
export repeat_infinite, repeat_finite
export radial_copies, screw_copies, screw_motors, radial_motors, pga_zaxis, pga_xaxis, pga_yaxis
export helix_wall_motors, helix_uturn_motors, paint_helix_walls!, paint_helix_walls_sparse
export paint_helix_walls_sparse_gpu, voxelize_sparse_gpu

# Frames + profiles + sweep
export in_frame, profile_circle, profile_ellipse, profile_rect, profile_rounded_rect
export profile_polygon, profile_superformula, profile_figure8
export sdf_sweep, bspline_pts, frame_at

# Mechanical
export sdf_helix, sdf_thread, sdf_knurl

# Scene composition
export place, compose

# Voxelizer
export voxelize, offset, carve_sdf!, paint_sdf!, port_connectors, carve_channels!, recompute_sdf!
export carve_path!, paint_path!
export carve_path_cps!, paint_path_cps!, carve_channels_cps!
export carve_sdf_local!

# Harmonic paths
export harmonic_map, coverage_paths, recursive_coverage_paths
export surface_coverage_paths, field_coverage_paths
export build_connectors, channels_sdf

# Surface paths
export profile_interp, surface_revolution_channels

# Manifold routing
export manifold_star, manifold_mst, manifold_plenum, manifold_annular, manifold_dome

# Physics constants
export R_univ, g0, σ_SB

# Fluid properties
export fluid, FLUIDS

# Turbulent flow
export pipe_velocity, nozzle_radius, reynolds, blasius_friction, colebrook_friction
export dittus_boelter, gnielinski, pipe_sizing, darcy_pressure_drop, channel_diameter_from_dp

# Curved duct
export curvature_ratio, dean_number, coil_nusselt_factor, coil_friction_factor
export coil_heat_transfer, coil_length_from_constraints

# Compressible flow
export prandtl_meyer, mach_from_pm, area_mach_ratio, mach_from_area_ratio
export thrust_coefficient, specific_impulse, vandenkerckhove, nozzle_size, bartz_htc

# CEM protocol
export geometry_sdf, trunk_outer_sdf, bbox, entry_sdf, exit_sdf
export port_positions, port_exits, channel_radius
export remaining_solid, base_solid, physics
export covered_ports, solve, render, render_all
export voxelize_scene
export apply_infill!, export_stl

# CEM presets
export WATER_60C, LOX, RP1, LH2
export INCONEL718, STEEL316L, AL6061
export LOX_RP1, LOX_LH2, LOX_CH4

# CEM Heat Exchanger
export render_hx, render_hx_channels


# CEM Wiring
export WiringProblem, WiringSolution

# CEM Aerospike
export size_aerospike, aerospike_spike_body_sdf, spike_setup, chamber_setup

# TopOpt
export SIMPParams, TopOptMesh, TopOptResult, FilterCache
export nelems, nnodes_mesh, node_id
export ferrite_grid, setup_dofhandler
export make_cellvalues, element_stiffness, element_stiffness_unit
export assemble_global_K!
export compute_sensitivity, compliance
export build_filter, filter_density!, filter_sensitivity!
export project_heaviside!, heaviside_sensitivity!
export oc_update!, density_change
export simp_solve, cell_centers
export density_to_sdf, density_as_modulation, write_vtk
export passive_from_sdf, topopt_to_sdf_fn

end # module GaSdf
