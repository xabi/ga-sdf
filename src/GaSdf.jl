module GaSdf

using LinearAlgebra
@static if Sys.isapple()
    using AppleAccelerate
end
using StaticArrays
using Random
using Printf
using Statistics: mean
using Meshing
using GeometryBasics
using FileIO
using MeshIO
using WriteVTK
using Zlib_jll

# ── Compute backend (CPU sparse multithread) ──────────────────
const HAS_CUDA    = false
const HAS_METAL   = false
const GPU_BACKEND = :cpu

# ── Core kernel includes (dependency order) ───────────────────
include("pga.jl")
import .PGA: (∧), (∨)
include("ga_sdf.jl")
include("gpu_backend.jl")
include("sparse_grid.jl")
include("sparse_fields.jl")
include("lattice.jl")
include("voxelizer.jl")
include("mesh_export.jl")
include("voxel_mesh.jl")
include("tetra_mesh.jl")
include("dfm.jl")
include(joinpath("physics", "physics.jl"))
include(joinpath("physics", "lbm.jl"))
include(joinpath("physics", "lbm_transport.jl"))
include(joinpath("physics", "periodic_heat.jl"))
include(joinpath("models", "compact_hx.jl"))
include(joinpath("models", "tpms_cell.jl"))
include(joinpath("models", "compact_hx_feedback.jl"))
include(joinpath("models", "swirl_injector.jl"))
include(joinpath("models", "regen_nozzle.jl"))
include(joinpath("models", "rocket_engine.jl"))
include(joinpath("models", "centrifugal_pump.jl"))
include(joinpath("models", "propulsion_assembly.jl"))
include(joinpath("models", "aerospike_engine.jl"))
include(joinpath("models", "aerospike_cooling.jl"))
include(joinpath("physics", "wall_conduction_2d.jl"))
include(joinpath("physics", "solid_conduction_3d.jl"))
include("thermal_transfer.jl")
include("calculix_results.jl")
include("calculix_modes.jl")
include("calculix_cycles.jl")
include(joinpath("models", "aerospike_thermal_3d.jl"))
include("design_loop.jl")
include(joinpath("models", "aerospike_design_loop.jl"))
include(joinpath("models", "aerospike_throat_loop.jl"))
include(joinpath("models", "aerospike_throat_coupon.jl"))
include("calculix_feedback.jl")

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

# Backend
export HAS_CUDA, HAS_METAL, GPU_BACKEND, gpu_info

# Sparse voxel storage (PicoGK-style Voxels kernel)
export SparseGrid, densify, sparsify, active_blocks, n_active, occupancy, memory_bytes
export voxel_size, empty_like, sparse_compact!
export ScalarField, VectorField, field_gradient, field_stats
export sparse_min!, sparse_union!, sparse_union
export sparse_intersect!, sparse_intersect
export sparse_subtract!, sparse_subtract
export sparse_smooth_union!, sparse_smooth_union
export sparse_negate!, sparse_negate
export sparse_erase_where_negative!
export sparse_redistance!, sparse_offset, sparse_double_offset
export sparse_fillet, sparse_round, sparse_smooth, sparse_shell
export sparse_sample, sparse_normal, sparse_closest_point, sparse_raycast
export sparse_volume_mm3, sparse_surface_area_mm2, sparse_bbox

# First-class Lattice primitive (PicoGK-style)
export Lattice, LatticeSphere, LatticeBeam
export add_sphere!, add_beam!, add_polyline!, lattice_bbox, transform_lattice
export rasterize_lattice!, voxelize_lattice

# GA primitives
export hodge_dual, make_rotor, make_rotor_from_axis, rotor_reverse, apply_rotor, rotor_from_basis
export motor_rotor, motor_origin, motor_reverse, apply_motor, motor_to_local
export motor_from_frame, motor_xaxis, motor_yaxis, motor_zaxis, motor_align
export PortFrame, transform_port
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

# Frames + profiles + sweep
export in_frame, profile_circle, profile_ellipse, profile_rect, profile_rounded_rect
export profile_polygon, profile_superformula, profile_figure8
export sdf_sweep, bspline_pts, frame_at

# Mechanical
export sdf_helix, sdf_thread, sdf_knurl

# Scene composition
export place, compose

# Voxelizer & mesh export
export make_grid, voxelize, voxelize_on, offset, carve_sdf!, paint_sdf!, port_connectors, carve_channels!, recompute_sdf!
export carve_path!, paint_path!
export carve_path_cps!, paint_path_cps!, carve_channels_cps!
export carve_sdf_local!
export extract_mesh, weld_mesh, export_stl, export_vtk, export_3mf, export_mesh, decimate_stl
export VoxelMesh, voxel_mesh, export_calculix, export_calculix_pressure
export TetraMesh, tetra_mesh, project_tetra_mesh
export nodal_temperatures, export_calculix_temperature
export CalculixResult, read_calculix, export_calculix_output, calculix_fields, von_mises
export CalculixModes, export_calculix_modal, read_calculix_modes, solve_calculix_modes
export CalculixPlasticStep, export_calculix_cycles, read_calculix_cycles, solve_calculix_cycles
export solve_calculix_pressure, reinforce_calculix

# Additive Manufacturing DFM (LPBF / SLM overhang analysis & orientation search)
export LPBF_MACHINES, OverhangReport, read_binary_stl
export analyze_overhang, find_best_build_orientation, check_build_volume, export_overhang_vtk

# Steady 3D conduction on solid voxels
export WallLaw, WallTemperature, solve_solid_conduction, conduction_hotspots
export aerospike_temperature_map, export_aerospike_temperature
export ThroatLimits, throat_sector_map, solve_throat_cooling
export throat_coupon, verify_throat_coupon, throat_coupon_section, export_throat_coupon

# Physics constants & fluid properties
export R_univ, g0, σ_SB
export fluid, FLUIDS, cryo_props, cryo_saturation, cryo_temperature, cryo_critical, cryo_orifice_flow
export cryo_pseudocritical_T, jackson_hall_factor
export copper_alloy
export combustion_props, combustion_spec_kwargs, cantera_combustion
export solve_channel_wall_2d, solve_cowl_lip_2d, solve_spike_ridge_2d, audit_aerospike_thermal_2d, audit_rocket_thermal_2d
export lbm_flow, lbm_mean_flow, periodic_heat

# Turbulent flow
export pipe_velocity, nozzle_radius, reynolds, blasius_friction, colebrook_friction
export gyroid_lbm_friction
export dittus_boelter, gnielinski, norris_roughness_factor, pipe_sizing, darcy_pressure_drop, channel_diameter_from_dp

# Curved duct
export curvature_ratio, dean_number, coil_nusselt_factor, coil_friction_factor
export coil_heat_transfer, coil_length_from_constraints

# Compressible flow
export prandtl_meyer, mach_from_pm, area_mach_ratio, mach_from_area_ratio
export thrust_coefficient, specific_impulse, vandenkerckhove, nozzle_size, bartz_htc, bartz_htc_local

# Coupled engineering models — Compact TPMS Heat Exchanger
export CompactHXSpec, CompactHXSizing, CompactHXModel
export measure_tpms_cell, solve_compact_hx, check_compact_hx_grid, tpms_cell_mask, hx_lbm_friction
export size_compact_hx, build_compact_hx, verify_hx_separation, export_compact_hx, audit_hx_friction

# Coupled engineering models — Bi-Propellant Coaxial Swirl Rocket Injector
export SwirlInjectorSpec, SwirlInjectorSizing, SwirlInjectorModel
export size_swirl_injector, build_swirl_injector, verify_injector_integrity, export_swirl_injector

# Coupled engineering models — Regeneratively-Cooled Bell Rocket Nozzle
export RegenNozzleSpec, RegenNozzleSizing, RegenNozzleModel
export size_regen_nozzle, build_regen_nozzle, verify_nozzle_cooling, export_regen_nozzle

# Coupled engineering models — Monolithic Integrated Rocket Engine (Nozzle + Swirl Injector)
export RocketEngineSpec, RocketEngineSizing, RocketEngineModel
export size_rocket_engine, rocket_engine_ports, build_rocket_engine, verify_rocket_engine, export_rocket_engine

# Coupled engineering models — Electric Cryogenic Centrifugal Pump (e-Pump)
export CentrifugalPumpSpec, CentrifugalPumpSizing, CentrifugalPumpModel
export size_centrifugal_pump, centrifugal_pump_ports, build_centrifugal_pump, verify_centrifugal_pump, export_centrifugal_pump

# Coupled engineering models — Complete 10 kN Methalox Electric-Pump-Fed Propulsion Assembly (PGA SE(3))
export PropulsionAssemblySpec, PropulsionAssemblySizing, PropulsionAssemblyModel
export size_propulsion_assembly, route_se3_duct, route_nozzle_hugging_duct, build_propulsion_assembly
export verify_propulsion_assembly, export_propulsion_assembly

# Coupled engineering models — Regeneratively-Cooled Toroidal Aerospike Rocket Engine (Prandtl-Meyer + LPBF)
export AerospikeSpec, AerospikeSizing, AerospikeModel
export size_aerospike_engine, build_aerospike_engine, verify_aerospike_engine, export_aerospike_engine, aerospike_cooling

# Generic Parametric Design Loop + 3D-Guided Aerospike Loop
export DesignMove, DesignEval, DesignHistoryEntry, DesignLoopResult, DesignProblem
export run_design_loop, compare_control
export AerospikeCandidate, aerospike_candidate, aerospike_design_problem
export solve_aerospike_design, aerospike_control_comparison

end # module GaSdf
