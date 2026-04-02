# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

**ga-sdf** is a Julia toolkit for designing thermally-managed aerospace components (aerospike nozzles, heat exchangers) using Geometric Algebra (GA) for transforms and Signed Distance Fields (SDFs) for implicit geometry. It includes a composable CEM (Composable Engineering Method) framework for multi-physics design pipelines.

## Running Code

This is a Julia project — no compilation step. Code is loaded via `include()`.

```julia
# Install dependencies (once)
# In Julia REPL: ] activate . then ] instantiate

# Run a demo (e.g., full aerospike pipeline)
julia> include("examples/demo_spike.jl")
julia> demo_spike_full()

# Run heat exchanger demo
julia> include("examples/demo_hx.jl")

# Use CEM framework directly
julia> include("cem/cem_framework.jl")
julia> spike_sol = solve(SpikeProblem(10_000.0, 5e6))
```

There is no formal test suite. The `examples/demo_*.jl` scripts serve as integration tests and produce STL files in `output/`.

## Architecture

### Module Dependency Tree

```
cem/cem_framework.jl          ← Main entry point for full pipeline
  ├── src/harmonic_paths.jl   ← Coverage path planning (Laplace + RK4)
  │   └── src/voxelizer.jl    ← SDF → voxel grid (CUDA/Metal/CPU)
  │       └── src/ga_sdf.jl   ← Core: GA types + SDF primitives (pure, no I/O)
  ├── src/surface_paths.jl    ← Axisymmetric channel planning
  ├── src/manifold_routing.jl ← Pipe network topologies (star, MST, annular, dome)
  └── src/physics/physics.jl  ← Physical constants, fluid props, flow correlations
      ├── compressible_flow.jl
      ├── turbulent_flow.jl
      ├── fluid_properties.jl
      ├── curved_duct.jl
      └── constants.jl

cem/cem_aerospike.jl          ← Aerospike sizing (Angelino MOC) + geometry
cem/cem_hx.jl                 ← Figure-8 two-fluid heat exchanger
```

All files use `include()` (no Julia module/package system). `ga_sdf.jl` is pure algebra with no I/O — it's the foundation everything else builds on.

### CEM Framework Pattern

Problems describe *what* (physics constraints), Solutions describe *how* (dimensions + geometry). Solutions chain as inputs to downstream problems:

```
SpikeProblem → SpikeSolution
  → CoolingProblem → CoolingSolution
    → ManifoldProblem → ManifoldSolution
      → StructuralProblem → StructuralSolution
        → RenormProblem → InfillProblem → render
```

Every `CEMSolution` implements a protocol: `geometry_sdf()`, `bbox()`, `entry_sdf()`, `exit_sdf()`, `port_positions()`, `channel_radius()`, `remaining_solid()`, `physics()`.

### SDF-Centric Design

All geometry is implicit: `p::Vec3 → Float32` (negative inside). No explicit mesh until final STL export via marching cubes. This enables GPU-parallel voxelization, smooth booleans, and easy parameterization.

### Key Types

```julia
const Vec3 = SVector{3, Float32}   # GPU-friendly 3D vector
struct Bivec3                       # GA bivector (rotation plane)
struct Rotor                        # GA rotor (unit quaternion equivalent)
struct Motor                        # Rigid transform (rotor + translation)
struct Frames                       # Polyline with Frenet frames for sweeps
```

### GPU Backend

`src/gpu_backend.jl` auto-detects CUDA > Metal > CPU. Voxelization dispatches accordingly.

## Codebase Index

Before implementing any new feature or function, **always read `docs/codebase_index.md`** to check for existing functionality or nearby building blocks. This avoids duplication and ensures new code builds on what already exists.

After each commit/push that adds significant new functions, types, or modules, **update `docs/codebase_index.md`** to reflect the additions. A function is worth indexing if it could realistically be reused in another context.

## Key Conventions

- Float32 throughout for GPU compatibility (mm-scale SDF precision)
- Cooling/manifold paths are `Vector{Vec3}` polylines
- SDF convention: negative inside material, positive outside
- Documentation in `docs/` is in French
- `TODO.md` tracks the development roadmap (in French)
