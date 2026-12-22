# CLAUDE.md

This file provides guidance to coding agents working in this repository.

## Project Overview

**ga-sdf** is a lean, deterministic computational engineering toolkit in Julia inspired by LEAP 71 (PicoGK / Noyron). It combines:
- **Geometric Algebra / PGA** (`src/pga.jl`, `src/ga_sdf.jl`) for rigid transforms, rotors, motors, radial/screw replication, and SDF/TPMS primitives
- **PicoGK-style Block-Sparse Voxel Kernel** (`src/sparse_grid.jl`, `src/lattice.jl`, `src/voxelizer.jl`, `src/mesh_export.jl`, `src/dfm.jl`) for low-RAM narrow-band booleans, Eikonal re-distanciation, morphology (`Offset`, `Shell`, `Fillet`), first-class `Lattice` rasterization, parallel sparse Marching Cubes → binary `.stl` / native multi-body `.3mf` (`export_3mf`, `weld_mesh`) / `.vtu`, and native LPBF overhang DFM auditing (`analyze_overhang`, `find_best_build_orientation`, `check_build_volume`, `export_overhang_vtk`)
- **Physics Library** (`src/physics/`) for fluid properties, turbulent/curved-duct correlations, and compressible rocket flow (Bartz HTC, nozzle sizing)
- **Coupled Engineering Models** (`src/models/`) — standalone, physics-driven components without abstract CEM pipeline layers:
  - `compact_hx.jl` — Two-fluid TPMS compact heat exchanger (`Schwartz-D` / `Gyroid`) with smooth level-set hot/cold sealing; `solve_compact_hx(spec; friction=:lbm)` sizes core friction with the periodic LBM (`compact_hx_feedback.jl`)
  - `swirl_injector.jl` — Bi-propellant coaxial swirl rocket injector head (stacked LOX/Fuel plenums, PGA rings, GA-rotated swirl slots, internal `Lattice` dome truss)
  - `regen_nozzle.jl` — Regeneratively-cooled Rao bell rocket nozzle with tapered helical wall channels and integral toroidal manifolds
  - `rocket_engine.jl` — Monolithic 10 kN Methalox rocket engine coupling the regen nozzle directly into the swirl injector's Fuel plenum (zero external transfer lines)
  - `centrifugal_pump.jl` — Two-part electric-driven cryogenic LOX centrifugal pump (helical inducer + 7+7 PGA backward-curved impeller + spiral volute + rear brushless motor mount + zero rotor-stator clash check)
  - `propulsion_assembly.jl` — Complete 10 kN electric-pump-fed Methalox powerpack uniting `RocketEngine`, LOX & CH₄ `CentrifugalPump`s, finned brushless motor housings, 3D curved transfer ducts (`route_se3_duct` via PGA `slerp_se3`), and `Lattice` mounting truss via `PortFrame` / `Motor` composition
  - `aerospike_engine.jl` — Monolithic 10 kN Methalox **dual-regeneratively-cooled** toroidal aerospike (exact Angelino Prandtl-Meyer truncated spike + Angelino-tilted cowl lip with audited unpinched sonic throat `A_min ≈ 100% A_t`; **CH₄** cools inner spike via central core → base cavity → 24 helical spike-skin channels → `47°` V-vault Fuel plenum; **LOX** cools outer cowl & sonic lip via Outer Supply Torus → 24 DOWN + 24 UP alternating hairpin channels + sonic lip turnaround ring → `47°` V-vault LOX plenum → 18 coaxial elements; 6 vented core pockets; inverted `-Z` LPBF `1.3%` overhang `> 45°`). Cooling is marched station by station (`aerospike_cooling.jl`, real CH₄/O₂ properties from `cryo_props`): **the default design is not thermally feasible** (both coolants saturate)

## Running Code & Tests

```bash
# Run full test suite (all models include 3D flood-fill zero-leak checks)
julia -t auto --project=. -e 'using Pkg; Pkg.test()'

# Run demos (export binary .stl / .vtu into output/)
julia -t auto --project=. examples/demo_compact_hx.jl
julia -t auto --project=. examples/demo_swirl_injector.jl
julia -t auto --project=. examples/demo_regen_nozzle.jl
```

## Architecture

```
src/GaSdf.jl                 ← Package entry point (~1-3s warm load, CPU multithread)
├── src/pga.jl               ← Projective Geometric Algebra R(3,0,1)
├── src/ga_sdf.jl            ← Vec3, Rotor, Motor, SDF primitives, TPMS, sweeps, profiles
├── src/sparse_grid.jl       ← Block-sparse 16³ SparseGrid: booleans, Eikonal redistance, Offset/Shell/Fillet, queries
├── src/lattice.jl           ← First-class Lattice (spheres + exact tapered beams) rasterized directly into SparseGrid
├── src/voxelizer.jl         ← Narrow-band 2-pass sparse CPU voxelizer (`make_grid`, `voxelize`, `voxelize_on`)
├── src/mesh_export.jl       ← Block-sparse Marching Cubes + fast binary STL & ParaView VTU writers
├── src/dfm.jl               ← Native LPBF overhang analysis, orientation optimizer, build-volume check & VTU heatmap
├── src/physics/             ← FluidProps, turbulent/curved-duct correlations, compressible flow, Bartz HTC
└── src/models/              ← Coupled models: Spec → size_* → build_* → verify_* → export_*
    ├── compact_hx.jl
    ├── swirl_injector.jl
    ├── regen_nozzle.jl
    ├── rocket_engine.jl
    ├── centrifugal_pump.jl
    ├── propulsion_assembly.jl
    └── aerospike_engine.jl
```

## Design Principles

1. **Kernel vs. Engineering Models Separation (PicoGK / Noyron)**:
   - Keep `sparse_grid.jl` + `lattice.jl` + `ga_sdf.jl` purely geometric and domain-agnostic.
   - Each engineering component in `src/models/` owns its coupled `Spec → Sizing → Model → Verification → Export` pipeline directly. Do not reintroduce generic `CEMProblem`/`CEMSolution` layers.
2. **Sparse-First Geometry**:
   - Always operate on `SparseGrid` (`make_grid`, `voxelize_on`, `rasterize_lattice!`, `sparse_union!`, `sparse_subtract!`, `sparse_offset`). Never allocate full dense `Array{Float32,3}` volumes in model builders.
3. **Topological Verification by Construction**:
   - Every fluid-bearing model must include a 3D voxel flood-fill verifier proving flow continuity (inlet → outlet) and zero cross-leak / zero burn-through on the actual exported `SparseGrid`.

## Codebase Index

Before implementing any new feature or function, read `docs/codebase_index.md` to reuse existing building blocks, and update it when adding reusable functions or models.

## Conventions

- `Float32` for SDF / voxel grids (mm units); `Float64` for SI physics calculations
- SDF convention: **negative = inside material**, positive = outside void
- Docs and `TODO.md` are in French
