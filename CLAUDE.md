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
  - `rocket_engine.jl` — Monolithic 10 kN Methalox rocket engine coupling the regen nozzle directly into the swirl injector's Fuel plenum via 53 subsonic exit trim orifices (`r = 0.90 mm`, `1.89 MPa`, `Cd_trim = 0.70` unmeasured assumption; zero external transfer lines)
  - `centrifugal_pump.jl` — Two-part electric-driven cryogenic LOX centrifugal pump (helical inducer + 7+7 PGA backward-curved impeller + spiral volute + rear brushless motor mount + zero rotor-stator clash check)
  - `propulsion_assembly.jl` — Complete 10 kN electric-pump-fed Methalox powerpack uniting `RocketEngine`, LOX & CH₄ `CentrifugalPump`s, finned brushless motor housings, 3D curved transfer ducts (`route_se3_duct` via PGA `slerp_se3`), and `Lattice` mounting truss via `PortFrame` / `Motor` composition
  - `aerospike_engine.jl` — Monolithic 10 kN Methalox **dual-regeneratively-cooled** toroidal aerospike (exact Angelino Prandtl-Meyer truncated spike + Angelino-tilted cowl lip with audited unpinched sonic throat `A_min ≈ 100.1% A_t`; **CH₄** cools 100% of inner spike + truncated base via central core → 6 tilted 41° tubular feeder struts → split torus at `z = −14 mm` → Kirchhoff-balanced parallel branches: **48 upper helical channels** `73°→32°` to `47°` V-vault Fuel plenum + **32 lower helical channels** `62°→24°` down to `z_tip` → Base Impingement Cavity → 6 vertical return risers inside the 6 structural ribs → Fuel plenum; **LOX** cools outer cowl & sonic lip in 1-pass UP via Outer Supply Torus → 12 cold vertical outer downcomers → lip distribution torus → 48 variable-pitch helical UP channels `62°→15°` → `47°` V-vault LOX plenum → 18 coaxial elements; 6 full-depth vented self-supporting core bays (`28.1 kg` CuCrZr, zero trapped powder); inverted `-Z` LPBF `1.9%` overhang `> 45°`, EOS M290). Cooling is marched station by station (`aerospike_cooling.jl`, real CH₄/O₂ properties from `cryo_props`, supercritical `9 / 9 MPa`, coolant acceleration and meridional wall conduction included): **feasible in the 1D smooth baseline only** (`T_wall = 862 / 865 K` CH₄ UP/DN, `814 K` LOX, limit `900 K`, `ΔP = 1.41 / 1.52 MPa`). Diagnostic audits (`audit_aerospike_thermal_2d`) show this baseline omits supercritical film deterioration (Cook / JH `n = 0.4` rough–smooth bracket `891–1 510 K`), 2D rib fin resistance (`+23–93 K`, plus `+4–22 K` from the `0.35 mm` voxel offset), and an uncooled `10.8 mm` cantilever on the `71.3°` sonic cowl lip (`~2 091 K` in 2D axisymmetric conduction even without film deterioration); the 18 gas/gas shear-coaxial elements are sized on the hot jacket outlet states (`cryo_orifice_flow`), and the upstream pressure excess (`dp_ox_trim_Pa = 3.88 MPa`, `dp_fuel_trim_Pa = 4.14 MPa`) is dissipated by 3 sets of sonic channel-exit trim orifices modelled in the 3D geometry (`48× O₂ r = 0.92 mm`, `48× CH₄ up r = 0.70 mm`, `6× CH₄ risers r = 1.11 mm`, `Cd_trim = 0.70` unmeasured assumption)

## Running Code & Tests

Agents evaluate code in the persistent Julia session exposed by Kaimon (`http://127.0.0.1:2828/mcp`). Do not start a fresh `julia -e` for each experiment. The server runs as the user service `kaimon.service`. If no session is connected, call `start_session` with `project_path=/home/xabi/work/julia/ga-sdf` (`-t auto`). The eval tool is `ex`, and the code goes in parameter `e`. An eval longer than 30 s becomes a job: poll it with `check_eval`. Tests go through `run_tests`, then `check_tests` if still running. Revise comes from the user Julia environment (`~/.julia/environments/v1.13` and `startup.jl`), not from this package, and reloads edited source in that session.

An interactive Julia REPL started in this project connects on its own (`~/.julia/config/startup.jl`). Dashboard: `kaimon`.

The shell commands below remain the fallback when Kaimon is stopped, and the way to run the full suite or a demo outside the session:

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
