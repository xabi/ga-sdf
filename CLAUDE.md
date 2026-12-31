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
  - `aerospike_engine.jl` — Monolithic 10 kN Methalox **dual-regeneratively-cooled** toroidal aerospike at **`p_c = 20 bar`, sans film cooling** (film kept only as a possible reserve; exact Angelino Prandtl-Meyer truncated spike `ε = 10`, `Me = 3.28`, `Isp_vac = 332.8 s`, `Isp_SL = 268.6 s` vs `281.9 s` at `30 bar`, inscribed `C¹` circular throat arc `R_f = 4.0 mm` at `r_crest = 93.96 mm` axially shifted `−0.59 mm` for exact `A_min = 100.0% A_t`, replacing the sharp `72.5°` corner that hit `1 031 K` in 3D at `0.3 mm` / `1 058 K` at `0.4 mm` / `1 066–1 094 K` in 2D on `a65cdb2`; exact 2D normal channel offset with local `t_hot_throat = 1.00 mm` at throat arc [measured `1.00–1.10 mm` at `0.40 mm` voxels, `σ_hoop = 6.0 MPa`, `σ_bend = 7.9 MPa`] blending to `1.35 mm` elsewhere). **CH₄** cools 100% of inner spike + truncated base via central core → 6 tilted 41° tubular struts → split torus at `z = −14 mm` → Kirchhoff-balanced parallel branches (`29.5%` lower, `ΔP` residual `2.2e-7`): **64 upper helical channels** `r = 0.65→0.80 mm`, `73°→32°` to `47°` V-vault Fuel plenum + **48 tapered lower helical channels** `r = 0.55→0.65 mm`, `65°→35°` down to `z_tip` → Base Impingement Cavity → 6 vertical return risers → Fuel plenum (`ΔP = 2.27 MPa`, `p_out = 6.73 MPa`). **LOX** cools outer cowl & blunt cooled sonic lip (`z_bot = −5.5 mm`) fed **directly at the lip**: 2 `±Y` radial ports → outer lip collector torus (`R = 112.3 mm`, `z = +3.4 mm`, `r = 4.0 mm`) → 24 short feeders → **24 horizontal `-Z` teardrop tangential jets** (`r = 0.95 mm`, `25°` from tangent, `v_jet = 29.4 m/s`, `ΔP_jet = 573 kPa`) → swirled lip torus (`r = R_e + 2.8`, `z = −2.0 mm`, `r_tor = 1.25 mm`, `t_min = 1.55 mm`, `σ_hoop = 7.3 MPa`, `v = 12.7..31.4 m/s`, zero stagnation) → **64 helical UP channels** `r = 0.70→1.25 mm`, `62°→15°` → `47°` V-vault LOX plenum (`ΔP = 2.79 MPa`, `p_out = 6.21 MPa = 1.23× p_crit_O2`; the 1D sizing includes `145 kW` of lip heat from the 3D map, `Q_ox_feed_W + Q_ox_torus_W`). Supercritical `9 / 9 MPa` supply with `dp_regen_max_Pa = 3.5 MPa`; 18 gas/gas shear-coaxial elements (`r_ox = 3.25 mm`, `gap = 0.94 mm`) behind 3 sets of sonic channel-exit trim orifices (`64× O₂ r = 1.03 mm` incl. `ox_trim_oversize = 1.05`, LOX supply to be regulated to `~8.2 MPa` in normal operation, `64× CH₄ up r = 0.65 mm`, `6× CH₄ risers r = 1.34 mm`, `Cd_trim = 0.70` unmeasured assumption). **Explicit rough/smooth thermal bracket (`JH n = 0.4`, sans film)**: passes `< 900 K` under Norris LPBF roughness (`ε = 15 µm`) in 1D (`820 / 699 / 749 K`), `~17`-station 2D rib sweep (`870 / 791 / 888 K`), spike throat ridge **`787–824 K` across solvers** (`786.5 K` in 2D axisymmetric `solve_spike_ridge_2d` [`85/15` slot smoothing rib/channel gap], `794.4 K` with `λ(T)`, `777.2 K` at `0.08 mm`; **`824 K` at `0.40 mm` in cut-corrected 3D voxel conduction** [`±30°` solved, `|θ| ≤ 22.5°` read; was `836 K` at `0.3 mm` / `845 K` at `0.4 mm` before cut correction], rest of spike `≤ 726 K`), and blunt cowl lip at `v_min` + `25%` unmeasured plume (`814–827 K` 2D / `800 K` coupled 3D at `0.40 mm` [`823 K` before cut correction]; stagnant control `1 143 K`; hot gas on the collector rim is unmeasured: at `0.40 mm` cut-corrected `869 K` [off-corner `z=+0.09`] and `101 %` LOX flow at `rim_plume = 0.25`, `822 K` and `112 %` with a simulated 3 mm C/C tile [`2 376 K` hot face, not drawn]; fine `0.25 mm` `±30°` lip sector gives `894 / 864 K` [on/off `z=0` corner] at `rim=0.25` bare [`888 / 864 K` at `0.18 mm`] and `846 / 815 K` with tile → extrapolated bare `900 K` threshold `rim_plume ≈ 0.27–0.30` on corner [`~0.38` off corner], coinciding with `100–98 %` O₂ trim flow; sharp-corner `100 → 25 %` step at `z=0` is a model assumption, not a proven bound), **but margin is not demonstrated** (plume sensitivity `863–985 K` for `35–50%`, `~1 086 K` if torus `h_c` is halved) **and smooth-tube `JH (0.4)` exceeds `900 K` everywhere** (`1 152 / 1 033 / 1 330 K` 1D, `1 181 / 1 132 / 1 440 K` 2D, `1 178 K` 3D [before cut correction] / `1 200 K` 2D ridge, `1 198–1 353 K` lip); `feasible` checks only 1D rough cooling, `ΔP`, single-phase, and trims (not 2D, smooth bound, LCF/creep, or O₂ compatibility; hot-wall `σ_th ≈ 131 MPa` at throat arc, `179–183 MPa` at cowl/lip exceeding indicative hot CuCrZr `σ_y` [order of magnitude, to be sourced] → LCF plastic regime, GRCop-42 if high-cycle life required). 6 vented core bays (`32.8 kg` CuCrZr, zero trapped powder); inverted `-Z` LPBF `2.0%` overhang `> 45°` / `0.8%` `> 60°`, `244.3 × 258.9 × 304.2 mm` (exceeds EOS M290; fits SLM 280, Velo3D Sapphire, EOS M400)

## Running Code & Tests

Agents evaluate code in the persistent Julia session exposed by Kaimon (`http://127.0.0.1:2828/mcp`). Do not start a fresh `julia -e` for each experiment. The server runs as the user service `kaimon.service`. If no session is connected, call `start_session` with `project_path=/home/xabi/work/julia/ga-sdf` (`-t auto`). The eval tool is `ex`, and the code goes in parameter `e`. An eval longer than 30 s becomes a job: poll it with `check_eval`. Tests go through `run_tests`, then `check_tests` if still running. Revise comes from the user Julia environment (`~/.julia/environments/v1.13` and `startup.jl`), not from this package, and reloads edited source in that session.

An interactive Julia REPL started in this project connects on its own (`~/.julia/config/startup.jl`). Dashboard: `kaimon`.

**Which tests to run.** While working, run only the tests touched by the change. Run the full suite (about 24 min) from time to time, and always before a merge: the selection matches names in the source and can miss calls built from strings.

```bash
julia scripts/test_impacted.jl          # run the test files whose code changed since they last passed
julia scripts/test_impacted.jl --list   # show them and why, run nothing
julia scripts/test_impacted.jl --all    # full suite, records what passed
julia scripts/test_impacted.jl --watch --notify t42   # rerun on edits, message that herdr terminal on failure only
```

State is kept per worktree in `tmp/test_state.toml` (ignored by git): a new worktree starts with every file to run. After a green `Pkg.test()`, `--accept` records the current code as passing; never use it to silence a failure.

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
├── src/design_loop.jl       ← Generic mixed continuous/categorical parametric design loop (`run_design_loop`, `compare_control`)
├── src/physics/             ← FluidProps, CoolProp cryo tables, Cantera CH₄/O₂ equilibrium tables (`combustion.jl`), turbulent/curved-duct correlations, compressible flow, Bartz HTC
└── src/models/              ← Coupled models: Spec → size_* → build_* → verify_* → export_*
    ├── compact_hx.jl
    ├── swirl_injector.jl
    ├── regen_nozzle.jl
    ├── rocket_engine.jl
    ├── centrifugal_pump.jl
    ├── propulsion_assembly.jl
    ├── aerospike_engine.jl
    └── aerospike_design_loop.jl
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
