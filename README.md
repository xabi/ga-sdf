# GaSdf.jl

**A just-for-fun computational engineering playground in Julia** — experimenting with a **PicoGK-style block-sparse voxel kernel**, **Projective Geometric Algebra (`R(3,0,1)` PGA)**, **1D thermo-fluid sizing**, **3D topological zero-leak checks**, and **metal 3D-printing (LPBF) overhang analysis**.

> **Heads-up — personal hobby project!** This repo is an experimental sandbox built purely for fun and learning, inspired by [LEAP 71](https://leap71.com) (*PicoGK* / *Noyron*). The goal is to explore generating complex internal-channel geometries purely from math and Julia code — **not** to build a production CAD kernel or flight-ready rocket hardware. Don't try to strap one of these STLs to a test stand! 😉

![10 kN Methalox e-Pump Powerpack — Full Assembly and Cutaway](docs/images/propulsion_assembly.png)

---

## Why GaSdf?

Traditional B-Rep CAD struggles when blending dozens of helical cooling channels, TPMS heat-exchanger lattices, spiral pump volutes, and self-supporting additive manufacturing constraints into a single watertight solid.

**GaSdf.jl** takes a lean, pure-Julia, multithreaded CPU approach (~2–3 s warm load, zero heavy GPU/solver dependencies):

- **Block-Sparse `16³` Voxel Kernel (`SparseGrid`)** — VDB-style narrow-band storage (`~10–20%` occupancy, saving `5–10×` RAM vs dense grids), complete booleans (`sparse_union!`, `sparse_subtract!`, `sparse_intersect!`, `sparse_smooth_union!`), 3D Godunov Eikonal re-distancing (`sparse_redistance!`), and morphological ops (`sparse_offset`, `sparse_shell`, `sparse_fillet`, `sparse_round`).
- **First-Class `Lattice` Primitive** — spheres and exact tapered beams (Inigo Quilez round/capped cones) rasterized directly into `SparseGrid` and rigidly transformed in `SE(3)` via `transform_lattice(lat, M)`.
- **Exact Projective Geometric Algebra (`PGA R(3,0,1)`)** — singularity-free 8-component `Motor` rigid transforms (exact even at `180°`), `motor_log` / `motor_exp` / `slerp_se3` screw geodesics, `PortFrame` mechanical/fluidic port alignment (`motor_align`), and `radial_copies` / `screw_copies` replication.
- **3D Topological Verification by Construction** — every fluid-bearing model runs a 3D voxel flood-fill directly on the exported `SparseGrid` to prove end-to-end flow continuity, zero internal cross-leak, zero wall burn-through, and `0.0 mm³` rotor-stator interference.
- **Native LPBF Metal Additive DFM (`src/dfm.jl`)** — multithreaded overhang analysis (`>45°` / `>60°`), 14-direction build orientation search (`find_best_build_orientation`), industrial build-volume checks (`:eos_m290`, `:eos_m400`, `:slm_280`, `:slm_500`, `:velo3d_sapphire`), and ParaView `.vtu` overhang heatmaps.
- **Fast Binary STL + Native `.3mf` + ParaView VTU + QEM Decimation** — block-sparse Marching Cubes writing IEEE-754 binary `.stl`, **native `.3mf`** (3MF Core Spec v1.2.3 via stdlib `Zlib_jll`: exact `mm` units, welded manifold vertices, multi-body assemblies with `#RRGGBB` colors, `~5.6×` smaller than binary STL losslessly!), and `.vtu`, paired with an optional C++ Quadric Edge Collapse decimator (`decimate_stl` via `uv run scripts/decimate.py`, reducing `~400 MB` voxel meshes down to `< 10 MB` for slicers and WebGL viewers).

---

## LPBF Metal 3D-Printing DFM in Action

Encoding additive manufacturing rules directly into the SDF geometry turns a classic flat-headed monolithic 10 kN Methalox rocket engine into a **support-free, EOS M290–compatible** part:

![Before vs After LPBF Self-Supporting Monolithic Rocket Engine](docs/images/rocket_engine_lpbf_dfm.png)

| Metric (`+Z` build, `0.35 mm` voxel) | Classic Flat Head | LPBF Self-Supporting (`46–48°`) | Reduction |
|---|---:|---:|---:|
| Unsupported overhang `> 45°` | `12.2%` (`365.1 cm²`) | **`0.2%` (`7.1 cm²`)** | **51× less** |
| Severe overhang `> 60°` (flat roofs/flanges) | `9.0%` (`267.3 cm²`) | **`0.1%` (`2.8 cm²`)** | **95× less** |
| Build envelope (`EOS M290: 250×250×325 mm`) | `168 × 157 × 291 mm` | **`168 × 157 × 323.9 mm`** | **Fits EOS M290** |
| 3D flood-fill (`28/28` regen ch, `0` leaks) | PASS | **PASS** | Unchanged |

Key SDF rules encoded in [`src/models/rocket_engine.jl`](src/models/rocket_engine.jl):
1. Convergent nozzle wall kept `≤ 41.5°` from vertical (`L_conv ≥ 1.78·(R_c − R_t)`).
2. **Nested `46°` conical vaults** for the injector hot face, Fuel plenum, and inter-propellant bulkhead (plus `47°` conical swirl-cup roofs).
3. **`47°` conical ogive LOX dome** with steep (`> 50°`) internal `Lattice` structural ribs.
4. **`47°` self-supporting lower chamfers** on the 12-bolt mounting ring and axial LOX flange.
5. **`48°` teardrop (`_sdf_teardrop_2d`) skirt torus and radial CH₄ port** seated flush on the build plate (`z = z_exit`).

---

## Coupled Engineering Models Gallery

All models follow a clean, standalone **`Spec → size_* → build_* → verify_* → export_*`** pipeline:

![Gallery of Coupled Engineering Models](docs/images/models_gallery.png)

| Model | File | Physics & Key Features | Automated 3D Verification |
|---|---|---|---|
| **Compact TPMS Heat Exchanger** | [`compact_hx.jl`](src/models/compact_hx.jl) | `Schwartz-D` / `Gyroid` bi-fluid core, `dittus_boelter` / `gnielinski`, smooth level-set hot/cold sealing, `sparse_offset` shell + `Lattice` cradle | Hot/cold continuity + zero cross-leak |
| **Coaxial Swirl Rocket Injector** | [`swirl_injector.jl`](src/models/swirl_injector.jl) | Stacked LOX/Fuel plenums, 7 PGA elements, 21 GA-rotated tangential swirl slots, `Lattice` dome truss | LOX & Fuel → chamber + zero internal cross-leak |
| **Regeneratively-Cooled Rao Nozzle** | [`regen_nozzle.jl`](src/models/regen_nozzle.jl) | $C^1$ Rao bell, Bartz HTC + Gnielinski × Dean, 28 tapered helical channels via PGA `radial_copies`, integral toroidal manifolds | `28/28` throat channels open + zero burn-through |
| **Monolithic 10 kN Methalox Engine** | [`rocket_engine.jl`](src/models/rocket_engine.jl) | Single-piece thrust chamber + swirl injector (28 regen channels feed straight into injector Fuel plenum), **LPBF self-supporting** (`0.2%` overhang) | End-to-end LOX & CH₄ + `28/28` channels + LPBF DFM + EOS M290 fit |
| **Electric Cryogenic Centrifugal Pump** | [`centrifugal_pump.jl`](src/models/centrifugal_pump.jl) | Euler turbomachinery + Wiesner slip + NPSH + brushless drive sizing; two parts: rotor (3-blade helical inducer + 7+7 filleted blades) & spiral volute casing | Suction → volute → discharge + **`0.0 mm³` rotor-stator clash** |
| **10 kN Methalox e-Pump Powerpack** | [`propulsion_assembly.jl`](src/models/propulsion_assembly.jl) | PGA `PortFrame` / `Motor` assembly of central engine + symmetric LOX & CH₄ e-pumps + finned motor cans + `SE(3)` LOX duct + **nozzle-hugging CH₄ downcomer** + `Lattice` truss | 8 end-to-end invariants (dual suction → chamber, `28/28` ch, `0` leaks, `0.0 mm³` dual rotor clash, 6-face non-clipping) |
| **Dual-Regen Toroidal Aerospike** | [`aerospike_engine.jl`](src/models/aerospike_engine.jl) | Angelino Prandtl-Meyer truncated spike (`ε=10`, `Me=3.28`), **dual-regenerative cooling**: CH₄ cools inner spike (24 helical ch) + **LOX cools outer cowl & sonic lip** (24+24 alternating hairpin ch + lip turnaround ring) → `47°` V-vault plenums → 18 coaxial elements | End-to-end CH₄ & LOX + `24/24` spike & `48/48` cowl ch + zero bypass/cross-leak + inverted `-Z` LPBF `0.6%` overhang (EOS M290) |

![10 kN Methalox Dual-Regenerative Toroidal Aerospike Engine](docs/images/aerospike_engine.png)

---

## Quickstart

### Requirements
- **Julia ≥ 1.11** (tested on Julia 1.13.4, multithreaded CPU)
- *(Optional)* [`uv`](https://docs.astral.sh/uv/) for QEM mesh decimation (`decimate_stl` via `scripts/decimate.py`)

### Install & Run Tests

```bash
git clone https://github.com/xabi/ga-sdf.git
cd ga-sdf

# Instantiate dependencies and run the full test suite (~500 tests incl. 3D flood-fill & LPBF DFM)
julia -t auto --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

### Run an Example Demo

```bash
# Monolithic LPBF-ready 10 kN Methalox rocket engine
julia -t auto --project=. examples/demo_rocket_engine.jl

# Two-part cryogenic electric centrifugal pump (impeller + volute casing)
julia -t auto --project=. examples/demo_centrifugal_pump.jl

# Full 10 kN Methalox electric-pump-fed powerpack (PGA SE(3) assembly)
julia -t auto --project=. examples/demo_propulsion_assembly.jl

# Regeneratively-cooled toroidal aerospike engine (Prandtl-Meyer + inverted -Z LPBF)
julia -t auto --project=. examples/demo_aerospike_engine.jl
```

Generated binary `.stl` and `.vtu` files are written to `output/` (gitignored) and can be opened directly in ParaView, MeshLab, Blender, or any slicer.

### Minimal Julia Example

```julia
using GaSdf

# 1. Physics-driven sizing (10 kN Methalox, Pc = 30 bar, O/F = 3.2, LPBF self-supporting)
spec   = RocketEngineSpec(thrust_N = 10_000.0, p_c_Pa = 3.0e6, OF_ratio = 3.2)
sizing = size_rocket_engine(spec)

# 2. Build monolithic 3D SparseGrid (~3.5 s on 12 CPU threads, ~166 MB sparse vs ~880 MB dense)
model  = build_rocket_engine(sizing; resolution = 0.35f0)

# 3. 3D topological flood-fill verification (zero cross-leak, 28/28 channels open)
verif  = verify_rocket_engine(model)

# 4. Native LPBF additive manufacturing DFM audit + ParaView overhang heatmap
dfm    = analyze_overhang(model.solid; build_dir = Vec3(0f0, 0f0, 1f0), verbose = true)
fit    = check_build_volume(dfm; machine = :eos_m290)
export_overhang_vtk(model.solid, "output/engine_dfm.vtu")

# 5. Export binary STL & native .3mf (full + cutaway) and optionally QEM-decimate
export_rocket_engine(model; prefix = "rocket_engine_0p35", formats = (:stl, :threemf), cutaway = true)
decimate_stl("output/rocket_engine_0p35_cutaway.stl"; target_faces = 180_000)
```

---

## Architecture

```text
src/GaSdf.jl                     ← Package entry point (~2–3 s warm load, pure CPU multithread)
├── src/pga.jl                   ← Projective Geometric Algebra R(3,0,1)
├── src/ga_sdf.jl                ← Vec3, Rotor, Motor, PortFrame, slerp_se3, SDF/TPMS primitives
├── src/sparse_grid.jl           ← Block-sparse 16³ SparseGrid: booleans, Eikonal redistance, morphology
├── src/lattice.jl               ← First-class Lattice (spheres + exact tapered beams + SE(3) transform)
├── src/voxelizer.jl             ← 2-pass narrow-band sparse CPU voxelizer
├── src/mesh_export.jl           ← Parallel block-sparse Marching Cubes → binary STL / ParaView VTU + QEM wrapper
├── src/dfm.jl                   ← LPBF overhang analyzer, orientation optimizer, build-volume check, VTU heatmap
├── src/physics/                 ← FluidProps, turbulent & curved-duct correlations, compressible flow, Bartz HTC
└── src/models/                  ← Standalone coupled models (Spec → size_* → build_* → verify_* → export_*)
    ├── compact_hx.jl
    ├── swirl_injector.jl
    ├── regen_nozzle.jl
    ├── rocket_engine.jl
    ├── centrifugal_pump.jl
    ├── propulsion_assembly.jl
    └── aerospike_engine.jl
```

---

## Scope, Disclaimers & Limitations

This is a **hobbyist sandbox and work-in-progress playground** built for curiosity and fun — **definitely not** flight-qualified aerospace hardware or a drop-in CAD replacement:

- **1D textbook correlations only**: Thermal, hydraulic, compressible-flow, and Euler turbomachinery sizing relies on simplified steady-state correlations (`Bartz`, `Gnielinski × Dean`, `Wiesner`, `Lamé`), with no coupled 3D CFD or thermo-mechanical FEA.
- **Simplified cryogen properties**: Liquid methane (`CH₄`) uses a constant-property incompressible proxy (`FLUIDS[:ln2]` at 111 K) rather than a real-gas supercritical equation of state (e.g. CoolProp / NIST REFPROP).
- **Toy manufacturing clearances**: Pump rotor-stator running clearances default to `1.0 mm` to keep voxel resolution fast (real CNC-finished cryogenic pumps run `~0.15–0.30 mm`); machining stock on mating flanges, bearings, dynamic shaft seals, fasteners, and instrumentation bosses are omitted or simplified.
- **Visualization vs. real fabrication**: The full `PropulsionAssembly` puts everything on one shared grid for fun and to test end-to-end PGA port routing; in the real world, the thrust chamber, impellers, volute casings, and commercial brushless motors are made separately and bolted together.
- **Rough edges**: APIs evolve freely as I experiment with new ideas. PRs, feedback, and pointers from people who actually build this stuff for a living are always welcome!

---

## License

Released under the [MIT License](LICENSE).
