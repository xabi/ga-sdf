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
| **Regeneratively-Cooled Rao Nozzle** | [`regen_nozzle.jl`](src/models/regen_nozzle.jl) | $C^1$ Rao bell, real-CH₄ station march (local Bartz + Gnielinski × Dean, `cryo_props`, 6 MPa supercritical), 53 tapered helical channels via PGA `radial_copies`, integral toroidal manifolds | `53/53` throat channels open + zero burn-through |
| **Monolithic 10 kN Methalox Engine** | [`rocket_engine.jl`](src/models/rocket_engine.jl) | Single-piece thrust chamber + swirl injector (53 regen channels feed straight into injector Fuel plenum through 53 subsonic `r = 0.90 mm` exit trim orifices), **LPBF self-supporting** (`0.3%` overhang) | End-to-end LOX & CH₄ + `53/53` channels & trim orifices + LPBF DFM + EOS M290 fit |
| **Electric Cryogenic Centrifugal Pump** | [`centrifugal_pump.jl`](src/models/centrifugal_pump.jl) | Euler turbomachinery + Wiesner slip + NPSH + estimated efficiency (`n_q`, size) + multi-stage sizing with `feasible`/`issues` + brushless drive; single-stage geometry in two parts: rotor (3-blade helical inducer + 7+7 filleted blades) & spiral volute casing | Suction → volute → discharge + **`0.0 mm³` rotor-stator clash** |
| **10 kN Methalox e-Pump Powerpack** | [`propulsion_assembly.jl`](src/models/propulsion_assembly.jl) | PGA `PortFrame` / `Motor` assembly of central engine + symmetric LOX & CH₄ e-pumps + finned motor cans + `SE(3)` LOX duct + **nozzle-hugging CH₄ downcomer** + `Lattice` truss | 8 end-to-end invariants (dual suction → chamber, `53/53` ch, `0` leaks, `0.0 mm³` dual rotor clash, 6-face non-clipping) |
| **Dual-Regen Toroidal Aerospike** | [`aerospike_engine.jl`](src/models/aerospike_engine.jl) | `20 bar` sans film Angelino Prandtl-Meyer truncated spike (`ε=10`, `Me=3.28`, `Isp_vac=332.8 s`, `Isp_SL=268.6 s` vs `281.9 s` at `30 bar`) + inscribed `C¹` throat arc (`R_f=4.0 mm`, exact `A_min = 100.0% A_t`, exact 2D normal offset, `t_hot=1.00 mm` on throat arc / `1.35 mm` elsewhere; fixes the `1 031–1 094 K` sharp-corner hotspot of `a65cdb2`) + blunt cooled sonic cowl lip (`z_bot=−5.5 mm`), **full-spike supercritical split-flow dual-regen cooling (`9 / 9 MPa`, `dp_regen_max = 3.5 MPa`)**: CH₄ **64 UP** `r=0.65→0.80` + **48 tapered DN** `r=0.55→0.65` (`2.27 MPa`) + **LOX 1-pass UP cowl** (LOX fed directly at the lip: 2 `±Y` ports → outer lip collector → 24 horizontal `-Z` teardrop tangential jets `r=0.95 mm` → swirled lip torus `v_min=12.7 m/s`, `t_min=1.55 mm` → 64 UP ch `r=0.70→1.25`, `2.79 MPa`; the former downcomers preheated the LOX and passed only `23 %` of its flow, now `119 %` in the coupled 3D map at `9 MPa` feed, `101 %` at `8.2 MPa`) + sonic exit trims (`64× O₂ r=1.03`, `+5 %` radius margin, `64× CH₄u r=0.65`, `6× CH₄d r=1.34 mm`) + 6 vented hollow core bays (`32.8 kg` CuCrZr) → 18 gas/gas coaxial elements. *Thermal bracket (`JH n=0.4`, sans film): passes `< 900 K` under Norris LPBF roughness in 1D (`820/699/749 K`), `~17`-station 2D ribs (`870/791/888 K`), throat ridge **`787–845 K`** (`787 K` 2D axisymmetric; `836 K` at `0.3 mm` / `845 K` at `0.4 mm` 3D voxel conduction; rest of spike `≤ 730 K`), and lip at `v_min` + `25%` unmeasured plume (`814–827 K` 2D / `823 K` coupled 3D; `898 K` and `102 %` LOX flow if hot gas also reaches the collector rim, `846 K` and `113 %` with a simulated 3 mm C/C tile), **but margin is not demonstrated** (`863–985 K` at `35–50%` plume, `~1 086 K` at half torus `h_c`) and **smooth-tube `JH` exceeds `900 K` everywhere (`1 132–1 440 K` 2D, `1 178 K` 3D / `1 200 K` 2D ridge, `1 198–1 353 K` lip)**; hot-wall `σ_th ≈ 131 MPa` at throat / `179–183 MPa` at cowl-lip enters CuCrZr LCF plastic regime (`σ_y` hot indicative, to be sourced; GRCop-42 / film kept as reserves)* | End-to-end CH₄ & LOX + `64/64` UP, `48/48` DN, `6/6` risers, `64/64` LOX ch, `24/24` tangential lip jets & all `64/64/6` trims + `18/18` elements open + zero bypass/cross-leak/pocket-leak + verified depowdering + unpinched throat (`100.0% A_t`) + inverted `-Z` LPBF `2.0%` overhang `> 45°` / `0.8%` `> 60°` (`244.3 × 258.9 × 304.2 mm`, fits SLM 280, Velo3D Sapphire, EOS M400) |

![10 kN Methalox Dual-Regenerative Toroidal Aerospike Engine](docs/images/aerospike_engine.png)

---

## Quickstart

### Requirements
- **Julia ≥ 1.11** (tested on Julia 1.13.4, multithreaded CPU)
- *(Optional)* [`uv`](https://docs.astral.sh/uv/) for QEM mesh decimation (`decimate_stl` via `scripts/decimate.py`) and live Cantera equilibrium queries (`cantera_combustion` via `scripts/combustion_tables.py`; precomputed CH₄/O₂ equilibrium tables in `src/physics/data/combustion_ch4_o2.csv` run 100% offline in pure Julia via `combustion_props`)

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

### Check the heat exchanger geometry

See the [5 kW gyroid study (in French)](docs/validation_hx.md) for what the
geometry checks establish and why the predicted duty and pressure losses
remain uncertain. The study includes the simulation results and commands.

Run `julia --project=. examples/measure_tpms_cell.jl` to compare the sizing
assumptions with measurements on a periodic Schwarz D or gyroid cell.

```julia
using GaSdf
s = size_compact_hx(CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2); verbose=false)
m = measure_tpms_cell(s; samples_per_axis=256)
@show s.porosity_fluid m.porosity_hot m.porosity_cold
@show s.a_surf_m2_m3 m.a_mid_m2_m3 m.a_hot_m2_m3 m.a_cold_m2_m3
```

Each fluid fraction uses the full cell volume as its denominator. Compare the
sizing area with the mid-surface. The hot and cold wetted faces are measured
separately in m²/m³. This geometric check excludes seals, manifolds and shell
and leaves the thermal and hydraulic predictions unchanged when used on its own.

### Resize the exchanger using geometric feedback

Run `julia -t auto --project=. examples/demo_compact_hx_feedback.jl` for the
iteration history of both 5 kW cases. To inspect one design in Julia, use

```julia
using GaSdf
spec = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2)
result = solve_compact_hx(spec; feedback=true, max_iterations=20, tolerance=0.01,
                          samples_per_axis=128, resolution=0.6)
@show result.status result.iterations
if result.converged
    @show result.sizing.Q_W result.sizing.core_vol_cm3 result.verification
end
```

The solver starts with `size_compact_hx` and rechecks the proposed core using
periodic cell measurements. It uses wetted areas for the hydraulic diameter
and convection, and the mid-surface for wall conduction. Subsequent searches
interpolate the measurements cached during this solve. Each selected pitch
is checked against direct samples before acceptance.

`result.history` records the proposal, measured cell, recalculated sizing and
maximum relative discrepancy at each step. The tolerance controls agreement
between predicted and recalculated properties. A zero residual can mean that
the search reused an already measured pitch. It gives no estimate of physical
accuracy. Duty, both pressure limits and geometric constraints still apply.

`:converged` requires a final voxel check of both fluid paths and their separation.
Inspect `result.verification` on `:topology_failed`. The statuses `:max_iterations`
and `:infeasible` return no final model. The latter is limited to the search grid.
Use `feedback=false` for a voxel-checked analytical baseline (`:analytical`).

### Size the core friction with the periodic LBM

The 1D friction law underestimates the gyroid core drop by ~3.6× at Re 35–105 and
~8–11× at the 5 kW operating points (Re 1 424 / 4 030). By default the sizer warns
about this (`audit_hx_friction`). To size with the LBM instead:

```julia
result = solve_compact_hx(spec; friction=:lbm)   # lbm_grid=32, lbm_warmup=16, lbm_periods=16
result.friction_correction.hot.k                 # f_LBM / f_1D at the sized operating point
```

Each checked cell is simulated on both labyrinths (`hx_lbm_friction`, TRT +
shear-improved Smagorinsky) at its own flow. The 1D core friction of each circuit is
multiplied by the measured ratio and the search is repeated until the design is
stable. Heat transfer defaults to the 1D Nusselt correlation. With a 5 kPa budget per
circuit, the 5 kW gyroid grows from 81.7 to 101.2 cm³ (R 17.3 → 20.1 mm) in four
iterations (~2.5 min on CPU); the periodic model predicts ~9.9 kPa for the correlation design.

### Resize for both heat transfer and pressure loss

```julia
spec = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2, Q_target_W=5000.0)
r = solve_compact_hx(spec; thermal=:periodic)
if r.converged
    @show r.sizing r.thermal_correction
    check = check_compact_hx_grid(r; n=40)
    @show check.status check.changes
else
    @show r.status
end
```

Run `julia -t 6 --project=. examples/demo_compact_hx_feedback.jl --periodic --refine`
for a shorter 20³ sizing run and a fixed-geometry 24³ check. Omit `--refine` to skip
the second grid. Expect several minutes of CPU time.

The periodic thermal mode enables LBM friction and solves TVD heat transport
on each circuit's own mean flow. The default uses molecular diffusion. To study
model sensitivity, pass `wall_model=:kader` or `Pr_t=0.85`. Wall conduction and
counterflow effectiveness still use the global model. The search interpolates
local corrections between sampled radii for each pitch and checks the chosen
geometry directly. A change of core length alone reuses the cell solution.

`:flow_unsettled` and `:heat_unconverged` stop the solve without an accepted
design. Inspect `r.history[end].lbm` for drift, flow error and thermal residuals.
`:converged` applies to the sizing grid only. The optional finer grid compares
duty and both pressure drops against the original values and constraints.
Its default 5% threshold is a sensitivity criterion. For the comparison with
published measurements, run `julia -t 3 --project=. validation/dutkowski_2025/periodic.jl`.

### Compare with a published water-to-water experiment

Run `julia --project=. validation/dutkowski_2025/benchmark.jl` to reproduce
the [Dutkowski et al. comparison](validation/dutkowski_2025/README.md).
The script holds the test geometry fixed and writes three CSVs and a chart to
`output/dutkowski_2025/`. The geometric area agrees closely with the published
CAD area, but large thermal and hydraulic discrepancies remain. The hydraulic
checks compare the core and port velocities with a circular reference area.

### Check periodic viscous flow on CPU

Run `julia -t auto --project=. validation/lbm/benchmark.jl` for the
[Hagen–Poiseuille check and periodic gyroid](validation/lbm/README.md).
The D3Q19 solver takes a prescribed pressure gradient and returns the flow
rate and velocity field. The script writes CSVs, an SVG and a ParaView
volume to `output/lbm/`. This low-flow case isolates one fluid passage.
It has no ports, thermal coupling or feedback into HX sizing.

Run `julia -t auto --project=. validation/lbm/reynolds.jl` to prescribe the four
cold-side flow rates from the experiment. The solver adjusts the pressure
gradient for each flow and compares the periodic core with the 1D model
at reference Reynolds numbers from 35.7 to 103.4. The CSVs and the fastest
flow field are in `output/lbm/reynolds/`.

Run `julia -t 6 --project=. validation/lbm/hx5kw.jl` for the two operating
points of the 5 kW gyroid (Re 1424 and 4030). Using TRT (`Λ = 3/16`,
`collision=:trt` default; `:regularized` kept as option) with the shear-improved
Smagorinsky sub-grid model (`sgs=:shear_improved` default, Lévêque et al. 2007),
which vanishes in steady laminar flow (classic `sgs=:smagorinsky` added +17.5 %
pressure drop on a laminar gyroid at Re 105), core pressure drops reach ~7.1 kPa
cold and ~9.2 kPa hot at `40³`, still changing by 4–6 % between `32³` and `40³`. `periodic_heat` uses a 2nd-order van Leer TVD scheme by default
(`scheme=:tvd`, optional `Pr_t` turbulent diffusivity via `nu_sgs_m2_s`), cutting
thermal grid sensitivity in half while highlighting the thin thermal boundary
layer (`δ_T < Δx/2`). These exploratory results are kept separate from sizing.

### Estimate friction in a periodic gyroid

`gyroid_lbm_friction(Re, wall_ratio)` returns a Darcy factor for the core alone.
The [calibration and held-out comparisons](validation/lbm/friction.md) cover
Re 35–105 and nominal wall thicknesses from 2.5% to 15% of the pitch.
Both the geometry fit and the optional `model=:scaled` estimate are based on
LBM simulations. HX sizing retains its existing law.

Run `julia --project=. validation/lbm/friction.jl` to refit from the archived
samples. Add `--simulate` after the script name to regenerate all 24 cases.

### External CFD validation with OpenFOAM (`v2406`)

Reproducible Docker scripts (`opencfd/openfoam-run:2406`) live in [`validation/openfoam/`](validation/openfoam/README.md) (all heavy meshes and fields stay in gitignored `output/openfoam/`):

- **Supersonic 2D axisymmetric aerospike (`rhoCentralFoam`, `k-ω SST`)**: `./validation/openfoam/aerospike/run.sh` builds a 10-block `polyLine` wedge directly from `size_aerospike_engine` — caught and validated the Angelino-tilted cowl fix (`1.12 → 3.16 kg/s`, `3 120 → 8 850 N`, `Isp = 286.1 s`, altitude compensation at sea level with positive base thrust).
- **5 kW periodic gyroid (`snappyHexMesh` + `simpleFoam`)**: `python3 validation/openfoam/gyroid/run.py` builds a body-fitted 4-prism-layer mesh from `GaSdf` — agrees within `1–3%` with the internal TRT LBM at laminar `Re = 105` (`4.63–4.77` vs `4.79–4.95 Pa`) and confirms `4–6×` higher turbulent core pressure drop (`3.6–5.9 kPa`) than the 1D correlation (`0.87–0.89 kPa`).

### Minimal Julia Example

```julia
using GaSdf

# 1. Physics-driven sizing (10 kN Methalox, Pc = 30 bar, O/F = 3.2, LPBF self-supporting)
spec   = RocketEngineSpec(thrust_N = 10_000.0, p_c_Pa = 3.0e6, OF_ratio = 3.2)
sizing = size_rocket_engine(spec)

# 2. Build monolithic 3D SparseGrid (~3.5 s on 12 CPU threads, ~166 MB sparse vs ~880 MB dense)
model  = build_rocket_engine(sizing; resolution = 0.35f0)

# 3. 3D topological flood-fill verification (zero cross-leak, 53/53 channels open)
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
├── src/design_loop.jl           ← Generic mixed continuous/categorical parametric design loop (`run_design_loop`, `compare_control`)
├── src/physics/                 ← FluidProps, turbulent & curved-duct correlations, compressible flow, Bartz HTC
└── src/models/                  ← Standalone coupled models (Spec → size_* → build_* → verify_* → export_*)
    ├── compact_hx.jl
    ├── tpms_cell.jl
    ├── compact_hx_feedback.jl
    ├── swirl_injector.jl
    ├── regen_nozzle.jl
    ├── rocket_engine.jl
    ├── centrifugal_pump.jl
    ├── propulsion_assembly.jl
    ├── aerospike_engine.jl
    └── aerospike_design_loop.jl
```

---

## Scope, Disclaimers & Limitations

This is a **hobbyist sandbox and work-in-progress playground** built for curiosity and fun — **definitely not** flight-qualified aerospace hardware or a drop-in CAD replacement:

- **Model scope**: Thermal, hydraulic, compressible-flow, and Euler turbomachinery sizing relies on simplified steady-state correlations (`Bartz`, `Gnielinski × Dean`, `Wiesner`, `Lamé`), with no whole-device CFD or thermo-mechanical FEA. The compact exchanger can use periodic 3D flow and convection for its core.
- **Cryogen properties**: the aerospike cooling march uses real CH₄ / O₂ properties (`cryo_props`, CoolProp tables in `src/physics/data/`) with supercritical full-spike split-flow CH₄ + 1-pass helical LOX loops (`9 / 9 MPa`, `862 / 865 K` CH₄ UP/DN, `814 K` LOX, limit `900 K`; coolant acceleration and meridional wall conduction included; 1D bulk-property Gnielinski without supercritical near-wall deterioration or 2D fin conduction). The aerospike's 18 gas/gas shear-coaxial elements are sized on the hot propellants leaving the jackets (O₂ `181 K`, CH₄ `429 K` after throttling; `ΔP = 600 / 450 kPa`, assumed discharge coefficients); the `3.88 / 4.14 MPa` of excess pressure must be throttled first, which the geometry does not model yet. `regen_nozzle` and `rocket_engine` march the same real CH₄ properties from a 6 MPa inlet (`115→376 K`, `ΔP = 656 kPa`, `T_wall = 882 K` for a 900 K limit). At the former implied ~4.25 MPa supply, the methane boils in the jacket. About 1.9 MPa of excess jacket outlet pressure must be throttled before the injector (`dp_fuel_trim_Pa`); that restriction is not modelled in the geometry.
- **Toy manufacturing clearances**: Pump rotor-stator running clearances default to `1.0 mm` to keep voxel resolution fast (real CNC-finished cryogenic pumps run `~0.15–0.30 mm`); machining stock on mating flanges, bearings, dynamic shaft seals, fasteners, and instrumentation bosses are omitted or simplified.
- **Visualization vs. real fabrication**: The full `PropulsionAssembly` puts everything on one shared grid for fun and to test end-to-end PGA port routing; in the real world, the thrust chamber, impellers, volute casings, and commercial brushless motors are made separately and bolted together.
- **Rough edges**: APIs evolve freely as I experiment with new ideas. PRs, feedback, and pointers from people who actually build this stuff for a living are always welcome!

---

## License

Released under the [MIT License](LICENSE).
