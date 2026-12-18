# Index du codebase ga-sdf

*Référence rapide — à consulter avant d'implémenter une fonctionnalité.*

---

## Architecture globale (`src/GaSdf.jl`)

Noyau léger 100 % CPU multithread (~2–3 s au chargement, sans dépendances lourdes) séparé en deux couches façon LEAP 71 (PicoGK / Noyron) :
1. **Noyau géométrique + physique** : `pga.jl`, `ga_sdf.jl`, `sparse_grid.jl`, `lattice.jl`, `voxelizer.jl`, `mesh_export.jl`, `physics/`.
2. **Modèles d’ingénierie couplés** (`src/models/`) : `Spec → size_* → build_* → verify_* → export_*`.

---

## src/pga.jl & src/ga_sdf.jl — GA / PGA + primitives SDF

### Types
- `Vec3 = SVector{3, Float32}` — vecteur 3D (mm)
- `Bivec3(xy, xz, yz)`, `Rotor(s, xy, xz, yz)`, `Motor(origin, ez, [up])`, `LocalFrame(origin, ez, [up])`
- `PGAMotor`, `PGAMultivector`, `PGAPlane`, `PGALine`, `PGAPoint`, `PGAIdealLine`

### Rotors / Motors / PGA
- `make_rotor(B, θ)`, `make_rotor_from_axis(v, θ)`, `rotor_reverse`, `apply_rotor`
- `motor_reverse`, `apply_motor`, `motor_to_local`, `slerp`, `slerp_se3`, `in_frame`
- `pga(M)`, `motor(M)`, `motor_log`, `motor_exp`, `screw_bivector`, `motor_from_screw`
- `pga_zaxis(cx, cy)`, `pga_xaxis(cy, cz)`, `pga_yaxis(cx, cz)`
- `radial_copies(p, n, Π_a, Π_b)` — point original + `n` copies réparties sur $2\pi/(n+1)$
- `screw_copies(p, n, Π_a, Π_b, dθ, dz)` — réplication hélicoïdale PGA
- `screw_motors`, `radial_motors`, `helix_wall_motors`, `helix_uturn_motors`
- `rotational_symmetry_centers`, `geodesic_centers`, `midpoint`

### Primitives SDF (négatif = intérieur matière)
- `sdf_sphere`, `sdf_box`, `sdf_cylinder`, `sdf_torus`, `sdf_capsule`, `sdf_plane`
- `sdf_cone_iq`, `sdf_bicone`, `sdf_lens`, `sdf_pipe_segment`, `sdf_superellipsoid`, `sdf_revolve`
- `sdf_capsule_mod`, `sdf_pipe`, `sdf_sweep`, `sdf_helix`, `sdf_thread`, `sdf_knurl`
- `mod_constant`, `mod_linear`, `mod_smooth`, `mod_wave`, `bspline_pts`, `frame_at`
- Booléens analytiques : `sdf_union`, `sdf_intersect`, `sdf_subtract`, `sdf_smooth_union`, `place`, `compose`
- TPMS & lattices analytiques : `sdf_gyroid`, `sdf_schwartz_p`, `sdf_schwartz_d`, `sdf_lidinoid`, `sdf_radial_gyroid`, `sdf_octet_truss`, `sdf_voronoi`, `sdf_adaptive_lattice`
- Profils 2D : `profile_circle`, `profile_ellipse`, `profile_rect`, `profile_rounded_rect`, `profile_polygon`, `profile_superformula`, `profile_figure8`

---

## src/sparse_grid.jl — Noyau `SparseGrid` (façon PicoGK)

- **Structure & mémoire** : `SparseGrid` (blocs `16³` + `bg_blocks` par bloc), `empty_like`, `copy`, `voxel_size`, `sparse_compact!`, `densify`, `sparsify`, `active_blocks`, `n_active`, `occupancy`, `memory_bytes`
- **Booléens sparse** : `sparse_union!`/`sparse_union` (`sparse_min!`), `sparse_intersect!`/`sparse_intersect`, `sparse_subtract!`/`sparse_subtract`, `sparse_smooth_union!`/`sparse_smooth_union`, `sparse_negate!`/`sparse_negate`, `sparse_erase_where_negative!`
- **Morphologie & re-distanciation** : `sparse_redistance!` (Fast Sweeping Godunov Eikonal 3D narrow-band), `sparse_offset`, `sparse_double_offset`, `sparse_fillet`, `sparse_round`, `sparse_smooth`, `sparse_shell` (`:inward` / `:outward` / `:symmetric`)
- **Requêtes** : `sparse_sample` (trilinéaire), `sparse_normal` (gradient centré), `sparse_volume_mm3`, `sparse_bbox`

---

## src/lattice.jl — Primitif `Lattice` (façon PicoGK)

- `Lattice()`, `add_sphere!(lat, center, r)`, `add_beam!(lat, p0, p1, r0, r1; round_caps)`, `add_polyline!(lat, pts, r0, r1; round_caps)`
- `lattice_bbox(lat; pad)`, `rasterize_lattice!(grid, lat)`, `voxelize_lattice(lat, ...)`

---

## src/voxelizer.jl & src/mesh_export.jl — Voxelisation & Export

- `make_grid(bmin, bmax, resolution; bg_value)` — grille partagée pour aligner tous les booléens
- `voxelize(sdf, bmin, bmax, resolution; sparse=true)` → `(grid, xs, ys, zs)`
- `voxelize_on(sdf, ref::SparseGrid)` → `SparseGrid` aligné sur `ref`
- `carve_sdf!`, `paint_sdf!`, `carve_channels!`, `carve_path!`, `paint_path!`
- `extract_mesh(grid; iso=0f0)` → `(verts, tris)` (Marching Cubes sparse par blocs avec halo)
- `export_mesh(grid, path_base; formats=(:vtk,))`, `export_stl(grid, filename)` (STL binaire rapide), `export_vtk(grid, filename)` (`.vtu` ParaView)
- `decimate_stl(input_path; output, target_faces, ratio, agg)` — décimation QEM C++ via `uv run scripts/decimate.py` (`fast-simplification`, soudure de sommets + Quadric Edge Collapse)

---

## src/physics/ — Physique fluide, thermique et propulsion (unités SI)

- `constants.jl` : `R_univ`, `g0`, `σ_SB`
- `fluid_properties.jl` : `FluidProps`, `FLUIDS`, `fluid(:water_20C | :water_80C | :air_20C | :lox | :rp1 | :lh2 | :ln2 | ...)`
- `turbulent_flow.jl` : `pipe_velocity`, `nozzle_radius`, `reynolds`, `blasius_friction`, `colebrook_friction`, `darcy_pressure_drop`, `dittus_boelter`, `gnielinski`, `pipe_sizing`, `channel_diameter_from_dp`
- `curved_duct.jl` : `curvature_ratio`, `dean_number`, `coil_nusselt_factor`, `coil_friction_factor`, `coil_heat_transfer`, `coil_length_from_constraints`
- `compressible_flow.jl` : `prandtl_meyer`, `mach_from_pm`, `area_mach_ratio`, `mach_from_area_ratio`, `thrust_coefficient`, `specific_impulse`, `vandenkerckhove`, `nozzle_size`, `bartz_htc`

---

## src/models/ — Modèles d’ingénierie couplés

### `compact_hx.jl` — Échangeur de chaleur compact TPMS (`Schwartz-D` / `Gyroid`)
- `CompactHXSpec`, `size_compact_hx`, `build_compact_hx`, `verify_hx_separation`, `export_compact_hx`
- Étanchéité chaud/froid par champ level-set biaisé continu + coque `sparse_offset`/`sparse_subtract` + berceau `Lattice` + flood-fill zéro fuite.

### `swirl_injector.jl` — Tête d’injecteur fusée bi-ergol à tourbillon coaxial
- `SwirlInjectorSpec`, `size_swirl_injector`, `build_swirl_injector`, `verify_injector_integrity`, `export_swirl_injector`
- Double plénum LOX/Fuel, couronnes PGA `radial_copies`, 3 fentes tangentielles tournées par `make_rotor`/`apply_rotor`, treillis interne `Lattice` + flood-fill zéro fuite interne.

### `regen_nozzle.jl` — Tuyère fusée Rao à refroidissement régénératif
- `RegenNozzleSpec`, `size_regen_nozzle`, `build_regen_nozzle`, `verify_nozzle_cooling`, `export_regen_nozzle`
- Contour Rao $C^1$, Bartz + Gnielinski × Dean, $N$ canaux hélicoïdaux à rayon variable répliqués par PGA `radial_copies` et rastérisés en `Lattice`, 2 tores collecteurs + flood-fill 100 % canaux ouverts et zéro percement.

### `rocket_engine.jl` — Moteur-fusée Methalox monolithique complet (Tuyère + Injecteur)
- `RocketEngineSpec`, `size_rocket_engine`, `build_rocket_engine`, `verify_rocket_engine`, `export_rocket_engine`
- Assemblage monolithique imprimable : transfert régénératif interne direct des 28 canaux hélicoïdaux dans le plénum Fuel de l’injecteur coaxial à swirl + dôme LOX à treillis `Lattice` + bride de fixation banc d’essai (12 boulons PGA) + flood-fill bout-en-bout zéro fuite.

### `centrifugal_pump.jl` — Pompe centrifuge cryogénique à entraînement électrique (*e-pump*)
- `CentrifugalPumpSpec`, `size_centrifugal_pump`, `build_centrifugal_pump`, `verify_centrifugal_pump`, `export_centrifugal_pump`
- Dimensionnement Euler + glissement Wiesner + NPSH + puissance/couple moteur électrique brushless (32 000 tr/min, 13 kW arbre).
- 2 pièces distinctes sur `SparseGrid` : rotor (inducteur hélicoïdal 3 pales + 7+7 aubes courbées PGA + arbre à méplat moteur) et carter (volute spirale `Lattice` à section croissante + `sparse_offset` + diffuseur tangentiel + bride moteur arrière 6 boulons PGA) + vérif 3D **0,0 mm³ collision rotor/stator**.

---

## Conventions globales

- `Float32` pour les SDF / grilles voxels (coordonnées en mm), `Float64` en SI pour la physique
- SDF : **négatif = intérieur matière**, positif = extérieur
- Tests : `julia -t auto --project=. -e 'using Pkg; Pkg.test()'`
