# Index du codebase ga-sdf

*Référence rapide — à consulter avant d'implémenter une fonctionnalité.*

---

## Architecture globale (`src/GaSdf.jl`)

Noyau léger 100 % CPU multithread (~2–3 s au chargement, sans dépendances lourdes) séparé en deux couches façon LEAP 71 (PicoGK / Noyron) :
1. **Noyau géométrique + physique** : `pga.jl`, `ga_sdf.jl`, `sparse_grid.jl`, `sparse_fields.jl`, `lattice.jl`, `voxelizer.jl`, `mesh_export.jl`, `physics/`.
2. **Modèles d’ingénierie couplés** (`src/models/`) : `Spec → size_* → build_* → verify_* → export_*`.

---

## src/pga.jl & src/ga_sdf.jl — GA / PGA + primitives SDF

### Types
- `Vec3 = SVector{3, Float32}` — vecteur 3D (mm)
- `Bivec3(xy, xz, yz)`, `Rotor(s, xy, xz, yz)`, `Motor(origin, ez, [up])`, `LocalFrame(origin, ez, [up])`
- `PGAMotor`, `PGAMultivector`, `PGAPlane`, `PGALine`, `PGAPoint`, `PGAIdealLine`

### Rotors / Motors / PGA
- `make_rotor(B, θ)`, `make_rotor_from_axis(v, θ)`, `rotor_reverse`, `apply_rotor`, `rotor_from_basis`
- `motor_rotor`, `motor_origin`, `motor_reverse`, `apply_motor`, `motor_to_local`, `motor_from_frame`, `motor_xaxis`, `motor_yaxis`, `motor_zaxis`, `motor_align`
- `PortFrame(motor, r_bore_mm, r_flange_mm, name)`, `transform_port(pf, M)` — protocole d’interfaces mécaniques/fluides PGA
- `slerp`, `slerp_se3`, `in_frame`, `pga(M)`, `motor(M)`, `motor_log`, `motor_exp`, `screw_bivector`, `motor_from_screw`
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
- **Requêtes** : `sparse_sample` (trilinéaire, raccourci mono-bloc), `sparse_normal` (gradient centré), `sparse_closest_point(g, p; iso, tol, max_iters)` (branch-and-bound sur blocs candidats + projection tangentielle monotone via gradient trilinéaire exact → `(found, point, distance, signed_distance, normal)` ; reconstruit la liste des blocs candidats à chaque appel), `sparse_raycast(g, origin, dir; iso, t_min, t_max, step, tol)` (saut exact de blocs uniformes + marche sous-voxel + bissection → `(hit, t, point, normal)` ; détecte toute corde `≥ step`, réduire `step` pour les effleurements plus courts), `sparse_volume_mm3`, `sparse_surface_area_mm2(g; iso)` (Marching Cubes sparse par blocs en `O(threads × B³)` RAM), `sparse_bbox`

## src/sparse_fields.jl — Champs physiques sur la grille voxel

- `ScalarField(g; bg_value=0.0)` et `VectorField(g; bg_value=(0,0,0))` partagent les axes en mm de `g::SparseGrid`, ses dimensions et sa taille de bloc. Garder les axes fixes. Les blocs de valeurs (`Float64` ou `SVector{3,Float64}`) sont indépendants du signe et de la bande active du SDF. Écriture par `f[i,j,k]` ou `f[I]` avec `I::CartesianIndex{3}`. Une lecture ne crée aucun bloc.
- `sparse_sample(f, p::Vec3)` interpole les huit valeurs, fond compris. `field_gradient(T, p)` donne le gradient analytique de cette interpolation en unités du champ par mm. Hors des axes, la valeur est le fond et le gradient est nul.
- `field_stats(f; mask)` ou `field_stats(f, g; region=:solid, mask=nothing)` donne `count, sum, mean, minimum, maximum`, composante par composante. Le fond compte dans les statistiques. La sélection vide donne une somme nulle et `missing` pour la moyenne et les extrêmes. Le masque booléen se combine avec `:all`, `:solid` (SDF < 0) ou `:fluid` (SDF ≥ 0, extérieur inclus). Utiliser un masque pour isoler un circuit.
- `export_vtk(g, "surface.vtu"; fields=(temperature=T, vitesse=u), iso=0f0)` projette les champs sur les sommets de l’isosurface. Prévoir des valeurs de part et d’autre de l’interface pour éviter de mélanger un fond arbitraire avec les mesures.

---

## src/lattice.jl — Primitif `Lattice` (façon PicoGK)

- `Lattice()`, `add_sphere!(lat, center, r)`, `add_beam!(lat, p0, p1, r0, r1; round_caps)`, `add_polyline!(lat, pts, r0, r1; round_caps)`
- `lattice_bbox(lat; pad)`, `transform_lattice(lat, M)`, `rasterize_lattice!(grid, lat)`, `voxelize_lattice(lat, ...)`

---

## src/voxelizer.jl & src/mesh_export.jl — Voxelisation & Export

- `make_grid(bmin, bmax, resolution; bg_value)` — grille partagée pour aligner tous les booléens
- `voxelize(sdf, bmin, bmax, resolution; sparse=true)` → `(grid, xs, ys, zs)`
- `voxelize_on(sdf, ref::SparseGrid)` → `SparseGrid` aligné sur `ref`
- `carve_sdf!`, `paint_sdf!`, `carve_channels!`, `carve_path!`, `paint_path!`
- `extract_mesh(grid; iso=0f0)` → `(verts, tris)` (Marching Cubes sparse par blocs avec halo)
- `weld_mesh(verts, tris; tol=1f-4)` → `(verts_w, tris_w)` — déduplication spatiale des sommets partagés et suppression des triangles dégénérés (maillage manifold indexé étanche)
- `export_mesh(grid, path_base; formats=(:vtk,))`, `export_stl(grid, filename)` (STL binaire rapide), `export_3mf(grid | (verts,tris) | bodies, filename; name, color, title, unit="millimeter", weld=true)` (export **`.3mf` natif** 3MF Core Spec v1.2.3, ZIP/DEFLATE via `Zlib_jll`, unités `mm`, multi-corps nommés + matériaux `#RRGGBB`, ~5–6× plus léger que STL), `export_vtk(grid, filename)` (`.vtu` ParaView)
- `decimate_stl(input_path; output, target_faces, ratio, agg)` — décimation QEM C++ via `uv run scripts/decimate.py` (`fast-simplification`, soudure de sommets + Quadric Edge Collapse)

### [Maillage volumique pour CalculiX](../validation/calculix/README.md)

- `voxel_mesh(g::SparseGrid)` crée un `VoxelMesh` avec un hexaèdre C3D8 par échantillon négatif. Les positions `nodes_mm` sont en mm. Pour chaque élément `e`, `elements[e]` donne les huit indices de nœuds, `voxels[e]` les indices de grille et `component[e]` le numéro de composante connexe par faces.
- [`tetra_mesh(g; size_mm, min_wall_mm, project=true)`](../validation/calculix/SDF.md) remaille une enveloppe fermée avec Gmsh puis construit un `TetraMesh` C3D10. `project_tetra_mesh(mesh, g)` courbe un maillage droit en contrôlant les jacobiens. Le champ `boundary` donne les couples (élément, face) et `volumes_mm3` les volumes. Les exports CalculiX, pression et VTU acceptent ces tétraèdres.
- `export_calculix(mesh, chemin_ou_io)` écrit les ensembles `NALL` et `SOLID`. `export_vtk(mesh, "volume.vtu")` conserve les hexaèdres et les identifiants d’éléments et de composantes. Voir [la démo du tube](../examples/demo_voxel_mesh.jl).
- `export_calculix_pressure(mesh, io, pression_MPa)` écrit un bloc `*DLOAD` dans une étape. La fonction reçoit chaque face exposée et renvoie la pression ou zéro. Bilan en mm² et N. [Référence de Lamé](../validation/calculix/lame.jl) sur quatre pas de grille, avec erreurs séparées au cœur de la paroi et près de l’alésage.
- [Transfert thermique 3D](../validation/calculix/THERMAL.md) — `T = nodal_temperatures(mesh, g, result)` transfère les températures de `solve_solid_conduction` aux nœuds C3D8 ou C3D10 en K. `export_calculix_temperature(mesh, io, T)` écrit la carte `*TEMPERATURE` et `export_vtk(mesh, "volume.vtu"; temperature_K=T)` ajoute le champ nodal `T_K`.
- [Résultats mécaniques](../validation/calculix/RESULTS.md) — `export_calculix_output(io)` demande U et S. `r = read_calculix(mesh, fichier_dat)` lit un incrément statique et calcule `von_mises` aux points d’intégration. `export_vtk(r, "resultat.vtu"; temperature_K=T)` conserve les déplacements nodaux et les contraintes équivalentes par élément. `calculix_fields(g, r)` donne les champs sur la grille et le nombre de centres non couverts.
- [Analyse modale](../validation/calculix/MODES.md) — `m = solve_calculix_modes(mesh; E_MPa, nu, density_kg_m3, fixed, n_modes)` calcule fréquences, déformées normalisées et masses effectives. `calculix_fields(g, m; mode=1)` projette un mode sur la grille. `export_vtk(m, "modes.vtu")` écrit tous les modes pour ParaView.
- [Plasticité cyclique](../validation/calculix/CYCLES.md) — `solve_calculix_cycles(mesh; temperatures_K, pressure_MPa, plastic_curve, …)` conserve l’historique des rampes thermomécaniques. Chaque `CalculixPlasticStep` contient `mechanics` et `peeq[point, élément]`. `calculix_fields(g, step)` et `export_vtk(step, chemin)` donnent le cumul maximal par élément.
- [Renforcement guidé par les contraintes](../validation/calculix/FEEDBACK.md) — `reinforce_calculix(g, solve; zone, check_geometry, max_added_mm3, target_ratio, confirm=true)` modifie le SDF, remaille en C3D8 et utilise `run_design_loop` pour comparer les pics de von Mises. `solve_calculix_pressure` résout un cas statique avec contrôle des charges.
- [Tranche de paroi au col](../validation/calculix/THROAT.md) — `validation/calculix/throat_slice.jl` maille un demi-pas (demi-canal CH₄, demi-nervure) en C3D10 à arc exact et calcule la contrainte thermoélastique, section libre de se dilater ou bloquée à froid. `ThroatSlice.report(; z_mm, n, nr, ridge_K)`.
- [Bridage au col](../validation/calculix/THROAT_RESTRAINT.md) — `validation/calculix/throat_restraint.jl` : conduction sur un quart de pointe, modèle C3D8I à blocs homogénéisés (`blocks`, `block_mesh`, `strains`), puis déformation imposée à la tranche (`wall_thermal`, `wall_strain`, `apply`).
- [Cycles à chaud](../validation/calculix/HOT_CYCLES.md) — `material_temperatures_K` permet de tabuler `E_MPa(T)`, `alpha_per_K(T)` et `plastic_curve(T)` dans `solve_calculix_cycles`. Les options `equal_displacements`, `prescribed_mm` et `mechanical_strain` servent aux tranches du col et de la lèvre dans `validation/calculix/hot_cycles.jl`.
- [Cycles sous bridage du cœur](../validation/calculix/RESTRAINED_CYCLES.md) — `validation/calculix/restrained_cycles.jl` relit directement `throat_restraint.csv`, projette les déformations mécaniques du cœur sur les deux normales de la tranche (`RestrainedCycles.loading`) et résout les cycles plastiques à chaud (`HotCycles.PlaneStrains`, CuCrZr moyen/bas + sensibilité méridienne).
- [Éprouvette cyclique CuCrZr](../validation/calculix/COPPER_COUPON.md) — comparaison avec Armstrong–Frederick et diagnostic du rappel cinématique dans CCX 2.23.
- [UMAT élastique témoin](../validation/calculix/umat/README.md) pour CCX 2.23, construction Nix et tests de reprise.
- [Loi cyclique du CuCrZr](../validation/calculix/copper_af/README.md) (Armstrong-Frederick et écrouissage isotrope, PH et AS, 20 à 550 °C) en UMAT pour CCX 2.23, validée sur éprouvettes.
- [Col avec les lois cycliques PH et AS](../validation/calculix/COPPER_THROAT.md) — `validation/calculix/copper_throat.jl` convertit un deck GaSdf pour l’UMAT cuivre et sépare dérive (rochet) et aller-retour (plasticité alternée).
- [Forme des canaux du col déduite de la carte](../validation/calculix/THROAT_LOOP.md) — `solve_throat_cooling(spec; T_target_K, limits=ThroatLimits())` (`src/models/aerospike_throat_loop.jl`) règle paroi, rayon et nervure des canaux CH₄ hauts à partir de `throat_sector_map(a; dx_mm)`, carte 3D locale du col en 4 s. Résultat dans `AerospikeSpec(spike_profile=(; z_mm, t_hot_mm, r_ch_mm, helix_deg))`. Tracé prêt à l’emploi : `AerospikeSpec(spike_profile=:wall_1mm)` (paroi 1,0 mm, non adopté par défaut). `ThroatLoop` calcule les cycles cuivre d’un tracé.
- [Pièce d’essai d’impression du col](../validation/throat_coupon/README.md) — `throat_coupon(a; dx_mm, z_mm, sector_deg, marks)` découpe un secteur du vrai col (peau et canaux CH₄ hauts du moteur), `verify_throat_coupon(c)` contrôle canaux, sorties et percements, mesure paroi, canal, nervure et pente sur les voxels et liste les bouches des canaux, `throat_coupon_section(c)` donne les cotes visibles sur la coupe sciée, `export_throat_coupon(["nom" => c, …], dossier)` écrit STL et 3MF dans le sens d’impression (`src/models/aerospike_throat_coupon.jl`, démo `examples/demo_aerospike_throat_coupon.jl`).
- [Comparaison Gmsh et CalculiX sur le quart de tube](../validation/calculix/GMSH.md) — `validation/calculix/compare_meshes.jl` compare C3D8, C3D4, C3D10 courbes et C3D10 à faces planes. Le lecteur MSH 2.2 traite les deux groupes physiques de `quarter.geo`.

---

## src/dfm.jl — Vérification DFM Impression 3D Métal (LPBF / SLM)

- `LPBF_MACHINES` (`:eos_m290`, `:eos_m400`, `:slm_280`, `:slm_500`, `:velo3d_sapphire`), `OverhangReport`, `read_binary_stl(filename)`
- `analyze_overhang(grid | (verts, tris) | stl_path; build_dir, max_overhang_deg=45, severe_overhang_deg=60, plate_tol_mm, max_pct)` — surface et `%` de porte-à-faux non supporté (exclusion du plateau) + localisation `worst_z_mm`
- `find_best_build_orientation(target; candidates)` — teste 14 orientations (6 cardinales + 8 inclinées à `45°`) et classe selon la pénalité de support LPBF
- `check_build_volume(bbox | report | grid; machine=:eos_m290)` — compatibilité plateau (avec rotation `90°` XY) et marges en mm
- `export_overhang_vtk(target, filename; ...)` — export `.vtu` ParaView avec champs scalaires par triangle (`overhang_deg`, `overhang_class`)

---

## src/physics/ — Physique fluide, thermique et propulsion (unités SI)

- `constants.jl` : `R_univ`, `g0`, `σ_SB`
- `fluid_properties.jl` : `FluidProps`, `FLUIDS`, `fluid(:water_20C | :water_80C | :air_20C | :lox | :rp1 | :lh2 | :ln2 | :lch4 | ...)` (`:lch4` : CH₄ liquide à propriétés constantes pour les pompes et orifices d’entrée)
- `cryo_props.jl` : propriétés réelles du CH₄ et de l’O₂ entre 1 et 12 MPa jusqu’à `1 200 K` (`cryo_props(:ch4|:o2, p, T)`, `cryo_saturation`, `cryo_temperature` (h → T, `vapour=true` pour la vapeur sous-critique), `cryo_critical`, `cryo_pseudocritical_T`, `jackson_hall_factor` (`:fixed_n`, `:jackson2002`, `:cook` avec drapeaux explicites `clamped` et `extrapolated_eos`), `cryo_orifice_flow` : débit surfacique d’un orifice en gaz réel avec blocage sonique, `_trim_orifice` : dimensionnement d’un orifice d’étranglement en sortie de canal), tables CoolProp `src/physics/data/cryo_*.csv` générées par `scripts/cryo_tables.py` (CH₄ `> 625 K` extrapolé hors plage Setzmann & Wagner)
- `copper_alloys.jl` : `copper_alloy(:cucrzr|:grcop42)` donne `E_MPa(T)`, `alpha_mean(T)`, `yield_MPa(T)`, `yield_min_MPa(T)` et `nu`, T en K. [Sources et limites](materials_hot_copper.md).
- `combustion.jl` : équilibre chimique CH₄/O₂ réel (Cantera `3.2.0` `gri30_highT.yaml`, 53 espèces NASA-9 toutes valides jusqu’à `6 000 K`, cohérence interne `--check` contre `nasa_gas.yaml` `≤ 0,01 K` + enthalpies d’entrée CoolProp `8.2.0`, table `src/physics/data/combustion_ch4_o2.csv` avec `include_dependency` générée par `scripts/combustion_tables.py`) — `combustion_props(:methalox|:ch4_o2, p_c_Pa, OF_ratio; inlet=:cryo_liquid|:bell_regen|:dual_regen)` (interpolation bilinéaire en `(log(p_c), O/F)`, `DomainError` hors `[10..100 bar] × [2,0..4,5]`), `combustion_spec_kwargs(props; gamma_mode=:eq|:frozen, transport_mode=:cantera|:bartz_empirical)` (renvoie `(; T_c_K, M_mol, γ_gas, mu_g, cp_g, Pr_g)` ; `:cryo_liquid` pour `c*`/`Isp` conservés, `:dual_regen`/`:bell_regen` pour l’enthalpie d’arrêt du cœur au col côté paroi ; `:bartz_empirical` vs `:cantera` compare deux conventions `Pr`/`μ` de Bartz sans constituer un encadrement garanti), pont optionnel `cantera_combustion(...)` via `uv run` (`Isp_vac_eq_s`, `Isp_amb_eq_s`, `Isp_sl_adapted_eq_s`). Audit 1D/2D non destructif : `examples/audit_cantera_engines.jl` (`--live`).
- `wall_conduction_2d.jl` : solveurs volumes finis 2D pur Julia (PCG Jacobi, projection normale de Cauchy `Δs = Δf·|e_f·n|` sans biais escalier, bilan `< 10⁻¹²`) — `solve_channel_wall_2d` (coupe transversale nervure + canal circulaire), `solve_cowl_lip_2d` (conduction 2D axisymétrique `(r, z)` sur la lèvre sonique du carénage et son tore *teardrop*), `audit_aerospike_thermal_2d` et `audit_rocket_thermal_2d` (audits diagnostiques complets, fourchette lisse / rugueux Norris)
- `solid_conduction_3d.jl` : conduction 3D stationnaire sur les vrais voxels solides d’un `SparseGrid` — `solve_solid_conduction(g, laws, law_at; k_W_mK, region, ranges, start)` avec lois de paroi `WallLaw(h, T_fluide)` (constantes ou fonctions de la température de paroi) et `law_at(p, I)` qui désigne la loi de chaque voxel ouvert (`0` = adiabatique). Aire de paroi pondérée par `|n·e|` (gradient pris sur l’arête traversée : moins de `2 %` d’écart sur un canal `r ≥ 0,55 mm` à `0,40 mm`), CG Jacobi multithread, résidu et bilan contrôlés dans chaque composante connexe ; une pièce sans paroi convective reste à `NaN` et est comptée dans `n_unanchored`. Rend un `ScalarField` (`NaN` hors du métal calculé) et la liste `walls`. `WallTemperature(result)` donne la température exacte aux sommets d’`extract_mesh` et se passe à `export_vtk(...; fields=(T_K=...,))`. `conduction_hotspots(result, g; limit_K, count, separation_mm)` liste les points chauds et l’aire au-dessus de la limite. Vérifié sur une plaque et un tube à solution exacte.
- [Vérification externe CalculiX](../validation/calculix/README.md) — `CalculixSlab` transfère les températures d’une plaque vers des éléments C3D8 et relit les déplacements et contraintes. Le test séparé compare quatre cas à la solution thermo-élastique analytique.
- `compressible_flow.jl` : `bartz_htc_local(...; area_ratio, M, T_wall_K)` — Bartz complet avec σ et `(A_t/A)^0.9`
  - Comparaison aux mesures CH₄/O₂ de la TUM : [validation_hot_gas.md](validation_hot_gas.md). `AerospikeSpec(hot_gas_factor = f)` multiplie `h_g` dans tous les solveurs de l’aérospike via `_bartz_film` (sensibilité seulement ; `f < 1` donne `feasible = false`).
- `turbulent_flow.jl` : `pipe_velocity`, `nozzle_radius`, `reynolds`, `blasius_friction`, `colebrook_friction`, `darcy_pressure_drop`, `dittus_boelter`, `gnielinski`, `norris_roughness_factor`, `pipe_sizing`, `channel_diameter_from_dp`
- `curved_duct.jl` : `curvature_ratio`, `dean_number`, `coil_nusselt_factor`, `coil_friction_factor`, `coil_heat_transfer`, `coil_length_from_constraints`
- `lbm.jl` — `lbm_flow(mask; dx_m, gradient_Pa_m)` simule un circuit fluide connecté sur une grille périodique D3Q19, forcé suivant +z. Pour imposer le débit, remplacer `gradient_Pa_m` par `target_flow_m3_s`. Le paramètre optionnel `trt_tau` active la collision à deux temps de relaxation. Vérifier `converged` avant d’utiliser `flow_m3_s`, `resistance_Pa_s_m3` et les vecteurs `velocity_m_s` indexés par `sites`.
- `compressible_flow.jl` : `prandtl_meyer`, `mach_from_pm`, `area_mach_ratio`, `mach_from_area_ratio`, `thrust_coefficient`, `specific_impulse`, `vandenkerckhove`, `nozzle_size`, `bartz_htc`

---

## src/models/ — Modèles d’ingénierie couplés

### `compact_hx.jl` — Échangeur de chaleur compact TPMS (`Schwartz-D` / `Gyroid`)
- `CompactHXSpec`, `size_compact_hx`, `build_compact_hx`, `verify_hx_separation`, `export_compact_hx`
- Étanchéité chaud/froid par champ level-set biaisé continu + coque `sparse_offset`/`sparse_subtract` + berceau `Lattice` + flood-fill zéro fuite.

### `tpms_cell.jl` — Mesures géométriques du cœur périodique
- `measure_tpms_cell(sizing; samples_per_axis=128)` ou `measure_tpms_cell(:gyroid; L_cell_mm=8, wall_t_mm=1.2)` pour mesurer une période du champ de l’échangeur, hors collecteurs, transitions et coque.
- Les fractions `porosity_hot`, `porosity_cold`, `porosity_total` et `solid_fraction` sont rapportées au volume total de la cellule. Le comptage utilise les centres de N³ voxels.
- Marching Cubes mesure la surface médiane `a_mid_m2_m3` et les deux surfaces mouillées `a_hot_m2_m3` et `a_cold_m2_m3` en m²/m³, sans fermer les faces périodiques. Comparer la médiane à `sizing.a_surf_m2_m3` et chaque porosité à `sizing.porosity_fluid`.
- `julia --project=. examples/measure_tpms_cell.jl` compare le dimensionnement et la géométrie de Schwarz D (`:schwartz_d`) et du gyroïde (`:gyroid`) à 256³ points. Le calcul ne modifie pas le dimensionnement.

### [Température et vitesse sur une cellule de l’échangeur](../examples/demo_tpms_fields.jl)

`julia -t 4 --project=. examples/demo_tpms_fields.jl` simule le passage froid d’un gyroïde périodique 32³ (pas 8 mm, paroi nominale 1,2 mm, eau à 20 °C, 6 × 10⁻⁸ m³/s). La démo associe aux sites LBM leur vitesse et la température issue de `periodic_heat` (paroi à 293,15 K à z = 0, gradient 1 K/m). Elle choisit le voxel voisin de la paroi où l’écart paroi–fluide est maximal et ajoute de la matière côté froid sur un rayon de 1,5 mm. Le décalage du champ implicite atteint 0,35 mm au centre. Les deux masques sont contrôlés aux raccords périodiques et le calcul LBM puis thermique est répété au même débit.

| Mesure par cellule | Avant | Après |
|---|---:|---:|
| Voxels froids | 10 128 | 10 074 |
| Conductance convective froide hA (W/K) | 0,180264 | 0,182520 |
| Perte de charge froide (Pa) | 0,203819 | 0,209932 |

Le produit hA vaut le flux thermique divisé par l’écart de température de mélange à la paroi. À débit et gradient de paroi imposés, la chaleur échangée par période est fixée. Le gain de conductance (+1,25 %) s’accompagne d’une hausse de perte de charge (+3,00 %). Ce résultat sur une seule grille à faible débit ne prédit pas la puissance de l’échangeur de 5 kW.

Lors de la contre-vérification sur cette même grille 32³, le point le plus froid a donné le plus fort gain de conductance des sept emplacements testés, de peu devant le point médian (+1,25 % contre +1,11 % pour des hausses de perte de charge de 3,00 % et 3,09 % respectivement). La démo valide la boucle champ → géométrie → nouvelle simulation, mais cette comparaison ne démontre pas de gain net du guidage par la température.

### `compact_hx_feedback.jl` — Dimensionnement avec rétroaction géométrique
- `solve_compact_hx(spec; feedback=true, max_iterations=20, tolerance=0.01, samples_per_axis=128, resolution=0.6f0, verbose=true)` réutilise la recherche de `size_compact_hx`. Avec `feedback=false`, il construit et vérifie la référence analytique.
- `solve_compact_hx(spec; friction=:lbm, lbm_grid=32, lbm_warmup=16, lbm_periods=16)` dimensionne le frottement du cœur avec la LBM périodique : à chaque itération, `hx_lbm_friction(sizing, side)` (dans `src/models/compact_hx_feedback.jl`) simule chaque labyrinthe de la cellule candidate à son débit (`lbm_mean_flow`) et renvoie `k = Δp_LBM / Δp_1D` ; le facteur de frottement 1D de chaque circuit est multiplié par `k` (champs `k_hot` / `k_cold` de `_HXCell`, `_with_friction`) et la recherche est relancée jusqu’à stabilité. Résultat dans `friction_correction`. La chaleur garde la corrélation de Nusselt 1D.
- `tpms_cell_mask(tpms; L_cell_mm, wall_t_mm, n, side=:cold)` dans `src/models/tpms_cell.jl` renvoie le masque voxel `n³` d’un labyrinthe (`:hot` : `ψ ≥ τ`, `:cold` : `ψ ≤ −τ`) pour la LBM.
- `audit_hx_friction(sizing)` dans `src/models/compact_hx.jl` confronte la loi de frottement 1D du dimensionneur à l’étude LBM périodique : par circuit, `status` vaut `:lbm_fit` (gyroïde, Re 35–105, épaisseur/période 0,025–0,15 ; renvoie `dp_lbm_Pa` corrigé par `f_lbm/f_1d` et `within_budget`), `:out_of_range` ou `:no_data` (Schwartz-D). `size_compact_hx` et `solve_compact_hx` émettent ce bilan en `@warn` (et `solve_compact_hx` le renvoie dans `friction_audit`), sans modifier le dimensionnement.
- Les deux passages périodiques sont supposés symétriques. Le calcul emploie la porosité moyenne par circuit, la surface mouillée moyenne pour le diamètre hydraulique et la convection, et la surface médiane pour la conduction. La table locale interpole la porosité et les surfaces adimensionnelles en fonction du rapport épaisseur/période. Chaque période retenue est évaluée directement et mémorisée.
- `history` contient à chaque tour `proposed`, `cell`, `checked` et `residual`. Le résidu est le plus grand écart relatif entre estimation et recalcul pour la porosité, la surface médiane, le diamètre hydraulique, la puissance et les deux pertes de charge. Il mesure la cohérence interne du calcul. Les seuils de faisabilité restent stricts.
- `status` vaut `:converged` après validation des circuits sur la grille finale, `:analytical` en mode de référence, `:topology_failed` en cas d’échec du contrôle voxel, `:max_iterations` à la limite des itérations ou `:infeasible` si la recherche discrète ne trouve aucune solution admissible. Les deux derniers cas ne fournissent aucun modèle final.
- Démonstration sans export avec `julia -t auto --project=. examples/demo_compact_hx_feedback.jl`.

### `validation/dutkowski_2025/` — Comparaison avec les essais eau/eau sur gyroïde
- `julia --project=. validation/dutkowski_2025/benchmark.jl` produit trois CSV et un SVG dans `output/dutkowski_2025/`. Le fichier `hydraulics.csv` détaille les sections, vitesses et pertes de charge pour chaque hypothèse. Les coordonnées des points, les sources et les hypothèses figurent dans le dossier du cas.
- `_hx_performance` dans `compact_hx.jl` est commun à la recherche cylindrique et à la comparaison sur cœur rectangulaire fixe. Le calcul à Reynolds imposés réutilise `_hx_htc` et `_hx_overall_U` indépendamment des débits.

### `validation/lbm/` — Écoulement périodique sur CPU
- [Bilan du gyroïde de 5 kW](validation_hx.md) et [résultats archivés](../validation/lbm/hx5kw_results/). Lancer `julia -t 6 --project=. validation/lbm/hx5kw.jl` pour simuler séparément les deux circuits et comparer trois grilles.
- `lbm_mean_flow` dans `src/physics/lbm_transport.jl` calcule le champ moyen et la viscosité sous-maille moyenne `nu_sgs_m2_s` à débit imposé (TRT `Λ = 3/16` par défaut via `collision=:trt`, variante régularisée via `collision=:regularized` ; modèle sous-maille `sgs=:shear_improved` par défaut — Smagorinsky « shear-improved » de Lévêque et al. (2007), `ν_t = (C_s Δ)² max(|S| − |⟨S⟩|, 0)` avec moyenne glissante locale sur `sgs_window` traversées, nul en laminaire stationnaire — ou `sgs=:smagorinsky` / `:none`) et contrôle la dérive de pression. `periodic_heat` dans `src/physics/periodic_heat.jl` en déduit la convection par volumes finis (schéma conservatif van Leer TVD d’ordre 2 par défaut `scheme=:tvd`, option `scheme=:upwind`, diffusivité turbulente optionnelle `Pr_t` et loi de paroi thermique `wall_model=:kader` / `:molecular`). Le script réutilise `_hx_thermal_duty` pour estimer la puissance sans modifier la recherche de dimensions.
- `gyroid_lbm_friction(Re, wall_ratio; model=:geometry)` dans `src/physics/turbulent_flow.jl` renvoie un facteur de Darcy pour le gyroïde périodique seul. Variante `:scaled` pour le multiplicateur ajusté. Domaine limité à Re 35–105 et épaisseur/période 0,025–0,15.
- `julia --project=. validation/lbm/friction.jl` ajuste deux lois sur 12 simulations puis les compare aux deux géométries réservées. Ajouter `--simulate` pour refaire les simulations. Voir [le protocole](../validation/lbm/friction.md).
- `julia -t auto --project=. validation/lbm/benchmark.jl` vérifie le débit et le profil de Poiseuille, puis évalue un seul circuit du gyroïde de 20 mm. La géométrie réutilise `_tpms_cell_parameters` et `_tpms_scalar`. Le script écrit trois CSV, un SVG et le champ de vitesse VTI dans `output/lbm/`.
- `julia -t auto --project=. validation/lbm/reynolds.jl` compare le cœur périodique seul au modèle 1D pour les quatre débits froids de Dutkowski. Les résultats par maillage et le champ de vitesse au débit maximal vont dans `output/lbm/reynolds/`.

### `validation/openfoam/` — Validation CFD externe (Docker `opencfd/openfoam-run:2406`)
- [Protocole, tableaux et limites](../validation/openfoam/README.md) — toutes les sorties lourdes vont dans `output/openfoam/` (ignoré par git).
- **Aérospike supersonique 2D axisymétrique** : `validation/openfoam/aerospike/gen_case.jl` (modes `fixed_code`, `tilted_cowl`, `as_built_legacy`), `run.sh` (`blockMesh` 10 blocs `polyLine` + `rhoCentralFoam` `k-ω SST`), `postprocess.py` (bilan de poussée intégral + figure `PolyCollection` exacte).
- **Gyroïde 5 kW body-fitted 3D** : `validation/openfoam/gyroid/export_gyroid_stl.jl` (surface analytique `ψ + τ = 0` en mètres) + `run.py` (`snappyHexMesh` 4 couches prismatiques + `simpleFoam` laminaire `Re = 105` et `k-ω SST` 5 kW froid/chaud).

### `swirl_injector.jl` — Tête d’injecteur fusée bi-ergol à tourbillon coaxial
- `SwirlInjectorSpec`, `size_swirl_injector`, `build_swirl_injector`, `verify_injector_integrity`, `export_swirl_injector`
- Double plénum LOX/Fuel, couronnes PGA `radial_copies`, 3 fentes tangentielles tournées par `make_rotor`/`apply_rotor`, treillis interne `Lattice` + flood-fill zéro fuite interne.

### `regen_nozzle.jl` — Tuyère fusée Rao à refroidissement régénératif
- `RegenNozzleSpec`, `size_regen_nozzle`, `build_regen_nozzle`, `verify_nozzle_cooling`, `export_regen_nozzle`
- Refroidissement calculé pas à pas du divergent au sommet de la chambre avec le CH₄ réel (`_regen_nozzle_march`, qui réutilise `_march_coolant` de `aerospike_cooling.jl`), résultat dans `sizing.cooling`. Par défaut : entrée à 6 MPa, 53 canaux, `115→376 K`, `ΔP = 656 kPa`, paroi à `882 K` en haut de chambre. Une alimentation à 4,25 MPa fait bouillir le CH₄ (`status = :boiling`, `feasible = false`)
- Contour Rao $C^1$, Bartz + Gnielinski × Dean, $N$ canaux hélicoïdaux à rayon variable répliqués par PGA `radial_copies` et rastérisés en `Lattice`, 2 tores collecteurs + flood-fill 100 % canaux ouverts et zéro percement.

### `rocket_engine.jl` — Moteur-fusée Methalox monolithique complet (Tuyère + Injecteur)
- `RocketEngineSpec`, `size_rocket_engine`, `rocket_engine_ports`, `build_rocket_engine`, `verify_rocket_engine`, `export_rocket_engine`
- Assemblage monolithique imprimable **auto-porteur LPBF** (`lpbf_self_supporting=true` par défaut : convergent `≤ 41,5°`, voûte conique `46°` imbriquée, dôme ogive `47°`, brides chanfreinées `48°`, tore & port *teardrop* posés sur plateau — `< 0,5 %` de porte-à-faux `> 45°`, compatible EOS M290) avec transfert régénératif interne direct des 53 canaux dans le plénum Fuel via 53 orifices d’étranglement subsoniques (`r = 0,90 mm`, `dp_fuel_trim_Pa = 1,89 MPa`, `v = 396 m/s`, `Cd_trim = 0,70` hypothèse non mesurée) + flood-fill bout-en-bout zéro fuite (`trim_orifices_open = 53/53`).

### `centrifugal_pump.jl` — Pompe centrifuge cryogénique à entraînement électrique (*e-pump*)
- `CentrifugalPumpSpec`, `size_centrifugal_pump`, `centrifugal_pump_ports`, `build_centrifugal_pump`, `verify_centrifugal_pump`, `export_centrifugal_pump`
- **Dimensionnement** : `n_stages` roues identiques en série (dessin limité à une roue, sinon `ArgumentError`), rendement estimé par `pump_efficiency(Q, n_q)` si `η_total = nothing` (forme de Gülich, coefficients à vérifier dans le livre, `±10` points à cette taille, `4` points retirés en multi-étages par hypothèse), largeur de sortie calculée avec la place réelle des aubes, NPSH requis estimé, échauffement `dT_K`. `feasible` / `issues` signalent un passage plus étroit que `passage_min_mm`, `n_q < 10` ou la cavitation. L’œil est réduit jusqu’à laisser `w1_mm` entre les aubes principales, l’inducteur livrant l’écoulement à `β1_deg` (incidence bornée à `6°`, solidité `3 × inducer_turns` non contrôlée, `≥ 2` souhaitable) ; les aubes dessinées partent du bord de l’œil à cet angle et finissent à `β2_deg` (`_blade_camber`, `cot β` linéaire en `ln r`), avec un pied épaissi de `45 %` et des congés qui réduisent le passage au fond. NPSH valable seulement avec un vrai inducteur à bords fins. Roulements, joints, vibrations, tenue des aubes et refroidissement du moteur non vérifiés.
- **Pompes de l’aérospike** (`Δp = 8,85 MPa`, 5 aubes longues + 5 courtes de `1,2 mm`) : O₂ 2 roues à `50 000 tr/min` (`Ø 34 mm`, `~45 kW`), CH₄ 4 roues à `60 000 tr/min` (`Ø 33 mm`, `~44 kW`) ; tous les passages dépassent `2 mm`.
- Dimensionnement Euler + glissement Wiesner + NPSH + puissance/couple moteur électrique brushless (32 000 tr/min, ~20 kW arbre).
- 2 pièces distinctes sur `SparseGrid` (plaçables par `M_world::Motor`) : rotor (inducteur hélicoïdal 3 pales + 7+7 aubes courbées continues à congés + arbre à méplat moteur) et carter (volute spirale `Lattice` à section croissante + `sparse_offset` + diffuseur tangentiel + bride moteur arrière 6 boulons PGA) + vérif 3D **0,0 mm³ collision rotor/stator**.

### `propulsion_assembly.jl` — Assemblage complet 10 kN Methalox à pompes électriques (*powerpack* PGA `SE(3)`)
- `PropulsionAssemblySpec`, `size_propulsion_assembly`, `route_se3_duct`, `route_nozzle_hugging_duct`, `build_propulsion_assembly`, `verify_propulsion_assembly`, `export_propulsion_assembly`
- Réunit dans une seule `SparseGrid` le moteur monolithique LPBF (`RocketEngine`), les 2 *e-pumps* LOX et CH₄ symétriques à hauteur de tête placées par `Motor` PGA, leurs 2 moteurs brushless à 12 ailettes, la conduite LOX courbée `route_se3_duct`, la **conduite de descente CH₄ épousant le profil extérieur exact de la chambre, du col et du divergent de Rao (`route_nozzle_hugging_duct` + colliers-brides)**, et un treillis structural `Lattice`.
- Vérification 3D bout-en-bout : aspiration pompe LOX → chambre, aspiration pompe CH₄ → tous les canaux régénératifs → plénum → chambre, zéro fuite croisée/externe, 0,0 mm³ de collision sur les 2 rotors, zéro rognage sur les 6 faces.

### `aerospike_engine.jl` — Moteur-fusée Aérospike toroïdal bi-régénératif `20 bar` sans film (Prandtl-Meyer + LPBF `-Z`)
- `AerospikeSpec`, `size_aerospike_engine`, `build_aerospike_engine`, `verify_aerospike_engine`, `export_aerospike_engine`
- Contour isentropique d’Angelino (1964) (`prandtl_meyer`, `p_c = 20 bar`, `ε = 10`, `Me = 3,28`, troncature `42 %`, `Isp_vac = 332,8 s`, `Isp_SL = 268,6 s` contre `281,9 s` à `30 bar`), prolongé au col par un **arc circulaire `C¹` inscrit (`R_f = 4,0 mm`, `r_crest = 93,96 mm`, recalage axial `−0,59 mm`, `A_min / A_t = 100,0 %` à `z_s = 3,75 mm`)** qui élimine le coin vif à `72,5°` de la version `20 bar` initiale (`a65cdb2`, où l’arête atteignait `1 031 K` en conduction 3D à `0,3 mm`, `1 058 K` à `0,4 mm` et `1 066–1 094 K` en 2D axisymétrique).
- **Refroidissement calculé pas à pas à épaisseur chaude exacte 1:1** (`t_hot_throat = 1,00 mm` sur l’arc de col de pointe — mesurée à `1,00–1,10 mm` sur la grille 3D `0,40 mm`, `σ_hoop = 6,0 MPa`, `σ_bend = 7,9 MPa` — transition douce vers `1,35 mm` ailleurs via `_aerospike_spike_t_hot`, partagée par la marche 1D, le 2D et le décalage normal 2D exact `_aerospike_spike_channel_rz` sans lissage `r_sm`). `aerospike_cooling(contour, spec, c_star)` calcule `sizing.cooling` (rugueux Norris `ε = 15 µm`, `JH n = 0,4`) ET `sizing.cooling_smooth` (tube lisse). Alimentation supercritique inchangée `9 / 9 MPa` avec `dp_regen_max_Pa = 3,5 MPa` (`p_out = 6,21 MPa = 1,23 × p_crit,O2` devant les trims soniques).
  - **Fourchette thermique 1D, 2D & 3D (`JH n = 0,4`, sans film)** : sous rugosité Norris, la marche 1D (`820 / 699 / 749 K`, split Kirchhoff `29,5 %` à résidu `ΔP = 2,2e-7`, `ΔP_CH4 = 2,27 MPa`, `ΔP_LOX = 2,79 MPa`), le balayage 2D sur `~17` stations (`audit_aerospike_thermal_2d` : `870 / 791 / 888 K`), **l’arête de col à `787–845 K` selon le solveur** (`786,5 K` en 2D axisymétrique `solve_spike_ridge_2d`, `794,4 K` avec `λ(T)`, `777,2 K` à `0,08 mm`, partage `85/15` qui lisse l’écart canaux/nervures ; **`836 K` à `0,3 mm` / `845 K` à `0,4 mm` en conduction 3D sur voxels réels**, reste de la pointe `≤ 730 K`) et le bord sonique à `v_min = 12,7 m/s` avec `25 %` de flux panache (hypothèse non mesurée ; partage `80/20` calé sur `solve_channel_wall_2d`) à `814–827 K` en 2D / `823 K` en 3D couplée (`1 143 K` en témoin stagnant) passent `< 900 K`. **Marge non démontrée** : forte sensibilité au panache (`863 / 899 / 985 K` à `35 / 40 / 50 %`, `~1 086 K` si `h_c` tore /2). **En tube lisse `JH (0,4)`, toutes les branches, l’arête et le bord dépassent `900 K`** (`1 152 / 1 033 / 1 330 K` en 1D, `1 181 / 1 132 / 1 440 K` en 2D, `1 178 K` en 3D à `0,4 mm` / `1 200 K` en 2D à l’arête, `1 198–1 353 K` au bord). `feasible` ne couvre que la marche 1D rugueuse, les `ΔP`, le monophasique et les trims (ni 2D, ni borne lisse, ni fatigue plastique/fluage, ni compatibilité O₂ ; film de gaz froid non dessiné, conservé en réserve). Contrainte thermique élastique paroi chaude `σ_th ≈ 131 MPa` à l’arête de col (`1,00 mm`) et `179–183 MPa` sur l’enveloppe/bord (`1,35 mm`, dépasse `σ_y,CuCrZr` indicatif à chaud, ordre de grandeur à sourcer → régime LCF plastique ; GRCop-42 à envisager si fort nombre de cycles).
- **Carte 3D des températures du métal** (`aerospike_thermal_3d.jl`, démo `examples/demo_aerospike_temperature.jl [résolution] [smooth]`) : `aerospike_temperature_map(model; smooth, plume, rim_plume=0, rim_tile=nothing, limit_K, couple_lox=true, sector_half_deg=30.0)` résout la conduction sur un **secteur élargi (`±30°` par défaut)** du `SparseGrid` construit et lit pics, positions, aires trop chaudes (`parts`), tuile et chaleurs LOX (`×8`) **strictement sur la période commune centrale de `45°` (`|θ| ≤ 22,5°`)** pour éliminer les artefacts des coupes adiabatiques obliques (hélices et jets sans symétrie miroir ; résidu du solveur `energy_error` sur tout le secteur calculé + bilan `read_heat_in_W` / `read_energy_error` sur les `45°` lus). `export_aerospike_temperature(map, model, "T.vtu")` écrit uniquement la fenêtre lue `45°`, coupes comprises. Avec `couple_lox=true`, la chaleur trouvée en 3D réchauffe le LOX dans le collecteur, les jets et le tore, puis la chemise est recalculée jusqu’à l’équilibre ; `lox` donne l’état obtenu et `trim_flow_ratio`, part du débit nominal que passent les orifices construits. `couple_lox=false` garde les températures LOX du dimensionnement 1D, qui suppose `Q_ox_feed_W + Q_ox_torus_W = 145 kW` (à vérifier avec `lox.Q_W` après toute retouche de la lèvre). `rim_plume` met des gaz chauds sous le collecteur et `rim_tile=(; t_mm, k_W_mK, R_contact)` y ajoute une tuile isolante (résistance dans la loi de paroi, sans voxels, ni flancs, ni rayonnement).
  - **Référence carte complète `0,40 mm` corrigée (`±30°` lu sur `|θ| ≤ 22,5°`, rugueux, `plume` nez `0,25` non mesuré)** : `rim_plume = 0` → arête **`824 K`**, lèvre **`800 K`**, carénage **`684 K`**, `spike_lower` `726 K`, face injecteur `797 K`, culot `701 K`, `6,34 MPa`, **`118 %`** du débit nominal ; `rim_plume = 0,25` nu (phase grille `z = +0,09 mm`, hors arête) → lèvre **`869 K`**, carénage `750 K`, `5,88 MPa`, **`101 %`** ; `rim_plume = 0,25` avec tuile C/C `3 mm` (`k = 5 W/(m·K)`, `R_contact = 2e-4`) → lèvre **`822 K`**, carénage `699 K`, `6,21 MPa`, **`112 %`**, face chaude **`2 376 K`**, dos **`537 K`**. Option `:wall_1mm` (`0,40 mm`, non couplé) : arête **`753 K`** (`−71 K`). *Repères anciens non recalculés (avant correction des coupes `±22,5°`)* : `0,50 mm` `rim = 0,11` lèvre `858 K` / `110 %` ; `0,50 mm` `rim = 0` arête `845 K` / lèvre `823 K` / `119 %` ; `0,50 mm` `rim = 0,25` lèvre `898 K` / `102 %` ; ancien circuit 24 descentes (`fcc5983`) `2,69 MPa` / `23 %` ; lisse vers `1 200 K`.
  - **Étude fine lèvre `0,25 mm` (`±30°` lu sur `|θ| ≤ 22,5°`, état LOX couplé `0,40 mm`, rugueux, `plume` nez `0,25` fixe non mesuré)** : valeurs **sur l’arête `z = 0,000` / hors arête `z = +0,062 mm`** (battement 15° `1–3,6 K`, marge `±34°` `< 0,1 K`) :

    | `rim_plume` | Tuile C/C `3 mm` | Débit O₂ | `T_lip` `0,25 mm` sur / hors arête | `T_lip` `0,18 mm` sur / hors | `T_rim` max | `T_tuile` chaude |
    |---:|:---:|---:|---|---|---:|---:|
    | `0,00` | non | `118,4 %` | **`824,9`** / `792,0 K` | — | `490,7 K` | — |
    | `0,05` | non | `114,3 %` | **`840,1`** / `808,0 K` | — | `525,7 K` | — |
    | `0,11` | non | `110,0 %` | **`857,4`** / `826,4 K` | **`851,1`** / `827,1 K` | `565,8 K` | — |
    | `0,25` | non | `101,1 %` | **`893,8`** / `864,3 K` | **`887,5`** / `864,1 K` | `650,3 K` | — |
    | `0,05` | oui | `115,8 %` | **`834,4`** / `802,0 K` | — | `512,8 K` | `1 326 K` |
    | `0,11` | oui | `114,4 %` | **`840,0`** / `808,0 K` | — | `525,8 K` | `1 819 K` |
    | `0,25` | oui | `112,8 %` | **`846,3`** / `814,7 K` | — | `540,4 K` | `2 377 K` |

    Seuil `900 K` extrapolé sans tuile (basé sur la phase la plus chaude sur l’arête) : **`rim_plume ≈ 0,27` à `0,25 mm` (`0,30` à `0,18 mm` ; `~0,38` hors arête)**, coïncidant avec la limite de débit O₂ (`100–98 %` vers `0,27–0,30`). Avec tuile C/C `3 mm`, la lèvre sature sous `850 K` (`trim > 112 %`) mais la face chaude atteint `2 377 K` dès `0,25` (hors rayonnement et oxydation). **Réserves** : l’arête vive avec saut `100 → 25 %` à `z = 0` est une hypothèse du modèle (pas une borne prouvée), le `plume` du nez (`0,25`) reste non mesuré (forte sensibilité si `35–50 %`) et les conduits lisses dépassent `900 K` partout.
  - **Zircone ou tuile sur le rebord** ([`validation/aerospike_lip/`](../validation/aerospike_lip/README.md), scripts et tableaux de l’étude fine) : `rim_tile = (; t_mm, k_W_mK, R_contact)` sert aussi pour un revêtement mince. À `rim_plume = 0,25`, `0,1 / 0,2 mm` de YSZ (`k = 1,0`) donnent `877 / 867 K` sur l’arête (`−17 / −26 K`, surface `1 169 / 1 501 K`) contre `846 K` avec la tuile C/C (`2 377 K`). Tenue de la couche non calculée.
  - **Orifices O₂ agrandis de `5 %` en rayon** (`ox_trim_oversize = 1.05`, `r = 1,03 mm`) : le débit nominal passe même à `25 %`, mais l’alimentation LOX doit être réglée sur le débit mesuré, vers `8,2 MPa` en temps normal (`5,41 MPa`, lèvre `831 K` avant correction des coupes, `101 %`), sans descendre plus bas (débit insuffisant, sortie proche de `p_crit = 5,04 MPa`) et jusqu’à `9 MPa` si le rebord chauffe. Sans réglage, à `9 MPa` : environ `+18 %` d’oxygène et `O/F ≈ 3,8` au lieu de `3,2` (équilibre 1D calé sur la carte 3D). Ces `0,05 mm` sont de l’ordre de la tolérance LPBF : calibrer les orifices après impression. Les coefficients d’échange viennent de la marche 1D (panaches non mesurés, plénums arrondis, goussets et entrées `±Y` hors secteur) : la carte localise les points chauds, elle ne démontre pas la marge.
- **Alimentation LOX directe à la lèvre** (`_aerospike_lip_collector_geom`, partagé par la géométrie, la marche 1D et la carte 3D) : 2 entrées `±Y` (`r = 4,3 mm`) → collecteur (`R = 112,3 mm`, `z = +3,4 mm`, `r = 4,0 mm`) → 24 piquages courts → 24 jets → tore. Perte d’alimentation surtout dans les entrées et l’alésage des jets. Étude exploratoire CFD 2D axisymétrique non réactive du flux sous le rebord dans [`validation/openfoam/aerospike_rim/README.md`](../validation/openfoam/aerospike_rim/README.md) (`2 kPa` convergé à `0,1 %` Bartz ; `25`/`101 kPa` plantés dans le sillage, tendance `1–2 %` borne basse sans postcombustion ; `rim_plume = 0,25` inchangé dans le code).
- **Nez épais de bord sonique refroidi à rotation imposée** (`_aerospike_lip_geom`, `_aerospike_lip_torus_swirl`, `_aerospike_voxel_throat_area`) : nez prolongé à `z_bot = −5,5 mm` pour `r ≥ R_e` (strictement hors panache, `A_min / A_t = 100,0 %` préservé et vérifié sur la grille voxelisée, `0 %` de porte-à-faux `-Z`), logeant le tore LOX `-Z` goutte d’eau (`r = R_e + 2,8 mm`, `z = −2,0 mm`, `r_tor = 1,25 mm`, `t_min = 1,55 mm`, `σ_hoop = 7,3 MPa`) alimenté par `24` jets tangentiels horizontaux `-Z` goutte d’eau (`r = 0,95 mm`, `25°` de la tangente, `v_jet = 29,4 m/s`, `ΔP_jet = 573 kPa`) assurant un bilan périodique 360° sans zone stagnante (`v = 12,7..31,4 m/s`). SDF interne continue par segments 2D près de la lèvre (sans saut `scin` à `z = 0`) ; un essai d’arrondi `R_f = 0,5 / 0,8 mm` recalé à `A_min = 100 % A_t` a été retiré (gain non démontré à `0,25 mm` : `−13..+12 K` et `−17..+28 K` selon le point de décollement sur l’arc).
- **Double refroidissement régénératif monolithique** (façon Pangea DemoP1) :
  - **CH₄ (100 % du *spike* + culot plat)** : admission axiale `+Z` → moyeu conique `47°` → `6` haubans tubulaires `41°` → tore de séparation (`z = −14 mm`, géométrie et audit de jeu partagés `_aerospike_split_torus_geom`, `_aerospike_split_clearance`, `zero_split_clash` : `0` croisement sur `64 × 48` piquages, paroi CuCrZr hors tore `1,96 mm`, racines confinées dans le tore ; le recul de `5,5 mm` `z ∈ [−18, −12,5] mm` n’est pas vu par le 1D et élève la peau locale de `+75–100 K` en 3D à `0,4 mm` : `663 → 749 K` à `z = −14 mm`, `spike_lower` `721 → 745 K` / `747 K` à `0,5 mm`, embouts sous loi `core` non mesurée `h = 8e3, 115 K`) → `64` canaux hélicoïdaux hauts (`r = 0,65→0,80 mm`, `β = 73°→32°`, décalage normal 2D exact `_aerospike_spike_channel_rz`) vers le plénum Fuel V-vault `47°`, en parallèle avec `48` canaux hélicoïdaux bas effilés (`r = 0,55→0,65 mm`, `β = 65°→35°`) jusqu’au tore collecteur de pointe → cavité d’impact conique `47°` → `6` remontées verticales (`θ = 30° + 60k°`) → plénum Fuel → `18` anneaux coaxiaux.
  - **LOX (carénage externe & bord sonique, 1-passe montante)** : 2 ports radiaux `±Y` *teardrop* → collecteur de lèvre → `24` piquages courts → `24` jets tangentiels `-Z` (`r = 0,95 mm`) → tore de bord sonique tourbillonnant → `64` canaux hélicoïdaux remontants (`r = 0,70→1,25 mm`, `β = 62°→15°`, décalage normal exact `t_hot = 1,35 mm`) → plénum LOX V-vault `47°` → `18` postes coaxiaux.
  - **Injecteur coaxial gaz/gaz (sans swirl) & orifices d’étranglement soniques** : `18` éléments dimensionnés sur les ergols chauds (`_injector_supply`, `_injector_flow`, `_injector_drop`) : O₂ `189 K`, `54,1 kg/m³`, `r = 3,00 mm`, `400 kPa`, `126 m/s` ; CH₄ `492 K`, `9,0 kg/m³`, jeu annulaire `0,99 mm`, `300 kPa`, `265 m/s`. Excès de pression (`dp_ox_trim_Pa = 3,81 MPa`, `dp_fuel_trim_Pa = 4,43 MPa`) dissipé par 3 jeux d’orifices soniques (`_trim_orifice`, `Cd_trim = 0,70` hypothèse non mesurée) : `64` sorties O₂ (`r = 0,90 mm`, `v* = 227 m/s`), `64` sorties CH₄ hautes (`r = 0,65 mm`, `v* = 548 m/s`) et `6` remontées CH₄ (`r = 1,34 mm`, `v* = 524 m/s`). `verify_aerospike_engine` contrôle chaque élément (`ox_elements_open`, `fuel_elements_open`), les `24` jets tangentiels (`lip_jets_open`) et chaque jeu d’orifices (`ox_trim_open`, `fuel_up_trim_open`, `fuel_dn_trim_open`).
- **6 baies d’allègement auto-porteuses pleine hauteur** (`32,8 kg` CuCrZr, dépoudrage prouvé) ; imprimable en LPBF inversé (`build_dir = -Z`, pointe vers le haut) : `1,9 %` `> 45°` / `0,7 %` `> 60°`, enveloppe `244,3 × 258,9 × 304,2 mm` (hors EOS M290 ; SLM 280, Velo3D Sapphire et EOS M400 conviennent), flood-fill 3D zéro fuite, zéro court-circuit LOX à `0,50` et `0,40 mm` (`64/64` + `48/48` + `6/6` + `64/64` + `24/24` jets + `64/64/6` trims + `18/18` injecteurs ouverts).

### `design_loop.jl` & `aerospike_design_loop.jl` — Boucle de conception paramétrique générique & pilote aérospike 3D
- `DesignMove`, `DesignEval`, `DesignHistoryEntry`, `DesignLoopResult`, `DesignProblem`, `run_design_loop`, `compare_control` (`src/design_loop.jl`)
  - Candidat typé mixte (paramètres continus avec *backtracking*, discrets et catégoriels, mode `:geometry` vs `:simulation_only`), porte géométrique/DFM avant la physique, dominance multi-contraintes sans régression silencieuse, plancher de bruit de grille (`min_improvement`), budget dur (`max_evaluations`), confirmation haute résolution appariée (base + gagnant) et comparaison témoin `compare_control`.
- `AerospikeCandidate`, `aerospike_candidate`, `aerospike_design_problem`, `solve_aerospike_design`, `aerospike_control_comparison` (`src/models/aerospike_design_loop.jl`, démo `examples/demo_aerospike_design_loop.jl`)
  - Re-dimensionne (`size_aerospike_engine`) à chaque essai, contrôle 2D nervures, surplomb `-Z`, flood-fill 3D (`≤ 0,55 mm`), conduction 3D couplée à `rim_plume = 0` et `0,25` (`p_out > p_crit`, `trim >= 98 %`, `< 900 K`) et contrôle lisse à la confirmation `0,50 mm`.
  - **Résultats confirmés à `0,50 mm` (mesurés avant correction des coupes `±22,5°`)** : valide la boucle en retrouvant le dessin déjà retenu (`:fillet_4mm` et `ox_trim_oversize = 1,05` encodés dans les propositions, pas un moteur meilleur) en 3 évals `0,80 mm` (`:sharp` `1 030,2 K` / `trim25 = 91,9 %` → `0` violation, `897,9 K` — **passe sans marge démontrée**, `2 K` sous `900 K` vs bruit `15 K` — arête `877,2 K`, lisse `1 195 K`, `ΔT_max = −132,3 K`). Témoin à `ΔP` égal (`2,26 / 2,79 MPa`, depuis un col volontairement dégradé à `1,45 mm`) : `−0,35 mm` au col (`t_hot_throat 1,45 → 1,10 mm`) donne `T_ridge_rim0_K` `886,1 → 854,9 K` (`−31,2 K`) contre `898,2 K` (`+12,1 K`) en retirant `0,35 mm` d’épaisseur sur toute la paroi hors col (`t_hot_mm 1,35 → 1,00 mm`, `−0,3 kg`) ; à `rim_plume = 0,25`, la lèvre à `897,9 K` domine sans tuile.

---

## Conventions globales

- `Float32` pour les SDF / grilles voxels (coordonnées en mm), `Float64` en SI pour la physique
- SDF : **négatif = intérieur matière**, positif = extérieur
- Tests : `julia -t auto --project=. -e 'using Pkg; Pkg.test()'`
