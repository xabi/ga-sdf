# Index du codebase ga-sdf

*Référence rapide — à consulter avant d'implémenter une fonctionnalité.*

---

## src/ga_sdf.jl — Cœur GA + primitives SDF

### Types
- `Vec3` = `SVector{3, Float32}` — vecteur 3D GPU-compatible
- `Bivec3(xy, xz, yz)` — bivecteur GA (plan de rotation)
- `Rotor(s, xy, xz, yz)` — rotor unitaire (équivalent quaternion)
- `Motor(origin, ez, [up])` — transformée rigide (rotor + translation)
- `PGAMotor(s, e12, e13, e23, e01, e02, e03, e0123)` — motor PGA R(3,0,1) complet (8 composantes Float32)
- `LocalFrame(origin, ez, [up])` — repère local droit
- `Frames(pts; up, fixed_up)` — polyline avec repères de Frenet (transport parallèle)

### Rotors / Motors
- `make_rotor(B, θ)`, `make_rotor_from_axis(v, θ)` — construction
- `rotor_reverse(R)`, `motor_reverse(M)` — inverse
- `apply_rotor(R, v)`, `apply_motor(M, p)` — sandwich product
- `motor_to_local(M, p)` — coords locales
- `slerp(R1, R2, t)` — SLERP sur rotors (arc le plus court)
- `slerp(M1, M2, t)`, `slerp_se3(M1, M2, t)` — géodésique SE(3) via PGA log/exp (mouvement de vis)
- `in_frame(p, f::LocalFrame)`, `in_frame(p, M::Motor)` — projection locale

### PGA — couche R(3,0,1)
- `pga(M::Motor) → PGAMotor` — conversion Motor → PGAMotor
- `motor(M::PGAMotor) → Motor` — conversion inverse
- `motor_log(M::PGAMotor)` — logarithme : PGAMotor → bivecteur de vis
- `motor_exp(B::PGAMotor)` — exponentielle : bivecteur de vis → PGAMotor
- `screw_bivector(axis, point, pitch)` — bivecteur de vis depuis axe + point + pas (mm/rad)
- `motor_from_screw(axis, point, pitch, t)` — motor hélicoïdal à l'angle t (rad)

### Primitives SDF (convention : négatif = intérieur)
- `sdf_sphere(p, r)`, `sdf_box(p, b)`, `sdf_cylinder(p, r, h)`, `sdf_torus(p, R, r)`
- `sdf_capsule(p, A, B, r)`, `sdf_plane(p, n, d)`
- `sdf_cone_iq(p, half_angle, H)` — cône Inigo Quilez
- `sdf_bicone(p, R, H)`, `sdf_lens(p, r, d)`
- `sdf_pipe_segment(p, R, r, angle)` — tube coudé (arc de tore + caps)
- `sdf_superellipsoid(p, a, b, c, e1, e2)`
- `sdf_revolve(p, fn)`, `sdf_revolve(p, fn, f::LocalFrame)` — révolution 2D autour de Z

### Booléens
- `sdf_union(a, b)`, `sdf_intersect(a, b)`, `sdf_subtract(a, b)`
- `sdf_smooth_union(a, b, k)` — blend lisse
- `sdf_union(v::Vector)`, `sdf_smooth_union(v::Vector, k)` — version batch

### Transformées
- `sdf_translate(p, t)`, `sdf_rotate(p, R)`, `sdf_transform(p, t, R)`
- `place(scene_fn, M::Motor)` — applique un Motor à un SDF
- `compose(scenes...; smooth, k)` — union de plusieurs scènes

### Répétition
- `repeat_infinite(p, s)`, `repeat_finite(p, s, n_min, n_max)`
- `radial_copies(p, n, Π_a, Π_b)` → `Vector{Vec3}` — point original + n copies par rotation PGA, espacés de 2π/(n+1)
- `screw_copies(p, n, Π_a, Π_b, dθ, dz)` → `Vector{Vec3}` — point original + n copies hélicoïdales (rotation dθ + translation dz par pas) ; ligne idéale dérivée automatiquement de l'axe
- `pga_zaxis(cx,cy)`, `pga_xaxis(cy,cz)`, `pga_yaxis(cx,cz)` — retournent `(Π_a, Π_b)`, à splatter : `radial_copies(p, n, pga_zaxis(cx,cy)...)`
- `PGA3D` — instance `CliffordAlgebra(:PGA3D)` pour construire des plans/axes personnalisés
- `screw_motors(start, n, Π_a, Π_b, dθ, dz, r_fn)` → `Vector{Motor}` — chaîne de motors hélicoïdaux avec rayon variable r_fn(k)
- `radial_motors(motors, n_copies, Π_a, Π_b)` → `Vector{Vector{Motor}}` — réplique une chaîne de motors radialement
- `helix_wall_motors(z_lo, z_hi, n_channels, turns, r_fn, offset)` → `Vector{Vector{Motor}}` — génère les motors pour une couche d'ailettes hélicoïdales sur un spike
- `paint_helix_walls!(xs, ys, zs, all_frames, profile_fn, r_bound)` → `Vector{Array{Float32,3}}` — peint les ailettes dans des grilles de voxels (approche additive)

## src/pga.jl — Types de base PGA (SVector)

### Types
- `PGAMultivector` = `SVector{16, Float32}` — multivecteur PGA 3D
- `PGAPlane` = `SVector{4, Float32}` — plan PGA (a,b,c,d)
- `PGALine` = `SVector{6, Float32}` — ligne PGA (Plucker : d, m)
- `PGAPoint` = `SVector{4, Float32}` — point PGA (x,y,z,w)
- `PGAIdealLine` = `SVector{3, Float32}` — ligne idéale PGA (direction)

### Constructeurs
- `pga_multivector(vals...)`, `pga_multivector(vec)` — 16 composantes
- `pga_plane(a,b,c,d)`, `pga_plane(vec)` — plan
- `pga_line(dx,dy,dz,mx,my,mz)`, `pga_line(vec)` — ligne (Plucker)
- `pga_point(x,y,z)`, `pga_point(x,y,z,w)`, `pga_point(vec)` — point
- `pga_ideal_point(x,y,z)` — point à l'infini (w=0)
- `pga_ideal_line(x,y,z)`, `pga_ideal_line(vec)` — ligne idéale
- `pga_plane_e1`, `pga_plane_e2`, `pga_plane_e3`, `pga_plane_e0` — accès aux coefficients du plan
- `pga_wedge(plane_a, plane_b)` — meet de deux plans → ligne (Plucker)
- `pga_wedge(line, plane)` — meet d'une ligne et d'un plan → point
- `pga_line_dx`, `pga_line_dy`, `pga_line_dz`, `pga_line_mx`, `pga_line_my`, `pga_line_mz` — accès aux composantes d'une ligne
- `pga_line_d`, `pga_line_m` — direction et moment en `Vec3`
- `pga_point_x`, `pga_point_y`, `pga_point_z`, `pga_point_w` — accès aux composantes du point
- `pga_zero_multivector()`, `pga_zero_plane()`, `pga_zero_line()`
- `pga_zero_point()`, `pga_zero_ideal_line()`

### Modulation de rayon (pour capsules/pipes)
- `mod_constant(r)`, `mod_linear(r0, r1)`, `mod_smooth(r0, r1)`, `mod_wave(r0, amp, freq)`
- `sdf_capsule_mod(p, A, B, radius_fn)` — capsule à rayon variable
- `sdf_pipe(p, pts, radius_fn; smooth_k)` — tube lisse sur polyline

### TPMS
- `sdf_gyroid(p, s, th)`, `sdf_schwartz_p`, `sdf_schwartz_d`, `sdf_lidinoid`
- `sdf_radial_gyroid(p, s, th)` — gyroïde concentrique

### Lattice
- `sdf_octet_truss(p, L, t)`, `sdf_voronoi(p, L, t)`
- `sdf_adaptive_lattice(p, lattice_fn, density_fn, t_min, t_max)` — épaisseur modulée par carte de densité

### Sweep / Profils 2D
- `sdf_sweep(p, F::Frames, profile_fn; smooth_k)` — extrusion le long d'un chemin
- `profile_circle(r)`, `profile_ellipse(a, b)`, `profile_rect(w, h)`
- `profile_polygon(n, r)`, `profile_superformula(m, n1, n2, n3, r)`
- `profile_figure8(r, wall_t)` — double lobe (canal de refroidissement)

### Divers
- `bspline_pts(ctrl_pts, n_samples)` — B-spline cubique uniforme
- `frame_at(F::Frames, s)` — repère interpolé à l'abscisse curviligne s
- `sdf_helix(p, R, r_tube, pitch, n_turns)`, `sdf_thread(p, ...)`, `sdf_knurl(p, ...)`
- `rotational_symmetry_centers(center, r, n, plane)`, `geodesic_centers(n)`

---

## src/voxelizer.jl — Grille 3D + découpe

### Évaluation
- `voxelize(sdf, bbox_min, bbox_max, resolution; use_gpu) → (grid, xs, ys, zs)` — évalue SDF sur grille régulière (narrow-band 2 passes, CUDA/Metal/CPU)

### Modification de grille
- `offset(grid, δ)` — dilatation (δ>0) / érosion (δ<0)
- `carve_sdf!(solid_grid, xs, ys, zs, sdf_fn, bbox_min, bbox_max)` — soustraction SDF arbitraire
- `carve_path!(solid_grid, xs, ys, zs, paths, profile, r_bound; fixed_up, use_gpu)` — creuse profil 2D le long d'un chemin
- `paint_path!(grid, xs, ys, zs, paths, profile, r_bound; fixed_up)` — peint l'intérieur (opération min)
- `carve_channels!(solid_grid, ch_grid, xs, ys, zs, paths, r_mm)` — canaux circulaires (efficace)
- `carve_channels_cps!(solid_grid, ch_grid, xs, ys, zs, paths, r_mm; wall_t)` — canaux Voronoi CPS; `wall_t>0` force du solide sur anneau `[r, r+wall_t]` (parois intégrées)
- `recompute_sdf!(grid, res)` — reconstruit SDF après découpages (BFS multi-source)

### Connecteurs
- `port_connectors(ports, solid_sdf, r_mm; step, max_steps)` — perfore vers la surface en suivant ∇solid_sdf

---

## src/harmonic_paths.jl — Planification de chemins

### Solveur harmonique
- `harmonic_map(mask, entry_mask, exit_mask) → φ` — ∇²φ=0, φ=0 entrée, φ=1 sortie (LU/GMRES/CUDA)

### Génération de chemins
- `coverage_paths(volume_sdf, entry_sdf, exit_sdf, n; bbox_min, bbox_max, resolution, ...)` — chemins par intégration RK4 de ∇φ
- `recursive_coverage_paths(volume_sdf, entry_sdf, exit_sdf, n, r; ...)` — boustrophedon récursif (residual + connecteurs élastiques)
- `surface_coverage_paths(hot_sdf, entry_sdf, exit_sdf, n; channel_depth, ...)` — géodésique sur coque mince à profondeur fixe
- `field_coverage_paths(hot_sdf, entry_sdf, exit_sdf, n; channel_depth, progress_weight, spiral_dir, project_fn, project_fn_builder, ...)` — iso-contour avec dérive vers sortie, projection personnalisable

### Helpers internes notables
- `_project_to_level!(sdf, p, level, eps; iters) → Vec3` — projection Newton-Raphson sur iso-surface
- `_grad_at(φ, xs, ys, zs, p)`, `_φ_at(φ, xs, ys, zs, p)` — gradient et interpolation trilinéaire
- `_hermite_pts(A, tA, B, tB, n)` — spline Hermite cubique
- `_sample_entry_points(entry_mask, mask, xs, ys, zs, n)` — n points réguliers sur la frontière d'entrée (PCA azimuthal)

---

## src/surface_paths.jl — Canaux sur surfaces de révolution

- `profile_interp(zs, rs) → R_fn(z)` — profil radial linéaire par morceaux
- `surface_revolution_channels(R_fn, z_base, z_tip, d; n_channels, spiral_turns)` — centerlines exacts sur surface axisymétrique (fusion de canaux quand la circonférence rétrécit)

---

## src/manifold_routing.jl — Topologies de réseau de tuyaux

- `manifold_star(trunk, sinks)` — segments directs tronc→chaque puits
- `manifold_mst(trunk, sinks)` — arbre couvrant minimal (Prim)
- `manifold_plenum(trunk, sinks, r_tube; solid_sdf, wall_margin)` — collecteur sphérique + tube axial → `(sdf_fn, segments, center, r_coll)`
- `manifold_annular(trunk, sinks, r_tube; solid_sdf, wall_margin)` — collecteur toroïdal, R_ring = rayon moyen des ports (rétréci si hors solide) → `(sdf_fn, segments, ring_center, R_ring)`
- `manifold_dome(trunk, sinks, r_tube; solid_sdf, wall_margin, e1, e2, aspect)` — collecteur superellipsoïde aplati → `(sdf_fn, segments, center, R_dome)`

---

## src/physics/ — Physique thermique et fluide

### fluid_properties.jl
- `FluidProps(ρ, μ, k, Pr, cp, name)`
- `fluid(key::Symbol)` — `:water_20C`, `:water_60C`, `:water_80C`, `:air_20C`, `:air_100C`, `:lox`, `:rp1`, `:lh2`, `:ln2`, `:eg50_20C`, `:oil_40C`, ...

### turbulent_flow.jl
- `reynolds(ρ, v, D, μ)`, `pipe_velocity(flow_m3s, D)`, `nozzle_radius(flow_m3s; v_target)`
- `blasius_friction(Re)`, `colebrook_friction(Re, ε_D)` — facteur de frottement
- `darcy_pressure_drop(f, L, D, ρ, v)` — Darcy-Weisbach
- `dittus_boelter(Re, Pr, k, D; heating)`, `gnielinski(Re, Pr, k, D)` — HTC convection
- `pipe_sizing(flow_m3s, dp_max, L, fluid; ...)` → `(v, Re, f, Δp, h, Q, n_tubes_dp, n_tubes_Q)`

### curved_duct.jl
- `dean_number(Re, κ)`, `coil_nusselt_factor(κ)`, `coil_friction_factor(κ)`
- `coil_heat_transfer(Re, Pr, k, D_i, D_coil)` — corrections Seban-McLaughlin pour bobine
- `coil_length_from_constraints(Q_W, dp_max, f_coil, h_coil, D_i, D_coil, ρ, v, dT_lm)`

### compressible_flow.jl
- `prandtl_meyer(M, γ)`, `mach_from_pm(ν, γ)` — expansion supersonique
- `area_mach_ratio(M, γ)`, `mach_from_area_ratio(AR, γ; supersonic)`
- `isentropic_pressure_ratio(M, γ)`, `isentropic_temperature_ratio(M, γ)`
- `thrust_coefficient(γ, expansion_ratio, p_e_ratio; p_a_ratio)`
- `specific_impulse(C_F, γ, R_gas, T_c)`, `nozzle_throat_area(F_N, p_c, C_F)`
- `nozzle_size(F_N, p_c; γ, T_c, M_mol, expansion_ratio, ...)` → NamedTuple complet
- `bartz_htc(p_c_Pa, D_t_m, c_star, mu_g, cp_g, Pr_g, T_c_K, γ)` → `(h_g [W/m²K], T_aw [K])` — corrélation Bartz 1957 à la gorge

---

## src/topopt/ — Optimisation topologique SIMP+OC (Ferrite.jl)

### Types
- `SIMPParams(; physics, E0, Emin, ν, κ0, κmin, p, volfrac, rmin, β, maxiter, tol, verbose)`
  - `physics` : `:mechanical` ou `:thermal`
- `TopOptMesh(nx, ny, nz; lx, ly, lz)` — maillage hex régulier
- `TopOptResult(ρ, ρ_grid, compliance, mesh, params, converged, iter)`
- `FilterCache` — matrice filtre sparse + arrays CUDA optionnels

### Fonctions principales
- `ferrite_grid(m)`, `setup_dofhandler(pr, grid)`, `node_id(m, i, j, k)`
- `simp_solve(pr, m, ch, f; ρ_init, passive_solid, passive_void, continuation) → TopOptResult`
  - Continuation adaptative : p=[1,2,3], β=[1,8,32]
  - Solveur : UMFPACK (<50k DOFs), CG+AMG (≥50k DOFs)
- `build_filter(m, rmin) → FilterCache`
- `passive_from_sdf(m, sdf_solid, sdf_void) → (passive_solid, passive_void)` — éléments passifs depuis SDF

### Export vers ga-sdf
- `density_to_sdf(result; threshold) → Array{Float32,3}` — grille binaire (négatif = matière)
- `density_as_modulation(result) → fn(Vec3)` — densité interpolée pour `sdf_adaptive_lattice`
- `topopt_to_sdf_fn(result; threshold) → fn(Vec3)` — closure SDF continue pour booleans
- `write_vtk(result, path)` — export ParaView

---

## cem/ — Framework CEM (Composable Engineering Method)

### Protocole CEMSolution
Toute solution implémente : `geometry_sdf`, `remaining_solid`, `base_solid`, `bbox`, `entry_sdf`, `exit_sdf`, `port_positions`, `channel_radius`, `physics`

### Presets matériaux et propergols

**Matériaux structurels** (NamedTuple : `name`, `λ_W_mK`, `σ_y_MPa`)
- `INCONEL718` — superalliage Ni (λ=11, σ_y=1034)
- `STEEL316L` — inox (λ=16, σ_y=290)
- `AL6061` — aluminium (λ=167, σ_y=276)

**Fluides coolant** (FluidProps via `fluid(:key)`)
- `WATER_60C`, `LOX`, `RP1`, `LH2` — pré-exportés

**Gaz de combustion** (NamedTuple : `name`, `gamma`, `T_c_K`, `M_mol`, `mu_g`, `cp_g`, `Pr_g`, `c_star`)
- `LOX_RP1` — LOX/RP-1 typique (γ=1.22, T_c=3500K, c*=1750m/s)
- `LOX_LH2` — LOX/LH₂ typique (γ=1.26, T_c=3550K, c*=2360m/s)
- `LOX_CH4` — LOX/CH₄ typique (γ=1.19, T_c=3600K, c*=1850m/s)

Utilisation : `SpikeProblem(F, p_c; combustion=LOX_CH4)` — les 6 champs gaz sont déduits du preset, surchargeables individuellement.

### Problems / Solutions

| Problem | Solution | Résout |
|---|---|---|
| `SpikeProblem(thrust_N, p_c; γ, T_c, expansion_ratio, truncation, ...)` | `SpikeSolution` | Géométrie aérospike (MOC Angelino) |
| `CoolingProblem(Q_flow, T_fluid, dp_max, hot_sdf; method, ...)` | `CoolingSolution` | Chemins de canaux de refroidissement (`:harmonic`, `:surface_revolution`, `:field`) |
| `ManifoldProblem(direction, flow_rate, trunk, sinks; topology, ...)` | `ManifoldSolution` | Réseau de tuyaux (`:star`, `:mst`, `:plenum`, `:annular`, `:dome`) |
| `StructuralProblem(pressure, volume; material)` | `StructuralSolution` | Épaisseur minimale de paroi (Lamé) |
| `InfillProblem(upstream, wall_margin; lattice_fn, ...)` | `InfillSolution` | Remplissage lattice de l'intérieur profond |
| `TopOptProblem(upstream, params, setup_fn; resolution_mm, passive_void_sdf, ...)` | `TopOptSolution` | Optimisation topologique dans la chaîne CEM |
| `HeatExchangerProblem(Q_W, fluid_hot, ..., fluid_cold, ...; solid, entry_sdf, exit_sdf, r_lobe, n_layers, ...)` | `HeatExchangerSolution` | Échangeur bifluide figure-8, ε-NTU |
| `ChamberProblem(F_N, p_c; wall_t_min_mm, cps_wall_t_mm, Q_flow_m3s, dp_max_Pa_ch, T_wall_max_K, T_c_K, ...)` | `ChamberSolution` | Chambre de combustion annulaire : wall_t Lamé, r_ch dp, n_ch thermal+géom, spiral Dean |
| `SpikeCoolingProblem(F_N, p_c; cowl_factor, Q_flow_m3s, dp_max_Pa, T_wall_max_K, fluid, ...)` | `CoolingSolution` | NLP Ipopt (n, r, d) pour spike : Bartz + Dittus-Boelter droit, délègue à CoolingProblem |

### Rendu
- `render(sol; output, resolution, use_gpu)` — voxélise + STL
- `render_all(sol, upstreams...; resolution, carved_manifolds, infill)` — pipeline complet
- `render_hx(sol; prefix, resolution)`, `render_hx_channels(sol; ...)` — rendu HX

### Scène voxel multi-pass (cem_framework.jl)
- `voxelize_scene(sol::CoolingSolution, bmin, bmax, res; manifolds, infill, cps, cps_wall_t)` — GPU solid + CPU carve_channels + manifolds + infill → `(grid, ch_grid, xs, ys, zs)`
- `voxelize_scene(sol::ChamberSolution, bmin, bmax, res; manifolds, infill)` — GPU solid + CPU carve_sdf(channels) + manifolds + infill → `(grid, ch_grid, xs, ys, zs)`

### Helpers internes notables (cem_framework.jl)
- `channels_sdf(paths, profile_fn; fixed_up)` — SDF union de tous les canaux d'un chemin
- `_size_cooling_channels(Q_flow, dp_max, n_ch, D, fluid, L)` → `(d_mm, n_ch, dp, h)`
- `_size_manifold_pipe(Q, dp_max, L, fluid)` → `r_in [mm]` — NLP Ipopt, résultat borné par `max(r_nlp, r_channel)` dans `solve(ManifoldProblem)`

---

## cem/cem_aerospike.jl — Aérospike

- `size_aerospike(F_N, p_c; γ, T_c, M_mol, expansion_ratio, truncation, ...)` → NamedTuple complet (R_t, R_cowl, R_spike, L_spike, C_F, Isp, ...)
- `aerospike_spike_body_sdf(params, h_base, R_mount, power)` → `(sdf, R_throat, L_spike)`
- `spike_setup(params; h_base, R_mount)` → `(spike_sdf, spike_hot, profile_fn, bbox_min, bbox_max, ...)`
- `chamber_setup(params; n_channels, wall_t_mm, channel_r_mm, cps_wall_t_mm, R_max_ratio, spiral_turns, n_pts)` → NamedTuple avec `chamber_sdf`, `chamber_hot`, `cooling_paths`, `bbox_min/max`, dimensions (wall_t_mm, R_c, R_max, ...)
  - Profil dôme-cosinus : R_cowl_t → R_c → R_max → 0, volume calé sur V_c = L* × A_t
  - `wall_t` passé depuis `solve()` (Lamé structurale) → surface extérieure lisse et purement structurale
  - Canaux centrés : `cd = wall_t/2`, `r_ch` déduit de la physique hydraulique (dp budget)

---

## cem/cem_hx.jl — Échangeur bifluide figure-8

- `solve(prob::HeatExchangerProblem)` — boustrophedon radial par couche (couches paires entry→exit, impaires exit→entry), ε-NTU
- `_hx_v_from_dp(dp, D, ρ, μ, L)` — vitesse depuis budget de perte de charge (Darcy-Weisbach inversé)
- `_hx_htc(Re, fluid, D)` — Gnielinski (Re>3k) ou laminaire

---

## cem/cem_topopt.jl — Topopt dans la chaîne CEM

- `RectDomain(bbox_min, bbox_max)` — domaine rectangulaire minimal (pour tests)
- `TopOptProblem` / `TopOptSolution` — maillon CEM, déduit automatiquement bbox + contraintes passives depuis `upstream`

---

## cem/cem_helix.jl — Refroidissement hélicoïdal par ailettes (spike)

- `HelixCoolingProblem` — problème CEM : refroidissement hélicoïdal double couche contre-rotatif sur spike
  - Paramètres moteur (F_N, p_c), combustion (Bartz HTC), fluide, contraintes (dp, T_wall), épaisseurs peaux/ailettes, n_channels, turns
- `HelixCoolingSolution` — solution CEM : motors pré-calculés + physique (dp, h_cool, T_wall)
  - Implémente `geometry_sdf`, `remaining_solid`, `bbox`, `physics`
- `solve(::HelixCoolingProblem)` — dimensionne les canaux (manuel ou heuristique), calcule Bartz HTC + Gnielinski, génère les chaînes de motors
- `render_all(::HelixCoolingSolution)` — voxelise l'enveloppe, peint les ailettes, assemble solide + canaux analytiquement (peaux, mid-skin, cap U-turn)
- Approche **additive** (construction d'ailettes entre peaux) vs approche soustractive de `CoolingSolution`

---

## Conventions globales

- `Float32` partout (compatibilité GPU, précision mm)
- SDF : **négatif = intérieur matière**, positif = extérieur
- Chemins : `Vector{Vec3}` (polylines)
- Coordonnées : mm
- GPU : `HAS_CUDA`, `HAS_METAL`, `GPU_BACKEND` (`:cuda`, `:metal`, `:cpu`)
- Docs en français, `TODO.md` en français
