# TODO — ga-sdf

## SDF manquants

- [x] `sdf_voronoi` — cellules de Voronoï 3D (hash déterministe, parois d'épaisseur variable)
- [x] `sdf_octet_truss` — treillis octet via IWP trigonométrique (Z=12, rapide)
- [x] Remplissage adaptatif — `sdf_adaptive_lattice(p, fn, density_fn, t_min, t_max)`

## CEM framework

- [x] `RenormProblem` / `recompute_sdf!` — renormalisation SDF par BFS après chaque soustraction
- [x] `InfillProblem` — détection de zones connexes éligibles (voxel DFS + volume min) + application lattice
- [x] Topologie `:annular` — collecteur torique évitant l'axe central (compatible plenum de sortie)
- [ ] Étude paramétrique sur chaque problem du CEM framework — minimiser les paramètres exposés en déduisant le maximum depuis des données physiques
- [ ] Détection automatique des zones éligibles dans une pièce en cours de conception (volume local, épaisseur de paroi minimale, accessibilité entrée/sortie) — en partie couvert par `InfillProblem`

## Démos

- [x] Porter `bicone_full` vers un vrai spike — `demo_spike.jl` : profil Angelino, corps diamant, cooling field, manifolds U-flow côté corps, infill gyroid

## Optimisation topologique

- [x] Ferrite.jl — backend FEM hex, SIMP + OC, mécanique + thermique
- [x] Continuation adaptative p=1→2→3, projection Heaviside β, critère convergence sur ΔC
- [x] Intégration SDF : `passive_from_sdf`, `topopt_to_sdf_fn`, `TopOptProblem`/`TopOptSolution`
- [x] Démos : cantilever, pont symétrique, plaque avec trous, bracket autour d'un HX
- [ ] `StructuralSolution` CEM — wrapper Lamé existant à fusionner/remplacer par TopOptSolution
- [ ] Solveur itératif CG/AMG pour maillages > 200k DOFs (remplacer UMFPACK)

## Accélération GPU

État actuel (2026-03) : seule la voxelisation est GPU-accélérée (CUDA + Metal).
Tout le reste est CPU — FEM Ferrite, path planning harmonique, topopt.

Gains accessibles par ordre de facilité :

- [x] **Filtre topopt GPU** — remplacer `mul!(ρ_filt, H, ρ)` par `CUSPARSE.mv!` ; H déjà SparseMatrixCSC, gain 3-5×, effort faible
- [ ] **harmonic_map GPU** — activer l'extension CUSOLVER de LinearSolve.jl pour le solveur Laplacien creux ; gain 2-5×, effort moyen (weak-dep déjà en place)
- [ ] **carve_path! GPU** — porter les boucles de frames sur GPU ; `motor_to_local` est pur Float32 → kernelizable ; gain 2-3×, effort moyen
- [ ] **Narrow-band sur GPU** — adapter la stratégie 2-passes CPU (coarse→active) aux kernels CUDA/Metal ; gain 2-3× sur la voxelisation, effort moyen
- [ ] **Topopt FEM GPU** — réécrire l'assembly Ferrite avec KernelAbstractions ; gain 5-10×, effort très élevé (refactor complet)

## Manifold

- [x] Collecteur annulaire (`:annular`) — tore + branches radiales vers chaque port
- [x] Topologie `:dome` — superellipsoïde aplati (grand rayon XY, petit Z, e1/e2/aspect configurables)
- [ ] Étudier d'autres formes de collecteur — collecteur adaptatif
