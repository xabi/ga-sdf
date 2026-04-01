# TODO — ga-sdf

## SDF manquants

- [x] `sdf_voronoi` — cellules de Voronoï 3D (hash déterministe, parois d'épaisseur variable)
- [x] `sdf_octet_truss` — treillis octet via IWP trigonométrique (Z=12, rapide)
- [x] Remplissage adaptatif — `sdf_adaptive_lattice(p, fn, density_fn, t_min, t_max)`

## CEM framework

- [x] `InfillProblem` — détection de zones connexes éligibles (voxel DFS + volume min) + application lattice
- [x] Topologie `:annular` — collecteur torique évitant l'axe central (compatible plenum de sortie)

## Démos

- [x] Porter `bicone_full` vers un vrai spike — `demo_spike.jl` : profil Angelino, corps diamant, cooling field, manifolds U-flow côté corps, infill gyroid
- [x] `demo_topopt_spike.jl` — chaîne Lamé → passive_solid → TopOptProblem → STL

## Optimisation topologique

- [x] Ferrite.jl — backend FEM hex, SIMP + OC, mécanique + thermique
- [x] Continuation adaptative p=1→2→3, projection Heaviside β, critère convergence sur ΔC
- [x] Intégration SDF : `passive_from_sdf`, `topopt_to_sdf_fn`, `TopOptProblem`/`TopOptSolution`
- [x] Démos : cantilever, pont symétrique, plaque avec trous, bracket autour d'un HX
- [x] **CG + AMG** (Algebraic MultiGrid) — `AlgebraicMultigrid.jl`, smoothed_aggregation ; convergence ~50 itérations, scalable au-delà de 1M DOFs

## Accélération GPU

État actuel (2026-03) : seule la voxelisation est GPU-accélérée (CUDA + Metal).
Tout le reste est CPU — FEM Ferrite, path planning harmonique, topopt.

Gains accessibles par ordre de facilité :

- [x] **Filtre topopt GPU** — remplacer `mul!(ρ_filt, H, ρ)` par `CUSPARSE.mv!` ; H déjà SparseMatrixCSC, gain 3-5×, effort faible
- [x] **harmonic_map GPU** — transfert A→CuSparseMatrixCSR, b→CuArray, GMRES via Krylov.jl CUDA ; dispatch dans `_harmonic_solve` selon HAS_CUDA et n≥20k
- [x] **carve_path! GPU** — liste de work items (motor_idx,i,j,k) uploadée en CuArray, kernel CUDA avec `CUDA.@atomic max` ; dispatch via `use_gpu=true`
- [x] **Narrow-band sur GPU** — 2 kernels CUDA/Metal (coarse→mark active, fine→éval active) ; même stratégie que CPU, UInt8 active mask
- [ ] **Topopt FEM GPU** — réécrire l'assembly Ferrite avec KernelAbstractions ; gain 5-10×, effort très élevé (refactor complet)
- [ ] **CPS GPU / index spatial** — `_cps_build_dist2!` + `_cps_apply!` actuellement CPU multithread (3× speedup à 12 threads). Limite pratique : ~0.4mm sur CPU (247s). Pour descendre à 0.3mm ou moins, deux options :
  - Index spatial par tranche z : pour chaque iz ne checker que les points de chemin dans la bande [z−r, z+r], via vecteur trié par z des path points → O(n_z × n_points_in_band) au lieu de O(n_z × n_points_total)
  - Port CUDA : kernel similaire à `carve_path_kernel_cuda!`, `CUDA.@atomic max/min` sur grille, gain estimé 10-50×

## Manifold

- [x] Collecteur annulaire (`:annular`) — tore + branches radiales vers chaque port
- [x] Topologie `:dome` — superellipsoïde aplati (grand rayon XY, petit Z, e1/e2/aspect configurables)
