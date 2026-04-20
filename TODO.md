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

## Améliorations CEM framework (2026-04)

### Problèmes manquants dans la chaîne

- [x] **`JunctionProblem`** *(priorité haute)* — assemblage géométrique spike ↔ chambre : union lisse des deux SDFs, vérification non-pénétration, port de raccordement annulaire. Implémenté dans `examples/demo_junction.jl`.
- [x] **`ThermalProblem`** *(priorité haute)* — NLP JuMP/Ipopt sur (n_channels, spiral_turns) : minimise T_wall sous dp ≤ dp_max, conduction paroi complète (1/h_g + t/λ + 1/h_cool), Dittus-Boelter + Seban-McLaughlin Dean. Implémenté dans `src/cem/cem_thermal.jl`.
- [ ] **`FatigueProblem`** *(priorité moyenne)* — épaisseur de paroi sous chargement cyclique (pression pulsée). Actuellement `StructuralProblem` ne fait que Lamé statique.
- [ ] **`ElectricalProblem`** — intégrer `cem_wiring.jl` dans la chaîne `solve()` (fichier existe mais non raccordé au framework).

### Optimisation JuMP (suite de ThermalProblem)

- [x] **`solve(ChamberProblem)` NLP** — NLP JuMP/Ipopt sur (n, st) : min T_wall, contraintes coverage + géométrie + thermique + dp. Variables continues, n arrondi post-solve. Implémenté dans `src/cem/cem_framework.jl`.
- [x] **`_size_manifold_pipe` NLP** — NLP 1D : min r_pipe sujet à dp(r) ≤ dp_max (Darcy-Weisbach). Remplace la boucle ×1.1. Implémenté dans `src/cem/cem_framework.jl`.
- [x] **`solve_chain`** — couplage séquentiel dp : budget pompe propagé de ChamberProblem → ManifoldProblem (×2), rapport consommé/alloué/marge à chaque étape. Implémenté dans `src/cem/cem_chain.jl`.
- [ ] **Affichage contraintes actives dans `solve_chain`** — indiquer explicitement quelle contrainte est active dans chaque NLP (ex. `T_wall active, dp slack=212kPa` pour les canaux). Actuellement visible dans les chiffres mais non labellisé.

### Boucle fermée thermique dans `CoolingProblem`

- [ ] **Feedback loop thermique** — `CoolingProblem` accepte `T_wall_max` ; si T_wall > T_max après solve, augmente `n_channels` ou réduit `r`, reboucle jusqu'à convergence. Le pipeline actuel est entièrement feed-forward.

### Déduction automatique des paramètres physiques

Objectif : réduire les paramètres manuels de chaque Problem en les dérivant des données physiques.

- [x] **`channel_r_mm`** — déduit de Lamé (wall_t structural) + dp budget ; paroi lisse et purement structurale
- [x] **`n_channels`** — déduit de min(contrainte géométrique, contrainte thermique Bartz+Dean)
- [x] **`spiral_turns`** dans `chamber_setup` — bisection sur Dean vortex pour satisfaire h_cool_min (Bartz)
- [x] **`manifold_radius`** — dimensionné automatiquement : NLP dp + borne géométrique `r_manifold ≥ r_channel`
- [x] **Preset propergol** — `LOX_RP1`, `LOX_LH2`, `LOX_CH4` : gamma, T_c, M_mol, mu_g, cp_g, Pr_g, c_star. Utilisé par défaut dans `SpikeProblem`, `ChamberProblem`, `SpikeCoolingProblem`.
- [ ] **Preset matériau unifié** — regrouper λ_wall, σ_y, E dans un NamedTuple (:INCONEL718, :STEEL316L, :AL6061) utilisé par ChamberProblem, SpikeCoolingProblem, StructuralProblem
- [ ] Étude systématique (suite) : passer en revue chaque `Problem` et identifier les paramètres dérivables restants (T_cool_in_K ← FluidProps.T_sat, flow_rate ManifoldProblem ← sinks, etc.)

### Intégration TopOpt dans la chaîne solve()

- [ ] **`TopOptProblem` dans `solve()`** — actuellement `cem_topopt.jl` existe mais n'est pas appelé depuis `cem_framework.jl`. Connecter : `TopOptProblem(infill_sol; objective=:min_compliance, constraint=:max_T_wall, volfrac=0.4f0)` → `TopOptSolution` avec SDF résultant.

### Piste : level-set topopt via GridapTopOpt.jl

- [ ] **Évaluer `GridapTopOpt.jl`** (zjwegert/GridapTopOpt.jl, v0.4.1, Springer 2024) comme remplacement de notre SIMP Ferrite.
  - **Avantage clé** : le level-set sort nativement un champ φ : ℝ³ → ℝ = exactement notre convention SDF. Pas de seuillage, frontières nettes, prêt pour `remaining_solid()` et `carve_channels_cps!` sans post-traitement.
  - **Vs SIMP actuel** : SIMP produit des régions grises ρ ∈ [0,1] → seuillage → artefacts. Level-set = isosurface directement exploitable.
  - **Autres avantages** : AD automatique pour les sensibilités adjoint, forme faible couplée thermo-mécanique plus concise (DSL Gridap), GridapDistributed pour MPI si on monte en résolution.
  - **Coût** : migration FEM non triviale (réécriture depuis Ferrite). À traiter comme un remplacement à moyen terme, pas urgent.
  - **Court terme** : garder Ferrite SIMP. Explorer GridapTopOpt en parallèle sur un cas simple (cantilever 3D) pour valider l'intégration SDF avant de migrer.

### Usages de `profile_superformula`

`profile_superformula(m, n1, n2, n3)` génère des sections 2D arbitraires (étoiles, fleurs, superellipses). Quelques pistes d'utilisation dans le pipeline CEM — **pas pour les canaux internes** (section non-circulaire → D_h réduit → ΔP × 4, zones mortes, concentrations de contraintes) :

- [ ] **Collecteur manifold en étoile** — profil superformula centré sur l'axe avec m = n_channels branches, pour diriger naturellement le fluide vers chaque canal sans tore séparé + branches radiales. Collecteur et distribution ne font qu'un.
- [ ] **Infill à section variable** — combiner avec `sdf_adaptive_lattice` : section des barreaux du treillis pilotée par la densité topopt locale. Zones haute contrainte → croix (m=4), zones légères → cercle (m=2). Synergie directe topopt ↔ SDF.
- [ ] **Injecteurs de chambre de combustion** — orifices d'injection non-circulaires (m=3 ou m=5) pour contrôler le pattern de mélange propergols. Court sweep axial d'un profil superformula.
- [ ] **Section de tuyère non-circulaire** — section de sortie des canaux en superellipse (m=4, n1 variable) pour mieux remplir un espace rectangulaire entre parois sans coins à 90° (concentrateurs de contraintes Lamé).

### Fonctions SDF/GA sous-exploitées dans le pipeline CEM

#### `sdf_revolve`
- [ ] **Chambre à profil arbitraire** — utiliser `sdf_revolve(p, profile_fn)` pour tester des formes de chambre alternatives (parabolique, sinusoïdal) sans modifier `cem_aerospike.jl`. Le profil Angelino MOC est déjà une fonction 2D, il suffit de la passer à `sdf_revolve`.

#### `sdf_pipe_segment` (coude de tuyau)
- [ ] **Retours U entre couches HX** — remplacer les connecteurs Hermite + relaxation par des coudes `sdf_pipe_segment(p, R_bend, r_channel, π)` qui garantissent continuité de rayon et géométrie analytique propre. Moins de ΔP aux transitions.
- [ ] **Raccordements manifold → canal** — jonction analytique entre collecteur torique et canal de refroidissement.

#### `sdf_radial_gyroid`
- [ ] **Infill cylindrique** — `sdf_gyroid` cartésien découpe mal les géométries cylindriques (chambre, spike). `sdf_radial_gyroid` suit la courbure naturelle → meilleur remplissage aux bords, moins de voxels orphelins.

#### `sdf_capsule_mod` (rayon variable)
- [ ] **Évasement des ports** — canal qui passe progressivement de `r_canal` à `r_port` vers les entrées/sorties, plus propre hydrauliquement que les sphères percées actuelles.

#### `geodesic_centers`
- [ ] **Positions d'injecteurs sur dôme hémisphérique** — distribution uniforme sur sphère (plus régulière que `rotational_symmetry_centers` qui ne fait qu'un cercle). Pertinent pour la chambre annulaire.

#### `repeat_radial`
- [ ] **Canaux de chambre via répétition** — définir un seul canal hélicoïdal de référence et répliquer avec `repeat_radial(p, n_channels, Bivec3(0,0,1))` plutôt qu'une boucle dans `chamber_setup`. Le nombre de canaux devient un paramètre immédiat.

#### `bspline_pts` + `frame_at`
- [ ] **Connecteurs boustrophedon C²** — remplacer Hermite + relaxation élastique par des B-splines (`bspline_pts`) pour des chemins sans coins et dérivée seconde continue → moins de ΔP. `frame_at` permet de placer les ports avec précision à n'importe quelle position arc-length.

#### `sdf_schwartz_d` pour le HX deux-fluides
- [ ] **HX à surface minimale Schwartz D** — Schwartz D est un TPMS à deux canaux topologiquement séparés (contrairement au gyroïde, un seul canal tordu). Topologie idéale pour un échangeur deux-fluides sans septum explicite : les deux fluides sont séparés par la surface minimale elle-même.

### Robustesse du protocole Solution

- [ ] **`lazy_solid_sdf()` pour `InfillSolution`** — actuellement `InfillSolution` ne peut pas retourner de `geometry_sdf()` analytique (tout est différé au voxel). Ajouter `lazy_solid_sdf()` = SDF parent moins boîte conservatrice autour de la région infill, pour permettre la composition downstream (ManifoldProblem en aval d'InfillProblem).

## Déduplication de code

Duplications identifiées à nettoyer :

- [ ] **Interpolation trilinéaire** — `density_as_modulation` et `topopt_to_sdf_fn` dans `src/topopt/export.jl` contiennent toutes les deux la même logique d'interpolation trilinéaire sur grille 3D. Extraire en helper privé `_trilinear_ρ(ρ_grid, nx, ny, nz, p_local)`.
- [ ] **`_hx_v_from_dp` vs `pipe_sizing`** — `cem_hx.jl` contient une fonction locale qui calcule la vitesse depuis la perte de charge. `turbulent_flow.jl` a déjà `pipe_sizing` qui fait la même chose. Remplacer l'appel local par `pipe_sizing`.
- [ ] **`port_connectors` gradient FD** — le calcul de gradient par différences finies dans `port_connectors` (voxelizer.jl) est dupliqué à plusieurs endroits du codebase (harmonic_paths.jl, cem_framework.jl). Extraire en `_sdf_gradient(sdf, p, eps)` dans `ga_sdf.jl`.

## Introspection du codebase

Analyses à faire pour mieux comprendre l'état du projet :

- [ ] **Paramètres dérivables par Problem** — passer en revue chaque `solve(prob::XxxProblem)` et lister les paramètres qui pourraient être déduits automatiquement des données physiques amont. Objectif : réduire la surface d'API exposée à l'utilisateur.
- [ ] **Couverture des demos** — vérifier que chaque module majeur (CPS, boustrophedon, topopt, chambre annulaire, HX) a un exemple exécutable à jour dans `examples/`. Identifier les démos cassées ou obsolètes.
- [ ] **Cohérence du protocole CEMSolution** — vérifier que tous les types `*Solution` implémentent bien l'ensemble du protocole (`geometry_sdf`, `bbox`, `entry_sdf`, `exit_sdf`, `port_positions`, `port_exits`, `channel_radius`, `remaining_solid`, `base_solid`, `physics`). Plusieurs délèguent silencieusement à `nothing` sans que ce soit documenté.
- [ ] **`repeat_radial` pour canaux** — item à reconsidérer : `repeat_radial` plie l'espace SDF, il ne génère pas des `Vector{Vec3}` attendus par CPS. L'idée de répliquer les canaux est bonne mais nécessite une approche différente (générer les chemins par rotation explicite, pas par fold SDF).
