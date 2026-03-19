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

- [ ] Étudier [Ferrite.jl](https://github.com/Ferrite-FEM/Ferrite.jl) — librairie FEM Julia moderne (maillages, éléments finis, assemblage) ; candidat idéal comme backend pour l'optim topo
- [ ] Analyser [TopOpt.jl](https://github.com/JuliaTopOpt/TopOpt.jl) — voir comment il utilise une ancienne version de Ferrite, identifier les blocages de mise à jour et les fonctionnalités utiles
- [ ] Décider : faire avancer `TopOpt.jl` (mise à jour Ferrite + PRs) ou démarrer un projet similaire from scratch avec Ferrite.jl actuel
- [ ] Si nouveau projet : implémenter SIMP de base sur maillage hex avec Ferrite, couplé au pipeline SDF existant (density field → SDF via marching cubes)

## Manifold

- [x] Collecteur annulaire (`:annular`) — tore + branches radiales vers chaque port
- [x] Topologie `:dome` — superellipsoïde aplati (grand rayon XY, petit Z, e1/e2/aspect configurables)
- [ ] Étudier d'autres formes de collecteur — collecteur adaptatif
