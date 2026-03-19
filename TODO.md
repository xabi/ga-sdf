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

- [ ] Porter `bicone_full` vers un vrai spike — géométrie réaliste (profil aérodynamique, paroi d'épaisseur variable, entrée/sortie refroidissement correctes)

## Manifold

- [x] Collecteur annulaire (`:annular`) — tore + branches radiales vers chaque port
- [ ] Étudier d'autres formes de collecteur — dôme aplati, superellipsoïde, collecteur adaptatif
