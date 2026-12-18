# TODO — ga-sdf

## Noyau géométrique (`SparseGrid` + `Lattice`)

- [x] Stockage block-sparse `16³` avec `bg_blocks` (`src/sparse_grid.jl`)
- [x] Booléens complets en sparse : `sparse_union!`, `sparse_intersect!`, `sparse_subtract!`, `sparse_smooth_union!`, `sparse_negate!`
- [x] Re-distanciation Eikonal 3D narrow-band (`sparse_redistance!`) + morphologie (`sparse_offset`, `sparse_shell`, `sparse_fillet`, `sparse_round`, `sparse_smooth`)
- [x] Primitif `Lattice` de premier rang (sphères + poutres coniques exactes rasterisées en `SparseGrid`)
- [x] Export STL binaire rapide + `.vtu` ParaView (`src/mesh_export.jl`)
- [ ] **Requêtes surface sur `SparseGrid`** : `sparse_closest_point`, `sparse_raycast`, estimation d’aire de surface
- [ ] **Déduplication sommets / décimation optionnelle** en sortie de `_isosurface_sparse` (maillages plus compacts pour slicers et viewers WebGL)
- [ ] **Export `.3mf` natif** (plus léger que STL, supporte unités mm et multi-corps)

## Modèles d’ingénierie couplés (`src/models/`)

- [x] `compact_hx.jl` — Échangeur compact TPMS (`Schwartz-D` / `Gyroid`) + flood-fill zéro fuite
- [x] `swirl_injector.jl` — Tête d’injecteur fusée bi-ergol à tourbillon coaxial + flood-fill zéro fuite interne
- [x] `regen_nozzle.jl` — Tuyère fusée Rao à 28 canaux hélicoïdaux régénératifs + flood-fill 100 % canaux ouverts
- [x] `rocket_engine.jl` — **Moteur-fusée Methalox monolithique complet** (`regen_nozzle` + `swirl_injector` couplés : transfert régénératif direct 28 canaux → plénum Fuel, flood-fill bout-en-bout zéro fuite)
- [x] `centrifugal_pump.jl` — **Pompe centrifuge cryo électrique (*e-pump*)** : inducteur hélicoïdal 3 pales + rouet 7+7 aubes PGA + volute spirale `Lattice`/`sparse_offset` + bride moteur brushless + vérif 3D 0,0 mm³ collision rotor/stator
- [x] **Décimation QEM C++** (`scripts/decimate.py` + wrapper Julia `decimate_stl` via `uv` + `fast-simplification`, ~30–45× de réduction sur les STL haute résolution)
- [ ] **Aérospike régénératif v2** : réécrire le spike à ailettes hélicoïdales directement sur le nouveau noyau `SparseGrid` + `Lattice` (sans CEM)
- [ ] **Validation CFD / FEA externe** : pipeline propre `.stl`/`.vtu` → OpenFOAM ou CalculiX sur les cavités fluides extraites

## Workflow & Qualité

- [x] Suite de tests automatisée (`Pkg.test()` avec `test/runtests.jl`)
- [ ] **Vérification de porte-à-faux (overhang DFM)** directement sur les normales extraites de `SparseGrid` (alerte angle > 45° pour impression LPBF)
