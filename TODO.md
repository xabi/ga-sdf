# TODO — ga-sdf

## Noyau géométrique (`SparseGrid` + `Lattice`)

- [x] Stockage block-sparse `16³` avec `bg_blocks` (`src/sparse_grid.jl`)
- [x] Booléens complets en sparse : `sparse_union!`, `sparse_intersect!`, `sparse_subtract!`, `sparse_smooth_union!`, `sparse_negate!`
- [x] Re-distanciation Eikonal 3D narrow-band (`sparse_redistance!`) + morphologie (`sparse_offset`, `sparse_shell`, `sparse_fillet`, `sparse_round`, `sparse_smooth`)
- [x] Primitif `Lattice` de premier rang (sphères + poutres coniques exactes rasterisées en `SparseGrid`)
- [x] Export STL binaire rapide + **`.3mf` natif multi-corps/couleurs/mm** (`export_3mf`, `weld_mesh`, ZIP/DEFLATE via `Zlib_jll`, ~5,6× plus léger que STL) + `.vtu` ParaView (`src/mesh_export.jl`)
- [ ] **Requêtes surface sur `SparseGrid`** : `sparse_closest_point`, `sparse_raycast`, estimation d’aire de surface

## Modèles d’ingénierie couplés (`src/models/`)

- [x] `compact_hx.jl` — Échangeur compact TPMS (`Schwartz-D` / `Gyroid`) + flood-fill zéro fuite
- [x] `swirl_injector.jl` — Tête d’injecteur fusée bi-ergol à tourbillon coaxial + flood-fill zéro fuite interne
- [x] `regen_nozzle.jl` — Tuyère fusée Rao à 28 canaux hélicoïdaux régénératifs + flood-fill 100 % canaux ouverts
- [x] `rocket_engine.jl` — **Moteur-fusée Methalox monolithique complet** (`regen_nozzle` + `swirl_injector` couplés : transfert régénératif direct 28 canaux → plénum Fuel, flood-fill bout-en-bout zéro fuite)
- [x] `centrifugal_pump.jl` — **Pompe centrifuge cryo électrique (*e-pump*)** : inducteur hélicoïdal 3 pales + rouet 7+7 aubes PGA + volute spirale `Lattice`/`sparse_offset` + bride moteur brushless + vérif 3D 0,0 mm³ collision rotor/stator
- [x] `propulsion_assembly.jl` — **Assemblage complet 10 kN Methalox à pompes électriques (*powerpack* PGA `SE(3)`)** : moteur central + pompe LOX + pompe CH₄ placés par `Motor`/`PortFrame` + 2 moteurs brushless à ailettes + 2 conduites cryo 3D courbées (`route_se3_duct` / `slerp_se3`) + treillis `Lattice` + vérif 3D bout-en-bout zéro fuite & 0,0 mm³ collision
- [x] **Décimation QEM C++** (`scripts/decimate.py` + wrapper Julia `decimate_stl` via `uv` + `fast-simplification`, ~30–45× de réduction sur les STL haute résolution)
- [x] `aerospike_engine.jl` — **Aérospike toroïdal bi-régénératif (Prandtl-Meyer + LPBF `-Z`)** : contour exact d’Angelino tronqué à `42 %` (`ε=10, Me=3,28, Isp=333 s`) + lèvre de carénage inclinée sur la ligne sonique d’Angelino (audit de section minimale : `100,1 % A_t`, aucun étranglement amont), **double refroidissement cryogénique** : boucle CH₄ sur le *spike* interne (`24` canaux hélicoïdaux) + boucle LOX en épingle 2 passes dans le carénage externe et la lèvre sonique (`24+24 = 48` canaux + tore de retournement de lèvre) → plénums V-vault `47°` → 18 éléments coaxiaux, 6 poches ventilées, **`1,3 %` de porte-à-faux `> 45°` / `0,5 %` `> 60°`** (EOS M290) et flood-fill 3D zéro fuite / zéro bypass (`24/24` + `48/48` canaux ouverts)
- [ ] **Refroidissement de l’aérospike non faisable** (calcul pas à pas, propriétés réelles) : à `~4,3 MPa` le CH₄ et le LOX atteignent la saturation avant la sortie, et la paroi du bec atteint `1 121 K`. En supercritique (8 MPa), la paroi du *spike* dépasse `1 700 K` près du col et ΔP atteint 2–3 MPa. Pistes : canaux plus petits et plus nombreux au col, paroi chaude plus fine, pression de refroidissement, ne pas refroidir la partie tronquée du *spike*, puis calcul de conduction sur la géométrie voxel réelle (effet d’ailette).
- [ ] **CH₄ réel dans `regen_nozzle` / `rocket_engine`** : ils utilisent encore `fluid(:ln2)` (azote liquide) comme substitut.
- [ ] **Validation CFD / FEA externe** : pipeline propre `.stl`/`.vtu` → OpenFOAM ou CalculiX sur les cavités fluides extraites

## Workflow & Qualité

- [x] Suite de tests automatisée (`Pkg.test()` avec `test/runtests.jl`)
- [x] **Vérification de porte-à-faux (overhang DFM)** (`src/dfm.jl` : `analyze_overhang`, `find_best_build_orientation`, `check_build_volume`, `export_overhang_vtk` avec champs scalaires ParaView)
- [x] **Moteur monolithique 100 % auto-porteur LPBF** : convergent `41,5°`, voûte conique imbriquée `46°` (face chaude + plénum Fuel + cloison), dôme LOX ogive `47°`, coiffes swirl coniques, brides chanfreinées `48°` et tore/port en goutte d’eau posés sur plateau (`> 45°` : `12,2 % → 0,2 %`, `> 60°` : `9,0 % → 0,1 %`, compatible EOS M290)
