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
- [x] `aerospike_engine.jl` — **Aérospike toroïdal bi-régénératif supercritique intégralement refroidi à cœur évidé (Prandtl-Meyer + LPBF `-Z`)** : contour exact d’Angelino tronqué à `42 %` (`ε=10, Me=3,28, Isp=333 s`) + lèvre de carénage inclinée sur la ligne sonique d’Angelino (`100,1 % A_t`), **double refroidissement cryogénique faisable jusqu’à la pointe tronquée** (`cryo_props` CoolProp, Bartz local complet avec σ et facteur mouillé hélicoïdal `cos β = ds/dl`) : boucle CH₄ *split-flow* équilibrée par Kirchhoff sur 100 % du *spike* + culot (`6,8 MPa`, `6` haubans tubulaires `41°` → tore de séparation `z = −14 mm` → **48 canaux hauts** `68°→28°` à `881 K` + **32 canaux bas** `58°→20°` jusqu’à `z_tip` à `885 K` → cavité d’impact de pointe → `6` remontées verticales dans les nervures, `ΔP = 1,12 MPa`) + boucle LOX 1-passe montante dans le carénage (`6,8 MPa`, `12` descentes froides externes → tore de lèvre sonique → `48` canaux hélicoïdaux `65°→15°`, `T_cowl = 856 K`, `ΔP = 1,41 MPa`) → plénums V-vault `47°` → 18 éléments coaxiaux ; **6 baies d’allègement auto-porteuses pleine hauteur** (`28,0 kg` CuCrZr, dépoudrage prouvé), **`1,8 %` de porte-à-faux `> 45°` / `0,8 %` `> 60°`** (EOS M290 `242 × 234 × 262 mm`) et flood-fill 3D zéro fuite / zéro bypass (`48/48` + `32/32` + `6/6` + `48/48` ouverts)
- [ ] **Conduction 3D / effet d’ailette & détérioration supercritique sur l’aérospike** : ajouter une correction de propriété de film supercritique `(ρ_w/ρ_b)` (Jackson-Hall) et vérifier la conduction 2D/3D dans la paroi entre canaux et sur les `~4 mm` de pointe de lèvre sonique.
- [ ] **CH₄ réel dans `regen_nozzle` / `rocket_engine`** : ils utilisent encore `fluid(:ln2)` (azote liquide) comme substitut.
- [x] **Validation CFD externe (OpenFOAM `v2406`)** : scripts reproductibles + Docker dans [`validation/openfoam/`](validation/openfoam/README.md) — aérospike supersonique 2D axisymétrique (`rhoCentralFoam`, `k-ω SST` : détection et validation du correctif de lèvre inclinée Angelino, `F = 8 850 N` / `Isp = 286,1 s` à altitude nominale, auto-adaptation niveau mer) + gyroïde 5 kW body-fitted (`snappyHexMesh` + `simpleFoam` : accord laminaire `1–3 %` à `Re = 105`, pertes turbulentes `3,6–5,9 kPa`)
- [ ] **CFD immergée 100 % Julia + GPU (`WaterLily.jl` BDIM)** : prototype isolé dans `validation/waterlily/` (hors `Project.toml` principal) pour passer directement nos SDF (`sdf_gyroid`, rouet tournant `sdf(x, t)` de la pompe centrifuge, injecteur swirl) en ordre 2 sans escalier ni `cyclicAMI` (idéal sur GPU Colab à `128³–256³`)
- [ ] **Validation FEA externe (CalculiX)** : couplage thermo-mécanique sur les géométries `.stl`/`.vtu` exportées (contraintes pression + gradients thermiques sur la tuyère / l’aérospike)

## Workflow & Qualité

- [x] Suite de tests automatisée (`Pkg.test()` avec `test/runtests.jl`)
- [x] **Vérification de porte-à-faux (overhang DFM)** (`src/dfm.jl` : `analyze_overhang`, `find_best_build_orientation`, `check_build_volume`, `export_overhang_vtk` avec champs scalaires ParaView)
- [x] **Moteur monolithique 100 % auto-porteur LPBF** : convergent `41,5°`, voûte conique imbriquée `46°` (face chaude + plénum Fuel + cloison), dôme LOX ogive `47°`, coiffes swirl coniques, brides chanfreinées `48°` et tore/port en goutte d’eau posés sur plateau (`> 45°` : `12,2 % → 0,2 %`, `> 60°` : `9,0 % → 0,1 %`, compatible EOS M290)
