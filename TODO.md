# TODO — ga-sdf

## 🥇 Échangeur gyroïde de 5 kW — [dimensionnement et validation](docs/validation_hx.md)

- [x] **Rétroaction géométrique.** Réinjecter la porosité et les surfaces mesurées sur la cellule TPMS dans le dimensionnement.
- [x] **Dimensionnement hydraulique par LBM.** Utiliser les pertes de charge simulées dans les deux circuits pour redimensionner le cœur (`friction=:lbm`).
- [x] **Boucle thermo-hydraulique.** Coupler convection et pertes de charge dans [`solve_compact_hx`](src/models/compact_hx_feedback.jl) avec `thermal=:periodic`, puis vérifier la continuité et la séparation des circuits.
- [x] **Comparaison expérimentale.** Comparer les prédictions aux [mesures de Dutkowski et al.](validation/dutkowski_2025/README.md) à géométrie imposée, sans ajuster les coefficients.
- [x] **Référence OpenFOAM conforme 1:1 sur le cœur de 141 cm³.** Maillage périodique 1:1 (`type cyclic;` + `type uniformJump;`, fuite `cyclicAMI` éliminée, bilan `phi` `≤ 21 ppm` sur `L3` / `≤ 98 ppm` sur `L4` en stationnaire et `< 1 ppm` en instationnaire), essai stationnaire `L4` froid (`1,63M` cell., `99,83 %` aire à `y+ ≤ 1`, `kOmegaSST` `nut/nu ≈ 0`, indication `h = 12 109 W/(m²·K)` soit `−11,4 %` vs `L3` sur itérations `simpleFoam` non convergées), puis `pimpleFoam` laminaire 30 FT sur `L3` ([CHECKS.md](validation/openfoam/gyroid/CHECKS.md)) : froid `h = 14 597 ± 115 W/(m²·K)`, `Δp_circuit = 2 271 ± 64 Pa` ; chaud `h = 19 236 ± 175 W/(m²·K)`, `Δp_circuit = 2 406–2 721 Pa` (intermittence W1/W2 ; `±` = erreur statistique seule) ; puissance exploratoire modèle global `10 898 W` (marge `× 0,34` sur `h` avant de rater 5 kW ; `y+ > 1` sur `L3` reste en échec).
- [ ] **Convergence thermique en maillage.** Sur le cœur de 141,0 cm³, la LBM instationnaire varie encore de +8,6 % entre 64³ et 80³ (`h_froid` 8 543 / 10 463 / 11 735) et `L3` OpenFOAM garde `y+ > 1`. À reporter sur le **candidat compact** issu de la recherche de volume minimal (plutôt que de lancer `L4` instationnaire sur 141 cm³ déjà à 2,2× la cible).
- [ ] **Validation indépendante des pertes de charge.** Comparer la simulation à des mesures physiques sur le cœur seul pour isoler les pertes des raccords et des collecteurs (`Δp_cœur` vs forfait `1,25 ρ v²`).
- [ ] **Recherche du volume minimal.** Explorer plusieurs points de départ sous contraintes fixées (budget `25 kPa` par circuit, **présélection avec décote `× 0,7` sur `h` 1D**, géométrie mesurée et `Δp` LBM directe, sans calage sur l’unique point OpenFOAM ni règle de trois sur 10,9 kW), puis **valider le meilleur candidat par CFD instationnaire avec `h` CFD `× 0,7`**. Deux recherches antérieures à 32³ avaient trouvé 141,0 et 129,9 cm³.

## Pistes à reprendre après la validation de l’échangeur

- [ ] 🥈 **Généraliser la boucle de conception couplée.** Comparer [la boucle de l’échangeur](src/models/compact_hx_feedback.jl) à un deuxième modèle pour identifier les étapes communes entre proposition, construction, mesure, simulation et révision de la géométrie. Mutualiser progressivement l’historique des itérations, le suivi des contraintes et les indicateurs de convergence et de validation.
- [ ] 🥉 **Associer des champs physiques à la grille voxel.** Représenter des champs scalaires (température, pression, épaisseur) et vectoriels (vitesse) dans le même repère que `SparseGrid`. Tester sur l’échangeur comment un champ de température peut guider une modification locale de la géométrie, puis en mesurer l’effet par une nouvelle simulation.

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
- [x] `regen_nozzle.jl` — Tuyère fusée Rao à 53 canaux hélicoïdaux régénératifs + flood-fill 100 % canaux ouverts
- [x] `rocket_engine.jl` — **Moteur-fusée Methalox monolithique complet** (`regen_nozzle` + `swirl_injector` couplés : transfert régénératif direct 53 canaux → plénum Fuel, flood-fill bout-en-bout zéro fuite)
- [x] `centrifugal_pump.jl` — **Pompe centrifuge cryo électrique (*e-pump*)** : inducteur hélicoïdal 3 pales + rouet 7+7 aubes PGA + volute spirale `Lattice`/`sparse_offset` + bride moteur brushless + vérif 3D 0,0 mm³ collision rotor/stator
- [x] `propulsion_assembly.jl` — **Assemblage complet 10 kN Methalox à pompes électriques (*powerpack* PGA `SE(3)`)** : moteur central + pompe LOX + pompe CH₄ placés par `Motor`/`PortFrame` + 2 moteurs brushless à ailettes + 2 conduites cryo 3D courbées (`route_se3_duct` / `slerp_se3`) + treillis `Lattice` + vérif 3D bout-en-bout zéro fuite & 0,0 mm³ collision
- [x] **Décimation QEM C++** (`scripts/decimate.py` + wrapper Julia `decimate_stl` via `uv` + `fast-simplification`, ~30–45× de réduction sur les STL haute résolution)
- [x] `aerospike_engine.jl` — **Aérospike toroïdal bi-régénératif supercritique intégralement refroidi à cœur évidé (Prandtl-Meyer + LPBF `-Z`)** : contour exact d’Angelino tronqué à `42 %` (`ε=10, Me=3,28, Isp=333 s`) + lèvre de carénage inclinée sur la ligne sonique d’Angelino (`100,1 % A_t`), **double refroidissement cryogénique faisable jusqu’à la pointe tronquée** (`cryo_props` CoolProp, Bartz local complet avec σ et facteur mouillé hélicoïdal `cos β = ds/dl`) : boucle CH₄ *split-flow* équilibrée par Kirchhoff sur 100 % du *spike* + culot (`9 MPa`, `6` haubans tubulaires `41°` → tore de séparation `z = −14 mm` → **48 canaux hauts** `73°→32°` à `862 K` + **32 canaux bas** `62°→24°` jusqu’à `z_tip` à `865 K` → cavité d’impact de pointe → `6` remontées verticales dans les nervures, `ΔP = 1,41 MPa`) + boucle LOX 1-passe montante dans le carénage (`9 MPa`, `12` descentes froides externes → tore de lèvre sonique → `48` canaux hélicoïdaux `62°→15°`, `T_cowl = 814 K`, `ΔP = 1,52 MPa`) → plénums V-vault `47°` → 18 éléments coaxiaux ; **6 baies d’allègement auto-porteuses pleine hauteur** (`28,1 kg` CuCrZr, dépoudrage prouvé), **`1,9 %` de porte-à-faux `> 45°` / `0,9 %` `> 60°`** (EOS M290 `242 × 234 × 262 mm`) et flood-fill 3D zéro fuite / zéro bypass (`48/48` + `32/32` + `6/6` + `48/48` ouverts)
- [ ] **Conduction 3D / effet d’ailette & détérioration supercritique sur l’aérospike** : ajouter une correction de propriété de film supercritique `(ρ_w/ρ_b)` (Jackson-Hall) et vérifier la conduction 2D/3D dans la paroi entre canaux et sur les `~4 mm` de pointe de lèvre sonique.
- [x] **CH₄ réel dans `regen_nozzle` / `rocket_engine`** : marche pas à pas avec `cryo_props`, alimentation supercritique à 6 MPa, injecteur dimensionné sur le CH₄ chaud sortant de la chemise.
- [ ] **Étranglement CH₄ avant l’injecteur** : dimensionner et modéliser la restriction qui dissipe l’excès de pression en sortie de chemise (`dp_fuel_trim_Pa`, environ 1,9 MPa).
- [x] **Accélération du fluide dans les boucles de l’aérospike** : prise en compte, avec la conduction méridienne et une section de gaz continue au col. L’ancien dessin à 6,8 MPa ne tenait plus (`1 001 K`, `ΔP` CH₄ `2,18 MPa`, LOX à la pression critique) ; canaux redimensionnés à 9 MPa.
- [x] **Injecteur de l’aérospike avec les ergols chauds** : 18 éléments coaxiaux gaz/gaz dimensionnés sur l’état réel après détente isenthalpique (O₂ `181 K`, `92 kg/m³` ; CH₄ `429 K`, `15,7 kg/m³`). Alésage O₂ `r = 2,37 mm`, espace annulaire CH₄ `0,73 mm`, `ΔP = 600 / 450 kPa`. L’ancien alésage de `1,5 mm` aurait demandé environ `3,8 MPa`.
- [ ] **Étranglement des deux boucles de l’aérospike avant l’injecteur** : modéliser les restrictions qui dissipent `3,88 MPa` (O₂) et `4,14 MPa` (CH₄) en sortie de chemise (`dp_ox_trim_Pa`, `dp_fuel_trim_Pa`). Premier ordre de grandeur, en régime sonique avec `Cd = 0,7` : rétrécir la sortie des 48 canaux O₂ à `r ≈ 0,92 mm`, des 48 canaux CH₄ hauts à `0,70 mm` et des 6 remontées à `1,11 mm`.
- [x] **Validation CFD externe (OpenFOAM `v2406`)** : scripts reproductibles + Docker dans [`validation/openfoam/`](validation/openfoam/README.md) — aérospike supersonique 2D axisymétrique (`rhoCentralFoam`, `k-ω SST` : détection et validation du correctif de lèvre inclinée Angelino, `F = 8 850 N` / `Isp = 286,1 s` à altitude nominale, auto-adaptation niveau mer) + gyroïde 5 kW body-fitted (`snappyHexMesh` + `simpleFoam` : accord laminaire `1–3 %` à `Re = 105`, pertes turbulentes `3,6–5,9 kPa`)
- [x] **Prototype hydraulique WaterLily sur CPU.** [Comparer les deux circuits du gyroïde à 48³](validation/waterlily/README.md) à la LBM. Écarts sur les pertes de charge de −7,0 % côté chaud et +1,1 % côté froid.
- [x] **WaterLily à 64³ et 80³ sur RX 6400.** [Comparer les pertes à la LBM](validation/waterlily/results/comparison_64.csv) à 64³ (−9,8 % chaud, +3,0 % froid) et [à 80³](validation/waterlily/results/comparison_80.csv) (−8,9 % chaud, −0,5 % froid) sur les deux circuits, et chronométrer le démarrage sur CPU et GPU.
- [ ] **CFD immergée avec WaterLily.** Étudier l’écart côté chaud et tester le couplage thermique. Étudier ensuite les SDF du rouet tournant et de l’injecteur swirl sur GPU Colab à 128³–256³.
- [ ] **Validation FEA externe (CalculiX)** : couplage thermo-mécanique sur les géométries `.stl`/`.vtu` exportées (contraintes pression + gradients thermiques sur la tuyère / l’aérospike)

## Workflow & Qualité

- [x] Suite de tests automatisée (`Pkg.test()` avec `test/runtests.jl`)
- [x] **Vérification de porte-à-faux (overhang DFM)** (`src/dfm.jl` : `analyze_overhang`, `find_best_build_orientation`, `check_build_volume`, `export_overhang_vtk` avec champs scalaires ParaView)
- [x] **Moteur monolithique 100 % auto-porteur LPBF** : convergent `41,5°`, voûte conique imbriquée `46°` (face chaude + plénum Fuel + cloison), dôme LOX ogive `47°`, coiffes swirl coniques, brides chanfreinées `48°` et tore/port en goutte d’eau posés sur plateau (`> 45°` : `12,2 % → 0,2 %`, `> 60°` : `9,0 % → 0,1 %`, compatible EOS M290)
