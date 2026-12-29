# Flux thermique sous la lèvre émoussée et le collecteur LOX — OpenFOAM 2D (`aerospike_rim/`)

Étude CFD compressible 2D axisymétrique (`rhoCentralFoam`, `k-ω SST`, gaz parfait non réactif) du flux convectif sur la lèvre sonique émoussée et la face inférieure du collecteur LOX externe de l’aérospike `20 bar` (`AerospikeSpec()` sur `master`).

> **Lecture rapide** : seul le cas haute altitude (`2 kPa`, domaine élargi `R_far = 580 mm`) converge proprement (`0,1 %` du flux Bartz sur le collecteur, `1,7 %` sur le nez de `4 mm`). Les cas `25 kPa` et `101 kPa` plantent dans le sillage lointain avant le régime établi et ne donnent qu’une tendance décroissante non réactive (`1–2 %` Bartz). **L’hypothèse prudente `rim_plume = 0,25` reste inchangée dans `src/models/aerospike_thermal_3d.jl`** : sans postcombustion (`CO/H₂ + air`) ni rayonnement, le cas sol non réactif est une borne basse, pas une mesure. Cette étude ne calibre pas non plus le `Cd` des orifices O₂ imprimés (essai à froid requis).

![Profil radial du flux thermique le long de la lèvre émoussée et du collecteur LOX](rim_plume_3regimes.png)

*Profil radial instantané de `q'' / q_Bartz(z=0, 400 K)` le long du plan inférieur `z = −5,5 mm` au dernier instant reconstruit : `t = 1,23 ms` (convergé) pour `highalt_2kPa`, `t = 0,50 ms` (non convergé) pour `design_25kPa`, `t = 1,00 ms` (non convergé) pour `sealevel_101kPa`.*

---

## 1. Géométrie et protocole numérique

- **Géométrie exacte `20 bar` (`gen_case.jl` via `GaSdf.size_aerospike_engine`)** :
  - Pointe avec arc circulaire `C¹` inscrit au col (`R_f = 4,0 mm`), carénage interne incliné Angelino (`R_e = 95,58 mm`), section géométrique au col maillée à `2 869,8 mm²` (`0,00 %` d’écart au 1D).
  - Jupe verticale interne de la lèvre émoussée `cowlLipInnerWall` (`r = R_e`, `z ∈ [−5,5 ; 0] mm`).
  - Nez inférieur de la lèvre `cowlLipNoseWall` (`z = −5,5 mm`, `r ∈ [R_e ; R_e + 4 mm]`, largeur `4,0 mm`).
  - Face inférieure du collecteur LOX `cowlCollectorRimWall` (`z = −5,5 mm`, `r ∈ [R_e + 4 ; 118,94] mm`, largeur `19,4 mm`).
  - Boîtier externe du collecteur et cône LPBF `47°` `cowlOuterWall`.
- **Maillage `blockMesh` (niveau `coarse`)** : coin axisymétrique de `5°` en **13 blocs** conformes avec `polyLine` (`6 404` cellules pour `R_far = 400 mm`, `7 052` cellules pour `R_far = 580 mm`, `X_far = 460 mm`, étirement aval réduit `gx_wake = 3,5`).
- **Solveur & physique** : `rhoCentralFoam` (Docker `opencfd/openfoam-run:2406`, 4 cœurs MPI), `k-ω SST`, fonction de paroi thermique `compressible::alphatJayatillekeWallFunction`, schéma d’énergie `div(phi, e) Gauss limitedLinear 1`, `maxCo = 0,25`. Gaz parfait non réactif aux constantes `master` (`p_c = 20 bar`, `T_c = 3 550 K`, `γ = 1,20`, `M = 20,0 g/mol`, `Cp = 2 494 J/(kg·K)`). Parois isothermes : `T_wall = 600 K` sur la chambre/pointe/carénage, `T_rim = 400 K` sur le nez et le rebord du collecteur ; air ambiant à `300 K`.
- **Critère d’arrêt** : stabilité à `±5 %` du flux intégré sur `cowlCollectorRimWall` sur la fenêtre glissante des `0,30 ms` précédentes (après `t ≥ 0,80 ms`), avec coupe-circuit dur par cas (`25 min` à `25` et `101 kPa`, `40 min` à `2 kPa`).

---

## 2. Résultats sur les trois régimes d’altitude

Références Bartz au col (`z = 0`) : `q_lip(600 K) = 30,46 MW/m²`, `q_rim_ref(400 K) = 33,76 MW/m²`.
Les puissances `Q_360` (extrapolées sur `360°`) et les flux moyens `q_avg` sont moyennés sur la fenêtre finale de `0,30 ms` de `wallHeatFlux.dat` ; les valeurs `y⁺` sont relevées au dernier instant reconstruit.

| Cas | `p_amb` (`R_far`) | Mailles / durée | Statut (`t_fin`) | `ṁ` col [kg/s] | `cowlLipInnerWall` (`5,5 mm`) | `cowlLipNoseWall` (`4 mm`) | `cowlCollectorRimWall` (`19,4 mm`) | `y⁺` rebord (min/moy/max) |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| **`highalt_2kPa`** | `2,00 kPa` (`580 mm`) | `7 052` / `8 min` | **CONVERGÉ** (`1,226 ms`, `±4,68 %`) | `3,32 ± 0,02` | `11,1 ± 0,1 kW` (`3,36 MW/m²`, `10,0 %` Bartz) | `1,4 ± 0,0 kW` (`0,59 MW/m²`, `1,7 %` Bartz, pic `6,9 %`) | **`0,4 ± 0,0 kW`** (`0,03 MW/m²`, **`0,1 %` Bartz**, pic `0,7 %`) | `1,0 / 1,7 / 2,0` |
| **`design_25kPa`** | `25,07 kPa` (`400 mm`) | `6 404` / `4 min` | **Plantage** (`0,658 ms`, non convergé) | `3,24 ± 0,06` | `11,2 ± 1,4 kW` (`3,39 MW/m²`, `10,0 %` Bartz) | `1,9 ± 0,2 kW` (`0,77 MW/m²`, `2,3 %` Bartz) | `6,1 ± 1,6 kW` (`0,46 MW/m²`, `1,3 %` Bartz ; `3,9 kW / 0,9 %` à `0,655 ms`) | `12,9 / 15,7 / 21,1` |
| **`sealevel_101kPa`** | `101,33 kPa` (`400 mm`) | `6 404` / `6,5 min` | **Plantage** (`1,111 ms`, non convergé) | `3,31 ± 0,02` | `11,2 ± 0,1 kW` (`3,39 MW/m²`, `10,0 %` Bartz) | `2,9 ± 0,6 kW` (`1,18 MW/m²`, `3,5 %` Bartz) | `9,1 ± 2,8 kW` (`0,68 MW/m²`, `2,0 %` Bartz ; `5,1 kW / 1,1 %` à `1,104 ms`) | `30,8 / 47,1 / 58,0` |

### Sondes à `2 mm` sous le rebord (moyenne sur la seconde moitié du calcul)

| Cas | `nose+2mm` | `rim_in` | `rim_mid` | `rim_out` | `rim_15mm` |
|---|---:|---:|---:|---:|---:|
| **`highalt_2kPa`** | `1 267 K` / `2 466 m/s` | `1 130 K` / `840 m/s` | `482 K` / `81 m/s` | `338 K` / `57 m/s` | `1 018 K` / `2 996 m/s` |
| **`design_25kPa`** *(transitoire)* | `1 450 K` / `283 m/s` | `1 010 K` / `128 m/s` | `968 K` / `109 m/s` | `887 K` / `48 m/s` | `1 157 K` / `90 m/s` |
| **`sealevel_101kPa`** *(transitoire)* | `993 K` / `121 m/s` | `888 K` / `81 m/s` | `832 K` / `33 m/s` | `762 K` / `70 m/s` | `680 K` / `107 m/s` |

### Comportement physique à haute altitude (`2 kPa`, cas convergé)

- **Panache contenu dans le domaine** : la frontière du jet atteint au plus `r_max = 498,2 mm < R_far = 580 mm` ; au-delà de `r = 500 mm`, `T ≤ 370,1 K` et `Ma ≤ 0,374`.
- **Détente de Prandtl-Meyer et décollement** : la frontière du jet ne dévie que de `~30° ≪ 90°` autour du coin. Le gaz se détend le long du nez de `4 mm` (`p : 14,8 kPa → 279 Pa`, vitesse radiale jusqu’à `1 004 m/s`) puis décolle à `r ≈ 101 mm`, laissant sous le collecteur une poche raréfiée (`1,0–1,6 kPa`, `440–668 K`, `Ur = −50..−90 m/s`) qui ne transmet que `0,41 kW` (`0,1 %` Bartz). La paroi externe `cowlOuterWall` (`600 K`) cède même `0,8 kW` à l’air ambiant (`300 K`).

---

## 3. Contrôles de cohérence et diagnostic des plantages

### Débit au col (`+8,2 %` par rapport au 1D)

- Le débit conservatif mesuré dans le plan du col (`massFlowThroat = sum(phi) × 72` sur `throatFaces` à `x = 0,0`, `A = 5 890 mm²`, `Ma = 1,3–1,6`) vaut **`3,315 ± 0,02 kg/s`** à `2` et `101 kPa` (en accord à `0,03 %` avec l’entrée `3,314 kg/s`), contre `3,064 kg/s` en 1D isentropique (`+8,2 %`).
- **Origine vérifiée** : les parois isothermes de chambre à `600 K` retirent de l’enthalpie totale en amont du col (`T₀` passe de `3 550 K` à `~3 200 K`), ce qui explique `+4,8 %` (`3,211 kg/s`) en `1/√T₀`. C’est un **artefact du calcul isotherme**, pas une perte réelle du moteur (en fonctionnement régénératif, cette chaleur revient en chambre avec les ergols). Les `+3,2 %` résiduels proviennent de la hausse locale de `p₀` (`21,1–21,8 bar`, effet Rayleigh) près du coin refroidi du carénage et de la discrétisation grossière (`16` mailles dans le col).

### Flux interne sur `cowlWall` près de la lèvre (`z ∈ [0 ; 5] mm`)

- OpenFOAM donne `40,9–41,3 MW/m²` (avec `y⁺ = 64–342`), soit `+35 %` au-dessus de Bartz (`30,46 MW/m²`).
- Une part de `+10,9 %` vient du `Cp` gaz parfait (`2 494` vs `2 250 J/(kg·K)` dans `AerospikeSpec`) ; les **`~+22 %` restants sont inexpliqués** (loi de paroi à fort `y⁺`, turbulence `k-ω SST` au col). C’est pourquoi le tableau rapporte à la fois le ratio `/Bartz` et le ratio interne `/CFD_lip` (`0,1 %` à `2 kPa`, `1,1 %` à `25 kPa`, `1,7 %` à `101 kPa` sur le rebord).

### Diagnostic des plantages à `25 kPa` et `101 kPa`

- Les deux cas divergent par le même scénario exact en 5 pas de temps dans `log.solve` :
  `Co_max : 0,250 → 0,27–0,30 → 0,87–0,99 → 77,7–77,9 → 234–655 → Negative initial temperature T0` (`−1,99e12` sur le rang `3` à `25 kPa`, `−5,14e14` sur le rang `2` à `101 kPa`).
- Le flux explicite de Kurganov diverge en vitesse/Courant alors que les résidus linéaires sont encore à `10⁻⁶` ; `k` et `ω` sautent ensuite d’un facteur `1 000×`, puis l’énergie interne `e = E − ½|U|²` devient négative.
- Le rang en cause couvre le sillage lointain / couche de cisaillement externe (`x ∈ [130 ; 460] mm, r ∈ [83 ; 400] mm` à `25 kPa` ; `x ∈ [73 ; 460] mm, r ∈ [108 ; 400] mm` à `101 kPa`), où transite le tourbillon de démarrage (`k_max = 1,7–4,4e5 m²/s²`, `Ux = −303 / −399 m/s`), sans aucun reflux sur la sortie au dernier instant sauvé (`writeInterval = 0,50 ms`, donc l’indice de la cellule unique fautive au pas exact du crash n’est pas enregistré).
- Dans les deux cas, le flux sur le rebord décroît encore fortement depuis le souffle initial (`17,5 → 3,92 kW` à `25 kPa`, `68,0 → 5,09 kW` à `101 kPa`), d’où l’impossibilité de conclure sur une valeur établie.

---

## 4. Limites honnêtes et décisions retenues

1. **Seul `highalt_2kPa` est exploitable** : il montre qu’en haute altitude, la détente de Prandtl-Meyer ne rabat pas le jet sur le rebord du collecteur (`0,1 %` Bartz). Les cas `25` et `101 kPa` donnent seulement une tendance décroissante, non établie.
2. **`rim_plume = 0,25` reste inchangé dans le code** (`aerospike_thermal_3d.jl`) :
   - **Postcombustion absente** : au niveau de la mer, l’air aspiré à `300 K` dans la poche sous le collecteur est précisément celui qui peut brûler avec un jet riche en `CO/H₂` (sans chimie réactive, le cas sol est une **borne basse**, pas une estimation réaliste).
   - **Rayonnement thermique absent** : le rayonnement du panache vers le rebord et le nez n’est pas modélisé.
   - **Maillage unique grossier** : aucune étude de convergence de maillage (`medium`/`fine` non lancés) et `y⁺ = 13–58` sur le rebord à `25`/`101 kPa`.
   - **Hypothèse 2D axisymétrique** : les `24` jets tangentiels, les `2` entrées radiales `±Y`, les transitoires d’allumage et les dissymétries 3D sont ignorés.
3. **Orifices O₂ non calibrés par cette étude** : le coefficient de décharge `Cd_trim = 0,70` des orifices d’étranglement imprimés relève d’un essai à froid dédié, indépendant de la CFD externe.

---

## 5. Reproduire

```bash
# Lance les 3 régimes (25 kPa -> 2 kPa R_far=0,58 m -> 101 kPa) puis le post-traitement (~19 min sur 4 cœurs)
./validation/openfoam/aerospike_rim/run.sh three

# Post-traitement seul sur des résultats déjà présents dans output/openfoam/aerospike_rim/
uv run validation/openfoam/aerospike_rim/postprocess.py \
    --plot output/openfoam/aerospike_rim/rim_plume_3regimes.png
```
