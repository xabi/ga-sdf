# Validation CFD externe — OpenFOAM (`v2406`)

Ce dossier regroupe les scripts reproductibles de **validation CFD externe** dans
[OpenFOAM](https://www.openfoam.com/) (exécuté via Docker `opencfd/openfoam-run:2406`)
pour deux modèles de `GaSdf.jl` :

1. **Aérospike toroïdal 10 kN Methalox** (`aerospike/`) — CFD supersonique compressible 2D axisymétrique (`rhoCentralFoam`, `k-ω SST`), qui a directement révélé et validé la correction d’un pincement géométrique au col.
2. **Flux thermique sous la lèvre émoussée et le collecteur LOX de l’aérospike `20 bar`** ([`aerospike_rim/README.md`](aerospike_rim/README.md)) — CFD compressible 2D axisymétrique (`rhoCentralFoam`, `k-ω SST`, non réactif) sur trois altitudes (`2`, `25` et `101 kPa`) ; seul `2 kPa` converge (`0,1 %` Bartz sur le collecteur), `25`/`101 kPa` plantent dans le sillage (tendance `1–2 %`, borne basse sans postcombustion), `rim_plume = 0,25` conservé dans le code.
3. **Échangeur gyroïde 5 kW** (`gyroid/`) — CFD incompressible 3D body-fitted (`snappyHexMesh` + `simpleFoam`, laminaire à `Re = 105` et `k-ω SST` aux points de fonctionnement 5 kW) en croisement avec le solveur LBM périodique interne (`validation/lbm/`).

> Tous les maillages et champs lourds sont générés dans `output/openfoam/` (ignoré par git).

## Prérequis

- **Docker** avec l’image `opencfd/openfoam-run:2406` (`docker pull opencfd/openfoam-run:2406`)
- **Julia ≥ 1.11** (environnement du repo : `--project=.`)
- **[`uv`](https://docs.astral.sh/uv/)** (uniquement pour le post-traitement graphique Python `numpy` + `matplotlib` de l’aérospike)

---

## 1. Aérospike toroïdal supersonique (`rhoCentralFoam`, `k-ω SST`)

![Validation CFD OpenFOAM de l’aérospike toroïdal 10 kN](aerospike/aerospike_validation.png)

### Protocole

- **Domaine** : coin axisymétrique de `5°` (`wedgeFront`/`wedgeBack`), maillage structuré `blockMesh` en **10 blocs** avec arêtes `polyLine` (zéro arrondi de spline sur l’arête sonique) — `4 804` cellules (`Mesh OK`, `max skewness ≈ 1,6–2,3`).
- **Solveur** : `rhoCentralFoam` (schéma flux `Kurganov`, limiteurs `Minmod`/`MinmodV`, `maxCo = 0,40`), gaz parfait (`γ = 1,20`, `M = 21,5 g/mol`, `p_c = 30 bar`, `T_c = 3 400 K`), turbulence `k-ω SST`, `t = 0 → 0,55 ms` (~80–90 s par cas sur 4 cœurs).
- **Bilan exact de poussée** : volume de contrôle intégral (`F_inlet + F_cowl + F_spike + F_base`), moyenné sur `t ∈ [0,30 ; 0,55] ms`.

### Reproduire

```bash
# Cas courant (géométrie exacte de src/models/aerospike_engine.jl : altitude nominale + niveau mer)
./validation/openfoam/aerospike/run.sh

# Suite complète incluant l’ancien col pincé (avant correction) et le prototype carénage large
./validation/openfoam/aerospike/run.sh all

# Post-traitement seul sur des cas déjà calculés
uv run validation/openfoam/aerospike/postprocess.py
```

### Résultats (moyennés sur `t ∈ [0,30 ; 0,55] ms`)

| Cas | `p_amb` | `ṁ` [kg/s] | Poussée `F` [N] | `Isp` [s] | `C_F` | `p_base` [kPa] | Commentaire |
|---|---:|---:|---:|---:|---:|---:|---|
| **Idéal 1D (altitude nominale)** | `37,6 kPa` | `3,06` | `9 280` | `308,9` | `1,617` | — | Référence isentropique Angelino (1964) |
| **Avant correction (`as_built_legacy`)** | `37,6 kPa` | `1,12 ± 0,82` | `3 120 ± 954` | `285,1` | `0,544` | `76,6` (`2,04×p_a`) | Carénage cosinus pinçant le col à `1,46 mm` (`37,2 % A_t`) → débit divisé par 2,8× ! |
| **Prototype incliné (`tilted_cowl`)** | `37,6 kPa` | `3,17 ± 0,33` | `8 941 ± 315` | `288,0` | `1,558` | `37,1` (`0,99×p_a`) | Carénage tangent `tan(ν_e)` (`R_ch_out = 94,0 mm`), rendement `93,2 %` |
| **Code corrigé (`fixed_code`, défaut)** | `37,6 kPa` | `3,16 ± 0,39` | `8 850 ± 407` | `286,1` | `1,542` | `36,9` (`0,98×p_a`) | Géométrie exacte de `aerospike_engine.jl` (`R_ch_out = 87,54 mm`, `A_min = 100,1 % A_t`), rendement `92,6 %` |
| **Niveau mer (`tilted_cowl`, `NPR = 29,6`)** | `101,3 kPa` | `3,16 ± 0,34` | `7 814 ± 295` | `252,0` | `1,361` | `164,8` (`1,63×p_a`) | Col amorcé, **auto-adaptation d’altitude sans décollement** + poussée de culot positive (`+112 N`) |

### Limites honnêtes

- **Onde acoustique en chambre (`±10 %` sur `ṁ` et `F`)** : l’initialisation en tube à choc (`setFields` à `30 bar`) excite une onde longitudinale amortie lentement sur `0,55 ms` ; un run plus long (`1,5–2 ms`) réduirait l’écart-type.
- **Maillage léger (`4 804` cellules) + limiteurs `Minmod`** : robuste et rapide en explicite, mais plus diffusif qu’un maillage raffiné en couche limite (`y⁺ ~ 1`) avec `vanLeer`/MUSCL.
- **Gaz parfait adiabatique (`γ = 1,20` constant)** : pas de dissociation chimique ni de transfert thermique pariétal couplé (ceux-ci sont évalués séparément par `src/models/aerospike_cooling.jl`).

---

## 2. Échangeur gyroïde 5 kW (`snappyHexMesh` + `simpleFoam`)

Cette étude complète [docs/validation_hx.md](../../docs/validation_hx.md) et `validation/lbm/` en mesurant la même cellule gyroïde périodique (`L = 8 mm`, paroi `1,2 mm`, labyrinthe froid) sur un **maillage body-fitted conforme** avec couches limites prismatiques.

### Protocole

- **Géométrie** : surface analytique du gyroïde `ψ + τ = 0` exportée en STL mètres depuis `GaSdf` (`gyroid/export_gyroid_stl.jl`).
- **Maillage** : grille de fond `64³` + `snappyHexMesh` + **4 couches prismatiques** (`115 292` cellules, porosité `0,3054`, `faceAreaWeightAMI` périodique sur les 6 faces).
- **Solveur** : `simpleFoam` forcé à débit imposé (`meanVelocityForce`, sous-relaxation `0,2`), en laminaire (`Re = 105`) puis `k-ω SST` (`5 kW` froid `20 °C` et chaud `80 °C`) avec transport scalaire thermique passif (`scalarTransport`, `Pr_t = 0,85`).

### Reproduire

```bash
python3 validation/openfoam/gyroid/run.py
```

### Résultats vs LBM interne (`GaSdf`) et modèle 1D

| Cas | Régime | Modèle 1D (`GaSdf`) | LBM interne TRT + `shear_improved` (`40³`) | **OpenFOAM `simpleFoam` (body-fitted)** | `y⁺` moyen (paroi) |
|---|---|---:|---:|---:|---:|
| **Laminaire `Re = 105`** (1 cellule `8 mm`) | Laminaire | `1,30 Pa` | `4,79 – 4,95 Pa` (`32³–64³`) | **`4,63 – 4,77 Pa`** | `0,19` |
| **5 kW Froid (`20 °C`, `Re = 1 424`)** | Turbulent | `0,87 kPa` | `7,06 kPa` | **`3,62 – 3,83 kPa`** | `~1,3` |
| **5 kW Chaud (`80 °C`, `Re = 4 030`)** | Turbulent | `0,89 kPa` | `9,23 kPa` | **`~5,85 kPa`** | `~3,0` |

### Enseignements & limites honnêtes

1. **Validation laminaire solide (`1–3 %`)** : à `Re = 105`, OpenFOAM body-fitted (`4,63–4,77 Pa`) et notre LBM TRT (`4,79–4,95 Pa`) coïncident à quelques pourcents près, confirmant que les géométries, débits et pertes de charge laminaires sont cohérents.
2. **En turbulent (`5 kW`), le cœur gyroïde perd bien 4 à 6× plus que la corrélation 1D** (`3,6–5,9 kPa` en RANS `k-ω SST` lisse vs `0,87–0,89 kPa` en 1D), tandis que le LBM+Smagorinsky en escalier (`7,1–9,2 kPa`) reste ~`1,6–1,9×` au-dessus du RANS parois lisses.
3. **Limite `cyclicAMI` & thermique passif** : le snapping indépendant de `snappyHexMesh` sur les faces opposées produit un léger écart de comptage de faces (`1 817` vs `1 791`) sur `cyclicAMI`, laissant une erreur de continuité non négligeable (`~0,014` local / `−0,35` cumulé) et un résidu thermique `scalarTransport` à `6–8×10⁻³`. Pour une référence thermique haute fidélité sans AMI, privilégier un **canal droit de 3 à 4 périodes** avec entrée/sortie explicites (ou une DNS/ILES immergée sur GPU).
