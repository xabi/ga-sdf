# Contrôle indépendant du cœur de 141 cm³

## Calculs instationnaires `pimpleFoam` (30 traversées, `c32_L3`)

Sur le même maillage 1:1 `c32_L3` (`402 344` cellules, `31,25 µm` à la paroi),
le constat `nut/nu ≈ 0` en stationnaire a conduit à passer en **laminaire
instationnaire couplé** (`pimpleFoam` + `scalarTransport`, temps `backward`
d’ordre 2, convection `Gauss linearUpwind` sur `U` et `T`, `maxCo = 0,9`,
`preservePatches (zMin zMax)`). Chaque circuit a été intégré sur **30 traversées**
(`FT`), en écartant les 10 premières traversées puis en comparant deux fenêtres
pré-enregistrées égales de 10 traversées (`W1 = FT 11..20`, `W2 = FT 21..30`)
dans [checks_pimple_c32_L3.csv](checks_pimple_c32_L3.csv) (entrées
[windows_c32_L3_cold.csv](windows_c32_L3_cold.csv) et
[windows_c32_L3_hot.csv](windows_c32_L3_hot.csv)).

| Cas (`c32_L3`, `FT 11..30`) | $\Delta p_{\text{cell}}$ (Pa) | $\Delta p_{\text{cœur}}$ (Pa) | $\Delta p_{\text{circuit}}$ (Pa) | $h_{\text{paroi}}$ (W/m²/K) | Stockage / source | Bilan `phi` / `src` | $y^+_{\max}$ (aire `> 1`) | Échecs `check_141cm3.py` |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Froid** (`Re = 860`, `1 FT = 31,50 ms`) | `230,44 ± 6,69` | `2 190 ± 64` | `2 271 ± 64` | `14 597 ± 115` | `−0,31 %` (`W1 −0,93 / W2 +0,31`) | `< 1 ppm` / `0,440 %` | `3,29` (`13,7 %`) | `y_plus_max` |
| **Chaud** (`Re = 2 435`, `1 FT = 30,66 ms`) | `204,0 → 231,7` *(moy. `217,9`)* | `2 323 – 2 639` *(plage W1–W2)* | `2 406 – 2 721` *(plage W1–W2)* | `19 236 ± 175` *(W1 `19 006` / W2 `19 469`)* | `−0,75 %` (`W1 −0,10 / W2 −1,40`) | `< 1 ppm` / `0,381 %` | `7,07` (`64,1 %`) | `y_plus_max`, `dp_drift` (`12,7 %`), `h_drift` (`2,41 %`) |

- **Erreurs statistiques par blocs de 1 FT (`FT 11..30`, 20 blocs) :**
  les intervalles `±` ci-dessus représentent **l’erreur statistique seule** (hors erreur de maillage et de schémas). Côté froid, $r_1 = +0,462$ ($N_{\text{eff}} = 7,4$) sur $\Delta p$ et $r_1 = +0,405$ ($N_{\text{eff}} = 8,5$) sur $h$, avec des dérives W1/W2 sous le seuil de `2 %` (`dp_drift = 1,09 %`, `h_drift = 1,28 %`). Côté chaud, la seconde fenêtre subit des rafales intermittentes (`dp` W1 `204,0` → W2 `231,7 Pa`, écart `~2,9 σ`), donc la perte de charge chaude n’est pas stabilisée et se rapporte comme plage `2 406 – 2 721 Pa` plutôt que `± 67 Pa`.
- **Puissance globale exploratoire (`performance_141cm3.jl`) :** **`10 898 W`** sur les moyennes `FT 11..30` (`W1 = 10 887 W`, `W2 = 10 908 W`, `U = 7 317 W/(m²·K)`), sous les hypothèses du modèle global (cellule périodique répétée, débit uniforme, sans mauvaise répartition ni encrassement). Il faudrait multiplier les deux coefficients `h` par `~0,34` pour redescendre à `5 kW` (`5 011 W`).
- **Réserves maintenues :** tous les seuils et `FAIL` restent inchangés. `c32_L3` ne résout pas la paroi (`13,7 %` d’aire `> 1` à froid, `64,1 %` à chaud), la dissipation numérique de `cellLimited + linearUpwind` n’est pas chiffrée, et aucune convergence de maillage instationnaire (`L4`) n’a été exécutée sur ce cœur de `141 cm³`.

## Raffinement stationnaire `c32_L4` côté froid (`1,63M` cellules)

Un maillage 1:1 plus fin (`mesh_c32_L4`, `32³` + niveau 4 paroi, `15,63 µm`, `1 628 168` cellules, `5 414` faces périodiques homologues à `1,24 × 10⁻¹⁸ m`, aire `+0,002 %`, porosité `+0,080 %`) a été testé en stationnaire `kOmegaSST` côté froid ([summary_c32_L4_cold.csv](summary_c32_L4_cold.csv), `endTime = 1 200`, 5 instantanés plateau `800..1 200`) :

- **Paroi :** `yplus_avg = 0,331` à `t = 1 200` (moyenne OpenFOAM par faces, `0,295` pondéré par aire à `t = 1 200`, `0,284–0,303` sur `800..1 200`), $y^+_{\max} = 1,359$ (`[1,26 ; 1,53]`, toujours `FAIL` au seuil `≤ 1`), **fraction d’aire paroi à $y^+ > 1$ = `0,17 %`** (moyenne `0,14 %`, contre `12,35 %` sur `L3`) : `99,83 %` de la paroi vérifie $y^+ \le 1$.
- **Bilan et indication `L3 → L4` :** `bal_phi = 3 à 98 ppm` (`34 ppm` à `1 200`), `bal_src = 0,37–0,47 %`. Sur les itérations `800..1 200`, $\Delta p_{\text{cell}} = 206,5\ \text{Pa}$ (`−7,9 %` vs `224,1 Pa` sur `L3`) et $h_{\text{paroi}} = 12\,109\ \text{W/(m²·K)}$ (`11 962` sur `900..1 200`, soit `−11,4 %` à `−12,5 %` vs `13 675` sur `L3`). Ces moyennes portent sur des **itérations de `simpleFoam` non convergé** (2 instantanés sur `L3`, 5 sur `L4`) : elles constituent une indication, non une mesure de convergence en maillage.
- **Comportement du modèle `kOmegaSST` :** `volAvg(nut/nu) = 0,0000` (`max = 0,00`) sur `L4` froid, `0,0003` sur `L3` froid et `0,0116` (`max = 0,12`) sur `L3` chaud. L’extinction quasi totale de la viscosité turbulente est un comportement du modèle RANS (sans prouver que l’écoulement réel est laminaire) ; elle est compatible avec les oscillations persistantes de `simpleFoam` (`dp_drift = 10,2 %`, `h_drift = 3,2 %` à `t = 1 200`), l’instationnarité étant ensuite montrée par `pimpleFoam`.

## Faces coïncidentes et raffinement local (`c32_L3` stationnaire)

Le calcul courant emploie une grille de fond 32³ avec trois niveaux de
raffinement, soit 31,25 µm près de la paroi et 402 344 cellules. Les
2 682 faces de chaque bord périodique ont chacune un vis-à-vis exact.
Après translation de 8 mm, le plus grand écart entre sommets homologues
est inférieur à 10⁻¹⁸ m. Le décalage local commun des deux faces par
rapport aux plans nominaux atteint 2,15 µm.

Les [contrôles sur ce maillage](checks_c32_L3.csv) distinguent le bilan
fondé sur la vitesse volumique et celui fondé sur le débit aux faces.
Les colonnes d’écart du tableau donnent les valeurs absolues.

| Cas | Δp cellule (Pa) | h paroi (W/m²/K) | Bilan volumique | Bilan aux faces | Variation de Δp | Variation de h |
|---|---:|---:|---:|---:|---:|---:|
| Laminaire | 0,4065 | 2 261 | 0,652 % | < 0,000001 % | 0,0005 % | 0,0046 % |
| SST froid | 221,62 | 13 725 | 0,477 % | 0,0021 % | 6,59 % | 0,74 % |
| SST chaud | 252,83 | 18 516 | 0,445 % | 0,00053 % | 19,94 % | 10,73 % |

Le bilan aux faces se ferme sur les trois essais. En laminaire, le débit
aux faces reste inférieur de 0,652 % à la cible, au-delà du seuil de 0,5 %,
alors que le débit calculé avec U est à la cible. Les deux SST dépassent
la limite de variation de pression et les maxima de y⁺ atteignent 2,61 au
froid et 5,46 au chaud. La variation de h à chaud dépasse aussi le seuil.
Aucune puissance de dimensionnement n’est retenue sur cette base.

## Comparaison avec les anciens essais à 64³

Sur le maillage à 130 142 cellules et faces `cyclicAMI`, seul le cas
laminaire passe les seuils exploratoires. Les [mesures relues](checks_n64.csv)
portent sur les deux dernières sauvegardes de chaque cas. Les Δp et h sont
ceux de la dernière sauvegarde, sans extrapolation au circuit.

| Cas | Δp cellule (Pa) | h paroi (W/m²/K) | Écart du bilan volumique | Variation de Δp | Variation de h |
|---|---:|---:|---:|---:|---:|
| Laminaire, Re 81 | 0,410 | 2 302 | 0,63 % | 0,025 % | 0,036 % |
| SST froid, Re 860 | 213,48 | 11 191 | 6,62 % | 1,96 % | 4,00 % |
| SST chaud, Re 2 435 | 166,45 | 15 575 | 4,92 % | 34,61 % | 0,32 % |

Les maxima de y⁺ atteignent 3,59 au froid et 7,47 au chaud. On ne retient
aucune puissance de dimensionnement à partir de ces deux essais. La
variation entre itérations SIMPLE ne mesure pas une oscillation physique.

Sur l’essai séparé `test_48_L1_sst_cold` avec faces `cyclic` coïncidentes,
les flux reconstruits sur les deux faces z sont opposés à la précision des
fichiers. Le flux de paroi vaut 0,165348 W, contre 0,165862 W pour la source
volumique et 0,165359 W d’après le débit de sortie. Les écarts respectifs
sont de 0,31 % et 0,0061 %. Cet essai exploratoire change aussi le maillage.
Il reste une seule sauvegarde, avec y⁺ maximal de 5,94. On ne peut pas
attribuer au seul raccord la différence avec le calcul précédent.

## Utilisation

Depuis la racine du dépôt, ces commandes relisent les sorties ASCII
reconstruites par le calcul OpenFOAM. Elles ne lancent ni Docker ni le solveur.

```sh
scripts=validation/openfoam/gyroid
cases=output/openfoam/gyroid_141cm3
python3 -B "$scripts/test_check_141cm3.py"
python3 -B "$scripts/check_141cm3.py" mesh "$cases/mesh_c32_L3"
python3 -B "$scripts/check_141cm3.py" --flow-only laminar "$cases/c32_L3_lam_re81"
python3 -B "$scripts/check_141cm3.py" laminar "$cases/c32_L3_lam_re81"
python3 -B "$scripts/check_141cm3.py" cold "$cases/c32_L3_sst_cold"
python3 -B "$scripts/check_141cm3.py" hot "$cases/c32_L3_sst_hot"
python3 -B "$scripts/check_141cm3.py" cold "$scripts/windows_c32_L3_cold.csv"
python3 -B "$scripts/check_141cm3.py" hot "$scripts/windows_c32_L3_hot.csv"
```

Le contrôle renvoie une ligne CSV. Un code de sortie 1 signale un critère
dépassé et la colonne `failed` énumère les écarts. Un code 2 signale des
données manquantes ou invalides. Ces critères servent au tri des essais.
Ils ne mesurent pas l’erreur de modèle ou de discrétisation.
L’option `--flow-only` lit uniquement l’hydraulique et ne donne aucun
verdict sur la thermique. La colonne `drift` distingue le contrôle de deux
sauvegardes d’un calcul où une seule est disponible.

## Conventions

Les [cibles](targets_141cm3.csv) viennent de `operating_point`, avec un pas
de 8 mm et un diamètre hydraulique de 3,3974 mm. Le cas laminaire reprend
l’eau à 80 °C et un trentième du débit chaud. À gradient de paroi de 1 K/m,
la puissance imposée vaut 5,552 mW par cellule en laminaire, 166,55 mW au
chaud et 165,95 mW au froid aux débits nominaux. Ces valeurs servent à
vérifier le transport périodique. La puissance en kW du cœur résulte du
modèle d’échangeur.

Pour chaque cellule de volume V, le déficit est θ = z − T lorsque T possède
un saut périodique de +0,008 K. Le contrôle utilise les sommes signées
D = Σ u_z V et B = Σ u_z θ V, y compris les reflux. Il calcule le débit
D/L, le déficit moyen B/D et le terme source ρ cp D pour le gradient
unitaire. Le flux de paroi provient indépendamment de l’intégrale du
gradient normal de T sur `gyroidWall`, multipliée par la conductivité
moléculaire pour une viscosité turbulente nulle à la paroi. Le contrôle
utilise ce flux mesuré pour h. La perte de charge positive par cellule
vaut ρ L fois l’accélération de forçage.

On somme directement les valeurs de `phi` des faces z reconstruites. Cela
inclut les faces périodiques réparties entre processus. Pour le second
bilan, `source_phi_W` vaut ρ cp L Σφ sur zMax. Les deux erreurs de bilan
sont signées, positives si la paroi fournit moins que la source.

Au dernier état, on reconstruit aussi Dᵢ, somme des débits sortants de
chaque cellule à partir de `owner`, `neighbour` et des six faces périodiques.
La paroi est imperméable. La colonne `T_defect_l1` donne Σ|Tᵢ Dᵢ| divisé
par L Σφ sur zMax. Elle vaut 0,356 % au froid et 0,166 % au chaud à 64³.
Cette mesure porte uniquement sur le défaut de continuité pondéré localement.
Elle ne couvre ni l’interpolation du scalaire entre faces ni le flux
diffusif discret.

## Seuils exploratoires

- Le maillage doit passer `checkMesh`. Pour les raccords `cyclic`, on vérifie
  les sommets homologues après translation et inversion du sens de parcours
  de chaque face. Pour les anciens raccords `cyclicAMI` non coïncidents, on
  contrôle la distance au plan. La tolérance géométrique vaut 10⁻⁶ L.
  Les écarts relatifs d’aire mouillée et de porosité doivent rester sous 1 %.
- Les débits volumiques calculés par intégration de la vitesse et sur
  chacune des faces z doivent être à moins de 0,5 % de la cible. La somme
  algébrique des flux sortants aux deux faces doit rester sous 0,1 % du débit.
- L’écart entre source et paroi, après retrait du stockage éventuel, doit
  rester sous 1 % de la source. Sur les champs stationnaires, on applique
  ce critère aux deux bilans. Pour le SST, on vise un maximum de y⁺ ≤ 1.
- Sur les deux dernières sauvegardes SIMPLE, on vise moins de 2 % de
  variation de Δp et h. Ce contrôle compare deux états et ne prouve pas
  la stationnarité. Une seule sauvegarde laisse la dérive indéterminée.

Pour comparer deux fenêtres de même durée, remplacer le chemin du cas par
un CSV de deux lignes de moyennes temporelles en SI, dans l’ordre
chronologique. Les colonnes sont `volume,area,int_uz,int_uz_theta,wall_W,acceleration,storage_W,z_min,z_max,y_plus_max`.
Le stockage est la variation de l’intégrale de ρ cp θ divisée par la durée
de la fenêtre. Il vaut zéro en stationnaire. La colonne y⁺ contient le
maximum de la fenêtre et peut rester vide en laminaire.

## Sections de mesure $\Delta p$ cœur seul vs circuit, débits et conditions thermiques

Pour éviter toute ambiguïté entre la cellule périodique, le cœur seul et le
circuit complet (`performance_141cm3.jl` / `GaSdf._eval_hx_candidate`) :

- **Domaine périodique :** une cellule gyroïde de pas $L_{\text{cell}} = 8\ \text{mm}$
  ($x, y, z \in [-4 ; +4]\ \text{mm}$), section frontale $A_{\text{front}} = 64\ \text{mm}^2$,
  porosité nominale $\varepsilon = 0,30547$ ($A_{\text{fluide}} = V_{\text{cell}} / L_{\text{cell}} \approx 19,55\ \text{mm}^2$),
  aire mouillée nominale $A_{\text{wet}} = 1,8414 \times 10^{-4}\ \text{m}^2$, $D_h = 3,3974\ \text{mm}$.
- **Sections de mesure de $\Delta p_{\text{cell}}$ :** plans périodiques `zMin` ($z = -4\ \text{mm}$)
  et `zMax` ($z = +4\ \text{mm}$), avec forçage volumique uniforme (`meanVelocityForce`)
  donnant $\Delta p_{\text{cell}} = \rho \, a_z \, L_{\text{cell}}$.
- **Débits par cellule :** imposés sur le débit volumique de chaque circuit divisé
  uniformément sur les cellules parallèles du cœur de rayon $R = 22,2\ \text{mm}$ :
  - **Chaud (eau 80 °C, $\rho = 971,8$, $\nu = 3,6427 \times 10^{-7}$, $\text{Pr} = 2,218$) :**
    $Q_{\text{cell}} = 5,10421 \times 10^{-6}\ \text{m}^3/\text{s}$, $v_{\text{nom}} = 0,2611\ \text{m/s}$ (`0,2609 m/s` sur la porosité de `mesh_c32_L3`), $\text{Re} = 2\,435$.
  - **Froid (eau 20 °C, $\rho = 998,2$, $\nu = 1,0038 \times 10^{-6}$, $\text{Pr} = 7,007$) :**
    $Q_{\text{cell}} = 4,96922 \times 10^{-6}\ \text{m}^3/\text{s}$, $v_{\text{nom}} = 0,2542\ \text{m/s}$ (`0,2540 m/s` sur la porosité de `mesh_c32_L3`), $\text{Re} = 860$.
- **Conditions thermiques :** paroi à température linéairement croissante
  $T_{\text{wall}} = z$ ($\gamma = 1\ \text{K/m}$) sur `gyroidWall`, saut périodique
  exact $T(z_{\max}) - T(z_{\min}) = +0,008\ \text{K}$ (`uniformJump` sur `zMin`),
  périodicité 1:1 en $x, y$, aucune source volumique approchée, diffusion moléculaire
  $\alpha_{\text{mol}} = k / (\rho c_p)$ (`alphaDt = 0` en laminaire).
- **Passage cellule → cœur seul → circuit complet :**
  - **Cœur seul (sans collecteurs) :**
    $\Delta p_{\text{cœur, chaud}} = \Delta p_{\text{cell, chaud}} \times (91,088 / 8) = 11,386\,\Delta p_{\text{cell, chaud}}$ ;
    $\Delta p_{\text{cœur, froid}} = \Delta p_{\text{cell, froid}} \times ((64,944 + 22,2/2) / 8) = 9,5055\,\Delta p_{\text{cell, froid}}$.
  - **Forfait collecteurs ajouté par `performance()` :**
    $\Delta p_{\text{header}} = 1,25\,\rho\,v^2$ (`82,81 Pa` chaud, `80,62 Pa` froid),
    d’où $\Delta p_{\text{circuit}} = \Delta p_{\text{cœur}} + \Delta p_{\text{header}}$,
    à comparer au budget admissible de `25 kPa` par circuit (pour le dimensionnement
    par défaut ; effets d’entrée, distribution entre canaux et raccords externes
    restent hors du calcul périodique).

## Raccord au modèle global

La première commande régénère les cibles pour comparaison. La seconde
utilise les deux Δp par cellule en Pa et les deux h en W/(m² K) validés,
dans l’ordre chaud puis froid. Elle réutilise la même fonction
`performance` que les comparaisons LBM et WaterLily, collecteurs compris.

```sh
julia --project=. "$scripts/performance_141cm3.jl" --targets | diff -u "$scripts/targets_141cm3.csv" -
julia --project=. "$scripts/performance_141cm3.jl" "$dp_hot" "$dp_cold" "$h_hot" "$h_cold"
```
