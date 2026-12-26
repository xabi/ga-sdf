# L’échangeur gyroïde peut-il transférer 5 kW ?

Point d’étape du 26 décembre 2026 *(base 1D et grilles 24³–40³ du 22 décembre conservées ci-dessous ; référence OpenFOAM conforme 1:1 ajoutée en section dédiée)*

**Le cœur de 34,5 mm de diamètre et 87,4 mm de longueur reste le cas de référence 1D.**
La [boucle thermo-hydraulique](#redimensionnement-thermo-hydraulique) permet maintenant
de chercher une autre géométrie à partir des écoulements simulés.
Le dimensionneur prévoit 5 033 W, soit seulement 33 W de marge. Avec le schéma
convectif **van Leer TVD d’ordre 2** (`scheme=:tvd`, diffusion moléculaire seule),
la puissance estimée évolue de `2 839 → 3 285 → 3 596 W` entre `24³`, `32³` et `40³`
(`+9,5 %` sur le dernier pas). Toutes les variantes thermiques testées (loi de paroi
de Kader, diffusivité turbulente `Pr_t = 0,85`) donnent une **fourchette de 2,8 à
5,0 kW** selon le modèle et la grille, sans convergence en maillage. Ces chiffres
mesurent une sensibilité. Ils ne valident pas les 5 kW du dimensionneur.

**La perte de charge du cœur vaut environ 7,1 kPa (froid) et 9,2 kPa (chaud) à `40³`, encore à ±6 % près en maillage.**
Pour le cœur seul, le dimensionneur 1D prévoit moins de 1 kPa par circuit. Le modèle
sous-maille par défaut est désormais le **Smagorinsky « shear-improved »** (Lévêque
et al., 2007, `sgs=:shear_improved`), qui ne dissipe que les fluctuations et s’annule
en écoulement laminaire stationnaire. Le Smagorinsky classique ajoutait `+17,5 %` de
perte de charge sur un gyroïde laminaire à Re 105. Aux points de fonctionnement
(Re 1 424 et 4 030), l’écoulement est instationnaire et le modèle reste actif. Entre
`32³` et `40³`, les pressions passent de `7,36 → 7,06 kPa` côté froid (`−4,1 %`) et
de `9,83 → 9,23 kPa` côté chaud (`−6,1 %`). L’ancien accord à `±1 %` provenait en partie
de la dissipation parasite du Smagorinsky classique dans le cisaillement moyen. Les
raccords et collecteurs s’ajoutent à cette perte ; la limite de 25 kPa par circuit
laisse une marge confortable mais reste à vérifier sur l’échangeur complet.

## Ce qui a changé dans GaSdf

1. **On mesure la forme réellement générée.** `measure_tpms_cell` calcule le
   volume ouvert à chaque fluide et les surfaces de la paroi sur une période.
   Avec `solve_compact_hx`, ces mesures alimentent une nouvelle recherche de
   dimensions. On vérifie ensuite que les deux chemins sont ouverts et séparés
   dans la géométrie discrétisée. Cette première boucle utilise encore les corrélations 1D.
2. **On a confronté les calculs à une expérience publiée.** Le gyroïde de
   [Dutkowski et al.](https://doi.org/10.3390/en18154134) a un pas de 20 mm et
   une paroi minimale de 0,5 mm. On retrouve sa surface CAO à 0,06 % près.
   En revanche, à débit égal, les Reynolds publiés sont environ sept fois ceux
   calculés dans le cœur. La section de référence semble différente. Les
   pressions mesurées entre raccords restent inexpliquées et on ne connaît
   pas le débit chaud de chaque essai. [Données et hypothèses](../validation/dutkowski_2025/README.md).
3. **On a isolé le frottement dans le cœur.** Sur 24 simulations à faible débit,
   une [loi de frottement](../validation/lbm/friction.md) a été ajustée et
   testée sur des formes distinctes. Les quelque 3 % d’écart moyen sur les
   cas réservés mesurent l’accord avec le même simulateur. La loi reste limitée
   à Re 35–105. Le cas de 5 kW se situe très au-delà de cette plage.
4. **On a simulé les deux débits de fonctionnement puis le transport de chaleur.**
   Les résultats ci-dessous permettent d’évaluer la sensibilité du calcul.
   Ce premier diagnostic conserve la géométrie du dimensionneur 1D.

## Même pièce, trois grilles

L’eau entre à 80 °C et à 20 °C, à 0,12 kg/s de chaque côté. Le pas du gyroïde
vaut 8 mm, la paroi nominale 1,2 mm et la longueur active 61,2 mm. Les Reynolds
de référence valent 1 424 côté froid et 4 030 côté chaud. Ils caractérisent
l’écoulement à partir de la vitesse dans chaque passage et du diamètre
hydraulique de 3,40 mm.

Chaque grille décrit **une seule période** du gyroïde. Passer de 24³ à 40³
augmente le nombre de points dans cette même cellule. Les pressions du tableau
concernent le cœur seul, y compris pour le modèle de dimensionnement.

| Calcul (`collision=:trt`, `sgs=:shear_improved`, `Cs=0,17`) | Perte froid | Perte chaud | `Q` TVD (paroi mol.) | `Q` TVD + Kader | `Q` TVD + Kader + `Pr_t` | `Q` upwind 1er ordre |
|---|---:|---:|---:|---:|---:|---:|
| Dimensionneur avec géométrie mesurée | 0,87 kPa | 0,89 kPa | 5 033 W | 5 033 W | 5 033 W | 5 033 W |
| Simulation 24³ (dérive 1,6 % / 0,6 %) | 9,20 kPa | 11,81 kPa | 2 839 W | 3 779 W | 4 062 W | 3 130 W |
| Simulation 32³ (dérive 0,3 % / 0,6 %) | 7,36 kPa | 9,83 kPa | 3 285 W | 4 037 W | 4 573 W | 3 930 W |
| Simulation 40³ (dérive 2,5 % / 0,07 %) | 7,06 kPa | 9,23 kPa | 3 596 W | 4 197 W | 5 013 W | 4 676 W |

Le dimensionneur ajoute un forfait pour les collecteurs, portant ses estimations
à 1,09 et 1,12 kPa. Pour les simulations, on répartit uniformément le débit
sur la section frontale. On multiplie la perte par période par le nombre de
périodes sur le trajet du modèle, soit 69,8 mm côté froid et 87,4 mm côté chaud
divisés par 8 mm. Les effets de bord, les raccords et la distribution entre
passages restent hors du calcul.

**Comment lire la dernière ligne ?** Sur le plan hydraulique, les deux circuits
sont stabilisés (`flow_settled = true`, dérive `2,5 %` côté froid et `0,07 %` côté
chaud), mais la variation `32³ → 40³` reste de `−4,1 %` et `−6,1 %`. La viscosité
sous-maille moyenne vaut encore plusieurs fois la viscosité moléculaire à `40³` :
la cellule n’est pas résolue au sens d’une LES. Côté thermique :
- Le schéma **van Leer TVD d’ordre 2** divise par deux la sensibilité au maillage
  par rapport à l’upwind 1er ordre (`+9,5 %` contre `+19,0 %` entre `32³` et `40³`).
- La **loi de paroi thermique de Kader (1981)** (`wall_model=:kader`, identique à la
  conduction moléculaire quand `y⁺ → 0`) réduit la sensibilité (`3 779 → 4 037 →
  4 197 W`, `+4,0 %` sur le dernier pas). Elle reste une loi de couche limite turbulente
  sur paroi plane, appliquée ici à des parois en escalier, dont un circuit à Re 1 424.
- En ajoutant la diffusivité turbulente (`Pr_t = 0,85`), la puissance atteint `5 013 W`
  à `40³`, mais progresse encore de `+9,6 %` sur le dernier pas. La proximité avec la
  prédiction 1D (`5 033 W`) n’est donc pas une validation : seule une CFD résolue en
  paroi (ex. OpenFOAM, WaterLily.jl) ou un essai physique peut trancher.

## Ce que les contrôles établissent

- **Tube droit.** À Re 8 avec 64 points sur le diamètre, la pression calculée
  diffère de 0,20 % de la solution de Poiseuille. Le nombre de Nusselt, qui
  mesure le transfert thermique, vaut 4,3649 pour une valeur attendue de 4,3636.
  Les tests couvrent aussi [deux plaques parallèles](https://ocw.nthu.edu.tw/ocw/upload/77/896/HTchap8.pdf#page=16).
- **Gyroïde à Re 105 (diagnostic TRT vs régularisé résolu).** Sur `32³` à débit
  identique (`τ = 0,50432`), l’ancienne collision régularisée (`collision=:regularized`)
  donnait `8,17 Pa` (`7,19 Pa` sans Smagorinsky) contre `4,79 Pa` en TRT (`+50 %` à `+71 %`).
  Une ablation 2×2 et une convergence `24³ → 64³` ont montré que les trois schémas
  tendent vers la même limite continue (~`5,0 Pa`, `TRT 64³ = 4,95 Pa`), mais que la
  projection d’Hermite + `τ_odd = 1` de la collision régularisée injecte une dissipation
  artificielle en `O(Δx²/Δt) ∝ 1/u_lat` près des parois en escalier (`6,95 → 8,62 Pa` quand
  `u_lat` passe de `0,014` à `0,004`). Avec `collision=:trt` (`Λ = 3/16` exact) :
  - `Cs = 0` retrouve `4,789 Pa` (`+0,0 %` vs `lbm_flow`),
  - `Cs = 0,17` en Smagorinsky classique (`sgs=:smagorinsky`) donne `5,629 Pa` (`+17,5 %`
    purement dû au modèle sous-maille, qui agit sur le cisaillement laminaire), invariant
    à `0,014 %` quand `u_lat` varie de `0,005` à `0,011`,
  - `Cs = 0,17` en Smagorinsky « shear-improved » (`sgs=:shear_improved`, défaut) donne
    `4,789 Pa` (`+0,008 %`) : le modèle s’éteint en laminaire stationnaire.
- **Chaleur.** Les bilans d’énergie numériques se ferment à mieux que 10⁻⁶
  (`10⁻⁹` typiquement) avec le schéma conservatif **van Leer TVD d’ordre 2** par
  correction différée (`scheme=:tvd`, `scheme=:upwind` conservé en option).
  `lbm_mean_flow` enregistre aussi la viscosité sous-maille moyenne `nu_sgs_m2_s`,
  couplable dans `periodic_heat(...; Pr_t=0.85)`. La conduction dans la paroi et
  la puissance à contre-courant restent calculées par le modèle global de l’échangeur.

**Suite recommandée** — Le modèle sous-maille ne perturbe plus les écoulements
laminaires, mais ni l’hydraulique (`±6 %`) ni la thermique (`+4` à `+10 %` par
raffinement) ne convergent à `Re = 1 400–4 000` sur `24³–40³`. Les prochaines étapes :
une grille `48³–64³` sur la cellule, un domaine de `2×2×2` périodes pour vérifier
l’indépendance à la taille du domaine, puis une comparaison à une CFD externe résolue
en paroi et à une mesure expérimentale indépendante sur le cœur seul.

## Dimensionner avec la LBM

Depuis le 22 décembre 2026, `solve_compact_hx(spec; friction=:lbm)` remplace la loi de
frottement 1D par la LBM périodique. À chaque itération, chaque labyrinthe de la cellule
candidate est simulé à `32³` à son propre débit, et le facteur de frottement 1D du
circuit est multiplié par le rapport mesuré `k = Δp_LBM / Δp_1D`. La recherche est
relancée jusqu’à ce que le design, donc le point LBM, ne bouge plus. Ce mode conserve la
corrélation de Nusselt 1D par défaut.

| Budget par circuit | Mode | Cœur | `k` chaud / froid | Perte chaud / froid | Itérations |
|---|---|---|---:|---:|---:|
| 25 kPa | corrélation | R 17,3 mm, 81,7 cm³ | 1 / 1 | 1,12 / 1,09 kPa | 2 |
| 25 kPa | LBM | R 17,3 mm, 81,7 cm³ | 10,9 / 8,5 | 9,93 / 7,59 kPa | 3 |
| 5 kPa | corrélation | R 17,3 mm, 81,7 cm³ | 1 / 1 | 1,12 / 1,09 kPa | 2 |
| 5 kPa | LBM | R 20,1 mm, 101,2 cm³ | 10,2 / 7,7 | 4,97 / 3,75 kPa | 4 |

Avec 25 kPa, la perte de charge ne contraint pas le design : la géométrie ne change pas,
la simulation modifie les pertes prédites. Avec 5 kPa, la corrélation accepte un
cœur pour lequel la LBM prédit environ 9,9 kPa ; la LBM l’agrandit de 24 % pour tenir le
budget. Comptez 1 à 3 minutes sur CPU, les simulations étant mises en cache par design.
Les limites restent celles de la LBM périodique : `±6 %` en maillage à ces Reynolds,
une seule période, ni raccords, ni extrémités, ni rugosité d’impression.

## Redimensionnement thermo-hydraulique

Avec `thermal=:periodic`, les pertes de charge et la convection de chaque
circuit proviennent du même champ de vitesse. Le solveur mesure la surface
mouillée sur la cellule, puis calcule les deux coefficients de convection
sur leurs labyrinthes respectifs. La résistance de la paroi et la relation
efficacité–NTU restent celles du modèle global à contre-courant. Les
collecteurs gardent une perte forfaitaire.

La recherche utilise les rapports entre valeurs périodiques et corrélations
1D. À pas fixé, elle interpole ces rapports entre les rayons déjà simulés.
Elle recalcule chaque nouveau couple (pas, rayon) avant de le retenir.
Changer uniquement la longueur réutilise les mêmes champs moyens via leurs
coefficients enregistrés. La nouvelle longueur modifie la surface active et
les pertes totales. La construction 3D et le contrôle de connectivité suivent
la convergence du dimensionnement.

### Cas de 5 kW avec les réglages par défaut

```julia
using GaSdf
spec = CompactHXSpec(tpms=:gyroid, wall_t_mm=1.2)
r = solve_compact_hx(spec; thermal=:periodic)
if r.converged
    @show r.sizing
    audit = check_compact_hx_grid(r; n=40)
    @show audit.status audit.changes
end
```

La grille de dimensionnement est de 32³ par cellule, avec une vitesse de
réseau de 0,009 et 16 périodes de mise en régime suivies de 16 de mesure.
Les deux circuits ont chacun un budget de 25 kPa. Le pas retenu vaut 8 mm.

| Itération | Volume (cm³) | Puissance vérifiée (W) | Δp chaud (Pa) | Δp froid (Pa) |
|---:|---:|---:|---:|---:|
| 1 | 58,4 | 2 418 | 15 798 | 11 784 |
| 2 | 194,3 | 6 883 | 4 113 | 3 342 |
| 3 | 141,0 | 5 022 | 3 743 | 2 896 |
| 4 | 141,0 | 5 022 | 3 743 | 2 896 |

Le candidat final (rayon 22,2 mm, longueur 91,088 mm) passe le contrôle
voxel à 0,6 mm. Les résidus thermiques sont inférieurs à 10⁻⁶ et la dérive
de pression vaut 1,65 % côté chaud et 3,34 % côté froid. La quatrième
itération réutilise la simulation précédente. Son résidu nul indique
que la recherche retrouve la même pièce.

À géométrie fixe, le contrôle à 40³ donne **5 448 W** (+8,5 %), **3 605 Pa**
côté chaud (−3,7 %) et **2 768 Pa** côté froid (−4,4 %). Les deux écoulements
passent les contrôles temporels. La variation de puissance de 426 W dépasse
la marge initiale de 22 W et le seuil de sensibilité de 5 %.

La recherche reste locale. Lors d’un essai sans interpolation entre rayons,
la même simulation à 32³ a aussi accepté un cœur de 129,9 cm³ (rayon
19,8857 mm, longueur 104,5497 mm, 5 026 W, 6 714 et 5 340 Pa). Le résultat
de 141,0 cm³ ne constitue donc pas un minimum global.

### Sensibilité à la durée de mesure sur le cœur de 141 cm³

Avec [16 périodes de mise en régime et 16 de mesure](../validation/lbm/hx5kw_results/feedback_141cm3_grids.csv),
la puissance calculée sur le champ moyen atteint 5 486 W à 48³ puis
5 302 W à 64³. À 64³, passer à 32 périodes de mise en régime et 64 de
mesure sur **les deux circuits**
ramène la puissance à **4 592 W**. La baisse de 710 W suffit à inverser la
conclusion sur la cible de 5 kW. Ces deux essais changent à la fois le début
et la durée de la mesure.

Les pertes de charge passent de 3,31 à 3,22 kPa côté chaud et de 2,53 à
2,46 kPa côté froid. Les contrôles hydrauliques ne suffisent donc pas à
établir la stabilité de la prédiction thermique. Sur les mêmes 64 périodes,
le [calcul instationnaire à 64³](../validation/lbm/unsteady/README.md)
donne **8 337 W** en conservant les fluctuations de vitesse. Cette méthode
expérimentale reste séparée du dimensionnement par défaut.

### Raffinement du calcul instationnaire

À protocole identique, la puissance passe de 7 198 W à 48³ à 8 337 W à 64³
puis à **9 051 W à 80³**. Sur le dernier raffinement, les pertes de charge
varient de −3,8 % côté chaud et de −2,4 % côté froid. La puissance varie
encore de +8,6 %, au-delà du seuil de 5 %. Les [résultats par grille](../validation/lbm/unsteady/convergence.csv)
montrent que cette sensibilité persiste sur les 32 dernières périodes.
La convergence thermique et la validation physique restent ouvertes.

### Comparaison hydraulique avec WaterLily

À 48³, le [prototype WaterLily](../validation/waterlily/README.md) prédit
3 291 Pa côté chaud et 2 705 Pa côté froid. Par rapport à la LBM sur la
même grille, les écarts sont de −7,0 % et +1,1 %. À [80³ sur Radeon](../validation/waterlily/results/comparison_80.csv),
les pertes WaterLily sont de 2 825 et 2 394 Pa, soit −8,9 % et −0,54 %
par rapport à la LBM à 80³. L’écart côté chaud persiste. Les deux méthodes
utilisent la même géométrie implicite et les mêmes débits. Le traitement
des parois et de la turbulence diffère. Les collecteurs gardent le même
forfait dans les deux modèles. Cette comparaison porte sur les pertes de
charge et laisse ouverte la validation de la puissance thermique.

### Référence conforme OpenFOAM 1:1 sur le cœur de 141 cm³

Pour s’affranchir des parois cartésiennes en escalier de la LBM et de WaterLily,
une référence indépendante body-fitted (OpenFOAM `v2406`, `snappyHexMesh` sur
le STL exact du gyroïde) a été montée sur la même cellule de 8 mm, aux mêmes
débits (`Q_hot = 5,1042 × 10⁻⁶ m³/s`, `Re = 2 435` ; `Q_cold = 4,9692 × 10⁻⁶ m³/s`,
`Re = 860`) et avec la même formulation thermique périodique sans source volumique
($T_{\text{paroi}} = z$, saut $T(z_{\max}) - T(z_{\min}) = +0,008\ \text{K}$).
Le détail des contrôles indépendants est consigné dans
[validation/openfoam/gyroid/CHECKS.md](../validation/openfoam/gyroid/CHECKS.md).

1. **Suppression de la fuite périodique (`cyclicAMI` → `cyclic` 1:1).**
   Un premier maillage non conforme (`cyclicAMI`, 130k cellules) conservait la
   masse mais perdait `4,9–6,6 %` d’énergie convectée aux faces périodiques.
   Le passage à un maillage conforme 1:1 (`type cyclic;` + `type uniformJump;`,
   appariement des sommets `< 10⁻¹⁸ m`) ferme le bilan sur les flux aux faces
   à `≤ 21 ppm` sur `L3` et `≤ 98 ppm` sur `L4` en stationnaire, et `< 1 ppm`
   en instationnaire (bilan volumique `< 0,66 %` en laminaire et `< 0,48 %` sur
   tous les cas nominaux).
2. **Raffinement stationnaire `c32_L4` côté froid (`1,63M` cellules, `15,63 µm`).**
   Par rapport à `c32_L3` (`402k` cellules, `31,25 µm`), la fraction d’aire paroi
   dépassant $y^+ = 1$ tombe de `12,35 %` à **`0,17 %`** (`99,83 %` de la paroi
   à $y^+ \le 1$, `yplus_avg = 0,331` par faces à `t = 1 200` / `0,295` pondéré
   par aire, $y^+_{\max} = 1,359$ restant en échec au seuil strict `≤ 1`).
   Sur les itérations `800..1 200` ([summary_c32_L4_cold.csv](../validation/openfoam/gyroid/summary_c32_L4_cold.csv)),
   $\Delta p_{\text{cell}}$ passe de `224,1 → 206,5 Pa` (`−7,9 %`) et
   $h_{\text{froid}}$ de `13 675 → 12 109 W/(m²·K)` (`11 962` sur `900..1 200`,
   soit `−11,4 %` à `−12,5 %`). Ces moyennes portant sur des **itérations de
   `simpleFoam` non convergé** (2 instantanés sur `L3`, 5 sur `L4`), cet écart
   est une indication et non une mesure de convergence en maillage. Par ailleurs,
   **le modèle `kOmegaSST` éteint quasi complètement la viscosité turbulente**
   (`volAvg(nut/nu) = 0,0000` sur `L4` froid, `0,0003` sur `L3` froid, `0,0116`
   sur `L3` chaud) : c’est un comportement du modèle RANS (sans prouver que
   l’écoulement réel est laminaire), compatible avec les oscillations de
   `simpleFoam` ; l’instationnarité est ensuite montrée par `pimpleFoam`.
3. **Calculs instationnaires `pimpleFoam` laminaire sur 30 traversées (`c32_L3`).**
   En passant en instationnaire d’ordre 2 (`backward` + `linearUpwind` sur `U` et `T`,
   `CFL ≤ 1`, `T` couplé à chaque pas, `preservePatches (zMin zMax)`), on écarte
   les 10 premières traversées (`FT`) puis on moyenne sur deux fenêtres pré-enregistrées
   égales `W1 = FT 11..20` et `W2 = FT 21..30`
   ([checks_pimple_c32_L3.csv](../validation/openfoam/gyroid/checks_pimple_c32_L3.csv)).
   Les intervalles `±` ci-dessous désignent **l’erreur statistique seule**
   (blocs corrélés de 1 FT, hors erreur de maillage et de schémas) :

| Circuit (`c32_L3`, `FT 11..30`) | $\Delta p_{\text{cell}}$ (Pa) | $\Delta p_{\text{cœur}}$ (Pa) | $\Delta p_{\text{circuit}}$ (Pa) | $h_{\text{paroi}}$ (W/m²·K) | `stor/src` | $y^+_{\max}$ (aire `> 1`) | Statut `check_141cm3.py` |
|---|---:|---:|---:|---:|---:|---:|---|
| **Froid** (`Re = 860`) | `230,44 ± 6,69` | `2 190 ± 64` | `2 271 ± 64` | **`14 597 ± 115`** | `−0,31 %` | `3,29` (`13,7 %`) | PASS sauf `y_plus_max` |
| **Chaud** (`Re = 2 435`) | `204,0 → 231,7` *(moy. `217,9`)* | `2 323 – 2 639` *(W1–W2)* | **`2 406 – 2 721`** *(W1–W2)* | **`19 236 ± 175`** *(W1 `19 006` / W2 `19 469`)* | `−0,75 %` | `7,07` (`64,1 %`) | FAIL `y_plus_max`, `dp_drift` (`12,7 %`), `h_drift` (`2,41 %`) |

- **Puissance estimée sur le cœur de `141 cm³` (`performance_141cm3.jl`) :**
  **`10 898 W`** (`W1 = 10 887 W`, `W2 = 10 908 W`, `U = 7 317 W/(m²·K)`), sous
  les hypothèses du modèle global (cellule périodique répétée, débit uniforme,
  sans mauvaise répartition ni encrassement). En LBM instationnaire, `h_froid`
  progresse encore avec le raffinement (`8 543 / 10 463 / 11 735 W/(m²·K)` et
  `Q = 7 198 / 8 337 / 9 051 W` à `48/64/80³`), dans le même sens sans constituer
  une validation formelle.
- **Robustesse et limites maintenues :** même en gardant tous les `FAIL` de `L3`
  (`y+ > 1` sur `13,7 %` à froid et `64,1 %` à chaud, dérive intermittente de `dp`
  chaud entre W1 et W2, dissipation numérique de `cellLimited + linearUpwind`, et
  indication `L3 → L4` de `−11,4 %` à `−12,5 %` sur itérations `simpleFoam` non
  convergées), **il faudrait multiplier les deux coefficients `h` par `~0,34`
  pour redescendre le cœur de `141 cm³` à `5 kW` (`5 011 W`)**. Plutôt que de
  consacrer plusieurs jours à un `L4` instationnaire sur ce cœur surdimensionné,
  la suite cible directement une **recherche de volume minimal** sous critères
  explicites (budget `25 kPa` par circuit cœur + forfait collecteurs `1,25 ρ v²`,
  **présélection avec décote `× 0,7` sur `h` 1D**, géométrie mesurée et `Δp` LBM
  directe, sans calage sur OpenFOAM ni règle de trois à partir des `10,9 kW`),
  suivie d’une **validation par CFD instationnaire (avec `h` CFD `× 0,7`)** et
  d’une convergence en maillage sur le candidat compact retenu.

### Exemple reproductible sur grille grossière

```sh
julia -t 6 --project=. examples/demo_compact_hx_feedback.jl --periodic --refine
```

Le gyroïde vise 5 kW avec 25 kPa disponibles par circuit. Le calcul utilise
128³ échantillons géométriques, une vitesse de réseau de 0,0075, 16 périodes
de mise en régime puis 16 de mesure et le schéma TVD avec diffusivité
moléculaire. Le dimensionnement à 20³ prend cinq itérations. La pièce
retenue (pas 8 mm, rayon 24,3 mm, longueur 103,2 mm) passe les contrôles
de continuité et de séparation à 0,6 mm par voxel.

| Même cœur de 191,9 cm³ | Q | Δp chaud | Δp froid |
|---|---:|---:|---:|
| Dimensionnement 20³ | 5 028 W | 3 747 Pa | 3 059 Pa |
| Contrôle 24³ | 5 934 W | 3 567 Pa | 2 933 Pa |
| Variation | +18,0 % | −4,8 % | −4,1 % |

Les deux grilles satisfont les contraintes. La puissance varie de 906 W
pour une marge initiale de 28 W. Le contrôle `check_compact_hx_grid` classe
donc la pièce `:grid_sensitive` au seuil choisi de 5 %. Ce critère compare
deux calculs. Il ne borne pas l’erreur physique.

- `:flow_unsettled` arrête la recherche si la dérive de pression atteint 5 %,
  l’erreur de débit atteint 0,5 %, la conservation de masse échoue ou la
  pression calculée est non positive.
- `:heat_unconverged` signale un échec du calcul thermique, dont les critères
  incluent le résidu et le bilan énergétique. Les deux arrêts conservent
  les diagnostics dans `history[end].lbm` et ne rendent aucun modèle final.
- `:converged` concerne le dimensionnement à la grille choisie. Le contrôle
  séparé sur grille plus fine indique `:constraints_failed` si la pièce manque
  une cible, `:grid_sensitive` si la variation dépasse le seuil, ou
  `:within_tolerance` si les deux conditions passent.

Une [comparaison avec l’éprouvette de Dutkowski et al.](../validation/dutkowski_2025/README.md#comparaison-indépendante-du-modèle-périodique)
applique ces mêmes calculs à une géométrie rectangulaire imposée, à faible
débit et sans ajustement sur les données. Les écarts de pression restent
inexpliqués. La validation expérimentale du dimensionnement à 5 kW reste ouverte.

## Reproduire les résultats

Depuis la racine du dépôt, ces commandes lancent respectivement la boucle
géométrique, la comparaison expérimentale, l’ajustement sur les simulations
archivées et le calcul des deux circuits à 5 kW.

```sh
julia -t 6 --project=. examples/demo_compact_hx_feedback.jl
julia --project=. validation/dutkowski_2025/benchmark.jl
julia --project=. validation/lbm/friction.jl
julia -t 6 --project=. validation/lbm/hx5kw.jl
```

Le [dernier script](../validation/lbm/hx5kw.jl) utilise un réseau D3Q19 à deux temps
de relaxation (`collision=:trt`, paramètre magique `Λ = 3/16` exact) avec une
relaxation locale de [Smagorinsky](https://discovery.ucl.ac.uk/id/eprint/10172543/1/065115_1_5.0153526.pdf#page=4)
dans sa variante « shear-improved » de Lévêque et al. (J. Fluid Mech. 570, 2007), qui
retranche la moyenne glissante locale du cisaillement sur une traversée (`sgs_window = 1`)
(la variante [régularisée](https://arxiv.org/abs/physics/0506157) reste accessible via
`collision=:regularized`). Il écarte 12 temps de traversée et moyenne sur les 16
suivants en `24³`, puis passe à 32 et 32 sur `32³` et `40³`. Un calcul en volumes
finis en déduit les coefficients de convection avec une température de paroi
croissant de 1 K/m. Les champs et historiques vont dans `output/lbm/hx5kw/`.

Les tableaux archivés donnent les [pressions](../validation/lbm/hx5kw_results/hydraulics.csv),
la [convection](../validation/lbm/hx5kw_results/heat.csv) et la
[puissance](../validation/lbm/hx5kw_results/duty.csv). Le drapeau
`flow_settled` concerne uniquement les contrôles temporels et le débit.
Pour refaire les contrôles supplémentaires à Re 105 dans Julia, exécuter

```julia
include("validation/lbm/hx5kw.jl")
HX5kW.overlap_check(; collision=:trt, smagorinsky=0.0)
HX5kW.overlap_check(; collision=:trt, sgs=:smagorinsky)      # +17,5 %
HX5kW.overlap_check(; collision=:trt, sgs=:shear_improved)   # défaut, +0,008 %
HX5kW.overlap_check(; collision=:regularized, lattice_speed=0.011, smagorinsky=0.0)
```
