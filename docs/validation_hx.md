# L’échangeur gyroïde peut-il transférer 5 kW ?

Point d’étape du 21 décembre 2026

**On garde le cœur de 34,5 mm de diamètre et 87,4 mm de longueur comme candidat.**
Le dimensionneur prévoit 5 033 W, soit seulement 33 W de marge. En passant au
schéma convectif **van Leer TVD d’ordre 2** (`scheme=:tvd`, diffusion moléculaire
seule), la puissance estimée évolue de `2 878 → 3 286 → 3 587 W` entre `24³`, `32³`
et `40³` (`+9,2 %` sur le dernier pas, deux fois moins sensible qu’en upwind 1er ordre
qui montait artificiellement à `4 682 W`), tandis que l’ajout de la diffusivité
turbulente sous-maille (`Pr_t = 0,85`) fait remonter la puissance à `3 760 W` dès
`32³` tout en révélant la limite de résolution de la couche limite thermique à la paroi.
On ne peut donc pas encore conclure sans fonction de paroi thermique ou maillage
nettement plus fin près de la paroi.

**La perte de charge du cœur converge désormais proprement avec TRT + Smagorinsky (`Λ = 3/16`), autour de 7,3 kPa (froid) et 9,2 kPa (chaud).**
Pour le cœur seul, le dimensionneur 1D prévoit moins de 1 kPa par circuit. L’ancien solveur régularisé surestimait fortement la perte (11 à 19 kPa) à cause d’une dissipation numérique en `O(Δx²/Δt)` sur les parois en escalier à bas `τ → 0,5⁺`. Avec `collision=:trt` par défaut dans `lbm_mean_flow`, les pressions convergent à `±1 %` entre `32³` et `40³` (`7,25 → 7,33 kPa` côté froid, `9,17 → 9,15 kPa` côté chaud, tous les cas stabilisés). Les raccords et collecteurs s’ajoutent à cette perte ; la limite de 25 kPa par circuit laisse donc une marge confortable mais reste à vérifier sur l’échangeur complet.

## Ce qui a changé dans GaSdf

1. **On mesure la forme réellement générée.** `measure_tpms_cell` calcule le
   volume ouvert à chaque fluide et les surfaces de la paroi sur une période.
   Avec `solve_compact_hx`, ces mesures alimentent une nouvelle recherche de
   dimensions. On vérifie ensuite que les deux chemins sont ouverts et séparés
   dans la géométrie discrétisée. C’est la boucle de rétroaction disponible.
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
   Les lois de pression et de convection du dimensionneur restent inchangées.

## Même pièce, trois grilles

L’eau entre à 80 °C et à 20 °C, à 0,12 kg/s de chaque côté. Le pas du gyroïde
vaut 8 mm, la paroi nominale 1,2 mm et la longueur active 61,2 mm. Les Reynolds
de référence valent 1 424 côté froid et 4 030 côté chaud. Ils caractérisent
l’écoulement à partir de la vitesse dans chaque passage et du diamètre
hydraulique de 3,40 mm.

Chaque grille décrit **une seule période** du gyroïde. Passer de 24³ à 40³
augmente le nombre de points dans cette même cellule. Les pressions du tableau
concernent le cœur seul, y compris pour le modèle de dimensionnement.

| Calcul (`collision=:trt`, `Cs=0,17`) | Perte froid | Perte chaud | `Q` TVD (paroi mol.) | `Q` TVD + Kader | `Q` upwind 1er ordre |
|---|---:|---:|---:|---:|---:|
| Dimensionneur avec géométrie mesurée | 0,87 kPa | 0,89 kPa | 5 033 W | 5 033 W | 5 033 W |
| Simulation 24³ (dérive 0,7 % / 0,7 %) | 7,52 kPa | 9,58 kPa | 2 878 W | 3 971 W | 3 147 W |
| Simulation 32³ (dérive 0,9 % / 0,2 %) | 7,25 kPa | 9,17 kPa | 3 286 W | 4 037 W | 3 935 W |
| Simulation 40³ (dérive 0,04 % / 2,4 %) | 7,33 kPa | 9,15 kPa | 3 587 W | 4 172 W | 4 682 W |

Le dimensionneur ajoute un forfait pour les collecteurs, portant ses estimations
à 1,09 et 1,12 kPa. Pour les simulations, on répartit uniformément le débit
sur la section frontale. On multiplie la perte par période par le nombre de
périodes sur le trajet du modèle, soit 69,8 mm côté froid et 87,4 mm côté chaud
divisés par 8 mm. Les effets de bord, les raccords et la distribution entre
passages restent hors du calcul.

**Comment lire la dernière ligne ?** Sur le plan hydraulique, les deux circuits
sont stabilisés (`flow_settled = true`, dérive `0,04 %` côté froid et `2,4 %` côté
chaud, variation `32³ → 40³` de `+1,1 %` et `−0,2 %`). Côté thermique :
- Le schéma **van Leer TVD d’ordre 2** divise par deux la sensibilité au maillage
  par rapport à l’upwind 1er ordre (`+9,2 %` vs `+19,0 %` entre `32³` et `40³`).
- L’ajout de la **loi de paroi thermique de Kader (1981)** (`wall_model=:kader`,
  exacte en laminaire où `y⁺ → 0`) stabilise fortement la puissance entre `24³`,
  `32³` et `40³` (`3 971 → 4 037 → 4 172 W`, soit `+1,7 %` puis `+3,3 %`, avec
  `Nu_chaud ≈ 44,5` quasi constant à `±1,4 %`).
- En couplant Kader + diffusivité turbulente interne (`Pr_t = 0,85`), la puissance
  atteint `4 251 W` (`24³`) et `4 636 W` (`32³`, `Pe_max = 36–40`), très proche
  de la prédiction 1D (`5 033 W`), tout en restant une approximation de paroi plane
  à confronter à une CFD résolue en paroi (ex. OpenFOAM) ou à un essai physique.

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
  - `Cs = 0,17` donne `5,629 Pa` (`+17,5 %` purement dû à Smagorinsky), invariant à `0,014 %`
    quand `u_lat` varie de `0,005` à `0,011`.
- **Chaleur.** Les bilans d’énergie numériques se ferment à mieux que 10⁻⁶
  (`10⁻⁹` typiquement) avec le schéma conservatif **van Leer TVD d’ordre 2** par
  correction différée (`scheme=:tvd`, `scheme=:upwind` conservé en option).
  `lbm_mean_flow` enregistre aussi la viscosité sous-maille moyenne `nu_sgs_m2_s`,
  couplable dans `periodic_heat(...; Pr_t=0.85)`. La conduction dans la paroi et
  la puissance à contre-courant restent calculées par le modèle global de l’échangeur.

**Suite recommandée** — L’hydraulique du cœur périodique (`~7,3` et `9,2 kPa`) et
l’advection d’ordre 2 étant maintenant en place, le dernier verrou thermique à
`Re = 1 400–4 000` dans l’eau (`Pr = 2,2–7,0`) est la résolution de la sous-couche
thermique de paroi (`δ_T < Δx/2` sur `24³–40³`) : ajouter une loi de paroi thermique
(Kader / Jayatilleke) ou résoudre une grille beaucoup plus fine près des parois,
et confronter à une mesure expérimentale indépendante sur le cœur seul.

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
HX5kW.overlap_check(; collision=:regularized, lattice_speed=0.011, smagorinsky=0.0)
```
