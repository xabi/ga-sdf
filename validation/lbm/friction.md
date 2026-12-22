# Frottement dans un gyroïde périodique

Sur les six points réservés à 48³, l’erreur relative absolue moyenne par rapport au LBM passe de 73,10 % avec le modèle 1D à 3,08 % avec la loi géométrique. Un multiplicateur unique ajusté sur les mêmes données atteint 2,88 %. L’écart entre ces deux estimations est faible devant la sensibilité au maillage. Le dimensionneur conserve par défaut sa loi actuelle (`solve_compact_hx(spec; friction=:lbm)` la remplace par une LBM périodique au point de fonctionnement), et `audit_hx_friction` (émis en avertissement par `size_compact_hx` et `solve_compact_hx`) signale l’écart à cette loi dans son domaine, et l’absence de validation en dehors.

## Utilisation

```julia
using GaSdf

Re = 65.0
ratio = 0.9 / 18.0
f = gyroid_lbm_friction(Re, ratio)                 # ≈ 5.477
f_scaled = gyroid_lbm_friction(Re, ratio; model=:scaled)
```

Le résultat est le facteur de Darcy d’un seul circuit du cœur. Pour calculer la chute de pression en Pa, utiliser `darcy_pressure_drop(f, L_m, Dh_m, ρ, v)`. La longueur axiale du cœur est `L_m`. Le diamètre hydraulique `Dh_m` vient du volume du circuit et de sa surface mouillée. La vitesse `v` vaut le débit volumique divisé par le produit de la section frontale et de la porosité de ce circuit. Le Reynolds suit `Re = ρ v Dh / μ`. On garde ces mêmes références pour toutes les lois.

Les limites de l’API sont 35 ≤ Re ≤ 105 et 0,025 ≤ épaisseur/période ≤ 0,15. Elles délimitent l’ajustement. Les raccords, les extrémités, la rugosité d’impression et les autres topologies restent hors du modèle.

## Protocole

Le [solveur LBM à débit imposé](README.md) simule de l’eau à 20 °C dans une seule période du circuit froid. La géométrie de référence est mesurée à 128³. Le débit est calculé à partir du Reynolds cible et le pas de temps vise une vitesse moyenne de 0,011 en unités réseau. Les contrôles portent sur le résidu, le débit, le nombre de Mach, la masse et la densité.

La séparation des données se fait par rapport géométrique `r = épaisseur / période`. Une simple mise à l’échelle de la même forme ne constitue pas un nouveau cas de test.

| Usage | Période et épaisseur (mm) | r | Re | Grille LBM |
|---|---|---|---|---|
| Ajustement | 20 et 0,5 | 0,025 | 35, 50, 80, 105 | 32³ |
| Ajustement | 16 et 1,2 | 0,075 | 35, 50, 80, 105 | 32³ |
| Ajustement | 8 et 1,2 | 0,150 | 35, 50, 80, 105 | 32³ |
| Test | 18 et 0,9 | 0,050 | 40, 65, 95 | 32³ et 48³ |
| Test | 10 et 1,2 | 0,120 | 40, 65, 95 | 32³ et 48³ |

Chaque simulation fournit `f_LBM = 2 Δp Dh / (ρ v² période)` en unités SI. On minimise sur les 12 cas d’ajustement la somme des carrés de `f / f_LBM − 1`. Les coefficients de la loi géométrique ont été fixés avant les simulations réservées. La forme choisie sépare un terme en 1/Re et un terme constant à géométrie donnée.

```text
f_géométrie = (227,047662 − 255,540464 r) / Re + 1,984085 + 3,932280 r
f_1D        = 48 / Re + 1,65 Re^(−0,18)
f_échelle   = 3,633448 f_1D
```

Le facteur 3,5 provient de la première comparaison sur un seul gyroïde. Pour vérifier l’apport des quatre paramètres, on a ajouté après les premiers résultats un autre comparateur à un paramètre. Le facteur 3,633448 minimise la même erreur quadratique relative sur les seuls cas d’ajustement. Aucun coefficient n’est choisi en fonction des pressions réservées.

## Résultats

Les valeurs sont les moyennes des erreurs relatives absolues sur le facteur de Darcy, équivalentes aux erreurs sur la pression à débit et géométrie fixés. Les deux grilles de test représentent les mêmes six conditions physiques.

| Cas | 1D | 1D × 3,5 | 1D × 3,633448 | Loi géométrique |
|---|---:|---:|---:|---:|
| Ajustement, 32³ | 72,51 % | 4,27 % | 2,55 % | 2,53 % |
| Test, 32³ | 73,38 % | 6,82 % | 3,27 % | 3,43 % |
| Test, 48³ | 73,10 % | 5,85 % | 2,88 % | 3,08 % |

| r | Re | f LBM à 48³ | f géométrie | Erreur signée géométrie | Erreur signée × 3,633448 |
|---:|---:|---:|---:|---:|---:|
| 0,05 | 40 | 7,460 | 7,537 | +1,04 % | −0,18 % |
| 0,05 | 65 | 5,548 | 5,477 | −1,28 % | −0,67 % |
| 0,05 | 95 | 4,395 | 4,436 | +0,93 % | +1,86 % |
| 0,12 | 40 | 7,567 | 7,366 | −2,66 % | −1,59 % |
| 0,12 | 65 | 5,829 | 5,477 | −6,04 % | −5,45 % |
| 0,12 | 95 | 4,840 | 4,523 | −6,55 % | −7,50 % |

La variation absolue de la référence LBM entre 32³ et 48³ va de 0,66 à 4,09 %. Les deux formules sous-estiment la perte de charge du gyroïde le plus épais des deux cas de test aux deux Reynolds les plus élevés. Ces tests vérifient l’interpolation sur deux formes dans un même simulateur. Ils ne mesurent pas la précision sur une pièce imprimée.

## Reproduction

Pour recalculer les coefficients et les erreurs depuis [les 24 simulations archivées](friction_samples.csv), lancer

```sh
julia --project=. validation/lbm/friction.jl
```

Pour régénérer les simulations et recalculer le rapport, lancer

```sh
julia -t 6 --project=. validation/lbm/friction.jl --simulate
```

Le fichier `output/lbm/friction/predictions.csv` détaille les erreurs signées en pourcentage. Le mode `--simulate` écrit aussi `samples.csv` dans le même dossier. L’archive et les coefficients de la bibliothèque restent inchangés. Dans les données brutes, `speed` est en m/s, `target` en m³/s, `dp_lbm` en Pa par période, `Dh_m` en mètres. Les erreurs numériques du solveur sont des fractions.
