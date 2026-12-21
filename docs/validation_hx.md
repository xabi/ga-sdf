# L’échangeur gyroïde peut-il transférer 5 kW ?

Point d’étape du 21 décembre 2026

**On garde le cœur de 34,5 mm de diamètre et 87,4 mm de longueur comme candidat.**
Le dimensionneur prévoit 5 033 W, soit seulement 33 W de marge. Avec la même
géométrie et les mêmes débits, le nouveau calcul thermique change de près de
700 W quand on affine la grille une dernière fois. On ne sait donc pas encore
si le cœur atteint 5 kW, ni de combien il faudrait le rallonger.

**La perte de charge mérite une vérification en priorité.** Pour le cœur seul,
le dimensionneur prévoit moins de 1 kPa par circuit. Les simulations donnent
entre 11 et 19 kPa selon la grille et le circuit. Les raccords et collecteurs
s’ajoutent à cette perte. La limite de 25 kPa par circuit reste à vérifier
sur l’échangeur complet.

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

| Calcul | Perte côté froid | Perte côté chaud | Puissance estimée |
|---|---:|---:|---:|
| Dimensionneur avec géométrie mesurée | 0,87 kPa | 0,89 kPa | 5 033 W |
| Simulation 24³ | 14,66 kPa | 18,57 kPa | 3 083 W |
| Simulation 32³ | 12,34 kPa | 15,64 kPa | 3 862 W |
| Simulation 40³, côté chaud encore instable | 11,11 kPa | 14,01 kPa | 4 555 W |

Le dimensionneur ajoute un forfait pour les collecteurs, portant ses estimations
à 1,09 et 1,12 kPa. Pour les simulations, on répartit uniformément le débit
sur la section frontale. On multiplie la perte par période par le nombre de
périodes sur le trajet du modèle, soit 69,8 mm côté froid et 87,4 mm côté chaud
divisés par 8 mm. Les effets de bord, les raccords et la distribution entre
passages restent hors du calcul.

**Comment lire la dernière ligne ?** La puissance augmente de 18 % entre les
deux dernières grilles. Même en doublant la durée de l’essai à 40³, la pression
moyenne change de 5,6 % côté chaud entre les deux moitiés de la mesure. Le
seuil choisi est de 5 %. Les 4 555 W dépendent donc d’un écoulement encore
incertain et d’une grille trop grossière pour conclure. Les trois puissances
ne définissent pas un intervalle de confiance.

## Ce que les contrôles établissent

- **Tube droit.** À Re 8 avec 64 points sur le diamètre, la pression calculée
  diffère de 0,34 % de la solution de Poiseuille. Le nombre de Nusselt, qui
  mesure le transfert thermique, vaut 4,362 pour une valeur attendue de 4,364.
  Les tests couvrent aussi [deux plaques parallèles](https://ocw.nthu.edu.tw/ocw/upload/77/896/HTchap8.pdf#page=16).
- **Gyroïde.** À Re 105 sur la même grille 32³ et au même débit, l’ancien
  calcul à deux temps de relaxation (TRT) donne 4,79 Pa par période et le
  calcul régularisé 8,17 Pa, soit **+71 %**. En changeant la vitesse en unités
  réseau de 0,009 à 0,011, on obtient 7,93 Pa, puis 7,19 Pa en désactivant
  Smagorinsky. Ces deux changements ne suffisent pas à réconcilier les méthodes.
- **Chaleur.** Les bilans d’énergie numériques se ferment à mieux que 10⁻⁶.
  Le calcul transporte la chaleur sur la vitesse moyenne de chaque circuit,
  avec diffusion moléculaire et un schéma amont du premier ordre. Les nombres
  de Péclet locaux maximaux dépassent 1 700. La diffusion numérique peut donc
  peser lourd. Le calcul ignore le transport de chaleur par les fluctuations
  de vitesse. La conduction dans la paroi et la puissance à contre-courant
  restent calculées par le modèle global de l’échangeur.

**Suite recommandée** — Reprendre d’abord le cas à Re 105 en faisant varier
le pas de temps et la résolution à géométrie constante. Une fois l’écart de
pression compris, vérifier la stabilité du calcul thermique quand on affine
la grille et qu’on change le schéma de transport. Ces contrôles numériques
précèdent toute modification des lois du dimensionneur. Une mesure indépendante
sur une géométrie comparable reste nécessaire pour évaluer l’erreur physique.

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

Le [dernier script](../validation/lbm/hx5kw.jl) utilise un réseau D3Q19
[régularisé](https://arxiv.org/abs/physics/0506157) avec une relaxation locale
de [Smagorinsky](https://discovery.ucl.ac.uk/id/eprint/10172543/1/065115_1_5.0153526.pdf#page=4).
Il écarte 12 temps de traversée et moyenne sur les 16 suivants, puis passe
à 24 et 32 sur la grille 40³. Un calcul en volumes finis en déduit les
coefficients de convection avec une température de paroi croissant de 1 K/m.
Les champs et historiques vont dans `output/lbm/hx5kw/`.

Les tableaux archivés donnent les [pressions](../validation/lbm/hx5kw_results/hydraulics.csv),
la [convection](../validation/lbm/hx5kw_results/heat.csv) et la
[puissance](../validation/lbm/hx5kw_results/duty.csv). Le drapeau
`flow_settled` concerne uniquement les contrôles temporels et le débit.
Pour refaire les contrôles supplémentaires à Re 105 dans Julia, exécuter

```julia
include("validation/lbm/hx5kw.jl")
HX5kW.overlap_check(; lattice_speed=0.011)
HX5kW.overlap_check(; lattice_speed=0.011, smagorinsky=0.0)
```
