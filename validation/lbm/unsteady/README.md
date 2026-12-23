# Convection sur le gyroïde de 141 cm³

Cette expérience compare deux manières de calculer la convection à partir
du même écoulement dans une cellule périodique. Dans les deux cas, on garde
le cœur de rayon 22,2 mm, de longueur 91,088 mm et de pas 8 mm. La paroi
nominale fait 1,2 mm. Les débits d’eau sont de 0,12 kg/s par circuit.

## Sensibilité au maillage en régime instationnaire

**La puissance reste sensible à la grille à 80³.** Elle augmente de 15,8 %
entre 48³ et 64³ puis de 8,6 % entre 64³ et 80³. Ce dernier écart de
714 W dépasse encore le seuil de 5 % utilisé par `check_compact_hx_grid`.
Les deux pertes de charge passent sous ce seuil sur la dernière paire.

| Grille | Pas (µm) | Q (W) | h chaud (W/m²/K) | h froid (W/m²/K) | Δp chaud (kPa) | Δp froid (kPa) |
|---|---:|---:|---:|---:|---:|---:|
| 48³ | 166,7 | 7 198 | 9 454 | 8 543 | 3,54 | 2,68 |
| 64³ | 125 | 8 337 | 11 617 | 10 463 | 3,22 | 2,46 |
| 80³ | 100 | 9 051 | 13 175 | 11 735 | 3,10 | 2,41 |
| 48³ → 64³ | | +15,8 % | +22,9 % | +22,5 % | −8,9 % | −7,9 % |
| 64³ → 80³ | | +8,6 % | +13,4 % | +12,2 % | −3,8 % | −2,4 % |

Chaque variation est rapportée à la grille la plus grossière de la paire.
Les [résultats détaillés](convergence.csv) utilisent 56 champs de vitesse
par période. Sur chacune des trois grilles, l’écart entre les puissances
des deux moitiés de la mesure reste inférieur à 0,2 % de la puissance
sur 64 périodes. Sur les seules 32 dernières périodes, la variation entre
64³ et 80³ reste de +8,7 %. Le bilan thermique avec stockage se ferme
à moins de 5 × 10⁻¹⁵ en valeur relative par période.

Ces contrôles portent sur le même cœur et les mêmes débits. Le raffinement
modifie à la fois la représentation des parois par les voxels, les échelles
d’écoulement résolues et le pas de temps à vitesse de réseau fixée.
Les rapports de raffinement diffèrent (1,33 puis 1,25). La diminution des
écarts ne suffit donc pas à établir un ordre de convergence ni à borner
l’erreur sur les 9 051 W. Les trois puissances dépassent la cible de 5 kW
dans ce modèle. Il reste à vérifier la prédiction sur une grille plus fine
et par des mesures avant de réduire le volume.

## Résultats à 64³

Avec des entrées à 80 °C et 20 °C, **la prédiction passe de 4 592 à
8 337 W** (+81,6 %) quand on conserve les fluctuations de vitesse pendant
le calcul thermique. Les deux méthodes utilisent les mêmes 64 périodes.
La puissance est celle du modèle global alimenté par les deux coefficients
de convection obtenus sur la cellule.

| Calcul thermique | h chaud (W/m²/K) | h froid (W/m²/K) | Q sur 64 périodes | Q sur les 32 premières | Q sur les 32 dernières |
|---|---:|---:|---:|---:|---:|
| Stationnaire sur la vitesse moyenne | 5 349 | 4 831 | 4 592 W | 4 920 W | 4 683 W |
| Instationnaire, 56 champs par période | 11 617 | 10 463 | 8 337 W | 8 344 W | 8 328 W |
| Instationnaire, 28 champs par période | 11 574 | 10 436 | 8 319 W | 8 327 W | 8 310 W |

Les coefficients du tableau portent sur 64 périodes. Le [CSV détaillé](comparison.csv)
donne aussi ceux des demi-fenêtres. Pour chaque fenêtre stationnaire, on
recalcule le champ moyen puis la température. Cette opération non linéaire
explique pourquoi les 4 592 W ne sont pas la moyenne des deux demi-fenêtres.

À 56 champs par période, la variation du stock de déficit thermique rapportée
à la source passe de −2,38 % à −0,006 % côté chaud et de −3,71 % à −0,23 %
côté froid entre les deux moitiés. Retenir la dernière moitié réduit la
puissance de 0,10 % par rapport aux 64 périodes. Diviser par deux la cadence
des champs sur 64 périodes la réduit de 0,21 %. L’erreur relative du bilan
avec stockage reste inférieure à 4 × 10⁻¹⁵ par période sur ces quatre calculs.

La thermique est passive. Toutes les lignes utilisent les pertes de charge
moyennes sur 64 périodes, soit 3,22 kPa côté chaud et 2,46 kPa côté froid
pour 25 kPa disponibles par circuit. La dérive de pression dans la cellule
atteint respectivement 2,76 % et 1,60 %. Le Mach maximal côté chaud (0,0994)
est proche de 0,1.

La moyenne des vitesses avant le calcul thermique supprime une partie du
transport associé aux fluctuations. Le choix du modèle change ici la réponse
sur les 5 kW.

## Reproduire les calculs

Depuis la racine du dépôt, avec Julia et le projet GaSdf actif, exécuter

```sh
julia --project=. validation/lbm/unsteady/test.jl
for n in 48 64 80; do
    HX_GRID=$n julia --project=. -t 8 validation/lbm/unsteady/capture.jl hot cold
    for side in hot cold; do
        HX_GRID=$n julia --project=. validation/lbm/unsteady/replay.jl "$side" 1
    done
done
julia --project=. validation/lbm/unsteady/convergence.jl
```

Le contrôle complémentaire de cadence à 64³ réutilise la capture précédente.
Sans variable `HX_GRID`, les scripts travaillent à 64³.

```sh
for side in hot cold; do
    julia --project=. validation/lbm/unsteady/replay.jl "$side" 2
done
julia --project=. validation/lbm/unsteady/compare.jl
```

Le répertoire `output/lbm/unsteady_141cm3/` contient les champs de vitesse,
les historiques par période et les comparatifs CSV. Le cas à 64³ occupe
la racine, les deux autres occupent les sous-répertoires `n48/` et `n80/`.
Prévoir environ 30 Go pour les six séries de champs. Les fichiers `.bin`
contiennent les trois composantes
en m/s au format Float32 natif, dans l’ordre `findall(mask)` à chaque instant.
Les fichiers Julia `.jls` sont des caches locaux. Chaque nouvelle capture de
l’un des circuits nécessite de rejouer la thermique sur cette grille pour ce circuit.

## Protocole

1. **Hydraulique.** Le calcul D3Q19 TRT avec Smagorinsky à cisaillement
   corrigé utilise une vitesse de réseau de 0,009. Il écarte 32 périodes et
   moyenne les 64 suivantes. Chaque période compte 56 contrôles espacés de
   96, 128 ou 160 pas LBM selon la grille (48³, 64³ ou 80³). Le
   rappel `on_sample` enregistre les vitesses instantanées
   sans modifier la moyenne accumulée en Float64.
2. **Référence stationnaire.** Pour chaque circuit, `periodic_heat` calcule le
   coefficient de convection sur les vitesses moyennes de ces 64 périodes.
3. **Transport instationnaire.** La moyenne des périodes 17 à 32 initialise le
   déficit de température par un calcul stationnaire. On rejoue ces 16 périodes
   pour amorcer le champ thermique puis on mesure sur les périodes 33 à 96.
   On projette les flux aux faces en imposant une divergence nulle et on
   rétablit le débit axial instantané. Le même graphe de Poisson sert à
   chaque instant, avec une factorisation de Cholesky réutilisée.
4. **Sensibilité temporelle.** La première série emploie les 56 champs par
   période, la seconde en prend un sur deux. Les flux sont interpolés
   linéairement entre champs. Le transport avance par Runge–Kutta explicite
   à deux étapes (SSP-RK2). Le pas est subdivisé pour limiter à 0,4 le
   produit du pas de temps et du taux maximal de sortie, diffusion comprise.
   Les deux calculs conservent le même modèle de paroi moléculaire, la
   même diffusion moléculaire et le même limiteur de van Leer que la référence.

Pour le déficit θ = T_paroi − T_fluide, le gradient axial de paroi de 1 K/m
donne un terme source égal à la vitesse axiale multipliée par ce gradient.
Chaque flux sortant entre deux voxels est ajouté au voisin. Pour vérifier le
bilan global, on compare l’intégrale de la source à la somme du flux de paroi
intégré et de la variation du stock thermique. Une petite erreur de bilan
peut ainsi coexister avec un stock encore variable.

Sur chaque fenêtre, le déficit moyen du fluide est le rapport des intégrales
de Σ(v_z θ) et de Σv_z. Ce calcul garde la corrélation entre vitesse et
température. Le coefficient de convection est le flux thermique moyen à la
paroi divisé par la surface mouillée puis par ce déficit. Les calculs de
puissance réutilisent les résistances globales et la relation efficacité–NTU
de l’échangeur. Les pertes de charge proviennent toujours du même calcul LBM.

Les essais couvrent un écoulement établi entre plaques, un débit variable,
la conservation de l’énergie avec stockage, l’équivalence de la projection
sur un gyroïde et le raffinement en temps sur un champ variable. La comparaison
entre les deux cadences mesure une sensibilité. Elle ne résout ni les
fluctuations au-delà de la cadence enregistrée, ni les effets des collecteurs
ou de la conduction tridimensionnelle dans la paroi.
