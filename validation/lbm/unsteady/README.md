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

## Sensibilité à 48³ sur le même cœur

**Le traitement de paroi est le premier point à vérifier.** Pondérer la
conductance des faces par le rapport des aires réduit la puissance de 26,04 %
avec les vitesses LBM et de 25,94 % avec les vitesses WaterLily. À paroi
inchangée, remplacer les vitesses LBM par les vitesses WaterLily modifie la
puissance de −2,33 % en référence et de −2,20 % avec pondération.

| Vitesses | Conductance de paroi | h chaud (W/m²/K) | h froid (W/m²/K) | Q (W) | Q sur les 32 dernières périodes (W) |
|---|---|---:|---:|---:|---:|
| LBM | Référence | 9 454 | 8 543 | 7 198 | 7 202 |
| LBM, Cs chaud à 0,15 | Référence | 9 500 | 8 543 | 7 210 | 7 212 |
| WaterLily | Référence | 9 187 | 8 252 | 7 030 | 7 028 |
| LBM | Pondérée | 6 414 | 5 777 | 5 323 | 5 328 |
| WaterLily | Pondérée | 6 255 | 5 608 | 5 206 | 5 207 |

Les [cinq calculs](sensitivity.csv) utilisent le même solveur thermique CPU.
L’écart entre demi-fenêtres reste sous 0,2 % de la puissance moyenne et
l’erreur relative du bilan avec stockage sous 8 × 10⁻¹⁵ par période.
L’accord entre sources de vitesse laisse ouverte l’erreur commune de paroi.
Les 5 206 W ne constituent donc pas une borne basse garantie. Pour tester
la géométrie, on peut comparer un canal entre plaques aligné puis incliné
à solution analytique identique, en traitant localement la surface de
chaque portion de paroi et sa distance normale au centre du voxel.

### Modèle sous-maille du circuit chaud

À vitesse de réseau identique (0,009), abaisser le coefficient de Smagorinsky
de 0,17 à 0,15 réduit la perte de charge de 303,49 à 293,36 Pa par cellule
(−3,34 %). La moyenne de ν_SGS/ν sur les sites fluides passe de 6,01 à 5,43.
Les quatre blocs successifs de 16 périodes donnent 302,71 / 303,82 / 302,23 /
305,19 Pa à 0,17 et 294,22 / 291,06 / 292,59 / 295,57 Pa à 0,15.
À 0,15, le Mach maximal vaut 0,0881 et la dérive de pression 0,49 %.
Le froid garde son calcul de référence à 0,17.

L’écart à WaterLily (281,77 Pa) passe de 21,72 à 11,58 Pa. La réduction
représente 47 % de l’écart initial sur cette grille. On ne peut pas attribuer
une fraction précise du biais au modèle sous-maille. Les tentatives à 0,085
et 0,12 ont franchi le seuil de Mach 0,1 pendant la mise en régime
(0,1213 et 0,1017). On les exclut de la comparaison.

### Vitesses WaterLily et traitement thermique de la paroi

La capture CPU vérifie le signe du champ implicite aux 110 592 centres de
chaque circuit. Les deux masques coïncident et donnent chacun 33 712 voxels
fluides et 95 904 faces ouvertes. Pour chaque liaison orientée de i vers j,
la composante MAC de WaterLily est prise sur la face gauche de j, y compris
au raccord périodique. Seule l’initialisation stationnaire utilise une
reconstruction aux centres. La capture retrouve les pressions et nombres
de pas du [calcul hydraulique à 48³](../../waterlily/README.md).

On interpole les deux états qui encadrent chaque instant de capture.
Une période WaterLily vaut une traversée à vitesse moyenne de pore, contre
1,008 traversée en LBM. Les deux séries utilisent 56 champs par période.
La projection annule la divergence sur le masque puis rétablit le débit
instantané intégré sur toutes les faces axiales, bande BDIM comprise.
Les colonnes `scale` et `correction` donnent les moyennes sur la mesure du
facteur de remise au débit et de la norme L² de la modification totale
rapportée à celle des vitesses initiales sur les faces ouvertes.
La remise au débit multiplie les vitesses projetées par 1,0214 côté
chaud et 1,0212 côté froid. Les corrections totales valent respectivement
3,47 % et 3,41 %. Le débit moyen déduit de la chaleur et du stockage
s’écarte de moins de 0,005 % de la cible sur chaque circuit.

Chaque circuit présente 10 464 faces de paroi de surface Δx², soit 290,67 mm²
contre 184,14 mm² d’aire mouillée mesurée sur la géométrie. L’option `--area`
multiplie uniquement la conductance diffusive de ces faces par 0,63351 et
adapte la borne de stabilité explicite. La demi-maille à la paroi, les pentes
d’advection, les vitesses, l’état initial et la normalisation de h par
l’aire mesurée restent inchangés. Cette pondération uniforme sert à tester
la sensibilité. Elle ignore l’orientation et la distance locales à la paroi.
Le rapport d’aires varie peu (0,63442 à 64³ et 0,63725 à 80³). Sa variation
seule explique difficilement la hausse de puissance avec le raffinement.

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

### Comparaison des cinq variantes à 48³

Après la référence LBM à 48³, utiliser le projet WaterLily pour la capture MAC
et le projet principal pour le transport thermique. Les données supplémentaires
occupent environ 5,3 Go dans `n48/cs0.15/` et `n48/mac/`. Chaque champ MAC
contient les vitesses normales aux faces ouvertes dans l’ordre du graphe
(axes x, y, z), puis la somme des vitesses axiales du domaine entier,
en m/s au format Float32.

```sh
(
    export HX_GRID=48
    HX_CS=0.15 julia --project=. -t 3 validation/lbm/unsteady/capture.jl hot
    HX_CS=0.15 julia --project=. validation/lbm/unsteady/replay.jl hot 1
    julia --project=validation/waterlily -e 'using Pkg; Pkg.instantiate()'
    julia --project=validation/waterlily -t 3 validation/lbm/unsteady/capture_mac.jl hot cold
    for side in hot cold; do
        julia --project=. validation/lbm/unsteady/replay.jl "$side" 1 --area
        julia --project=. validation/lbm/unsteady/replay.jl "$side" 1 --mac
        julia --project=. validation/lbm/unsteady/replay.jl "$side" 1 --mac --area
    done
    julia --project=. validation/lbm/unsteady/sensitivity.jl
)
```

Le dernier script écrit `output/lbm/unsteady_141cm3/n48/sensitivity.csv`.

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
de l’échangeur. Les pertes de charge proviennent du calcul hydraulique
ayant fourni les vitesses de chaque circuit.

Les essais couvrent un écoulement établi entre plaques, un débit variable,
la conservation de l’énergie avec stockage, l’équivalence de la projection
sur un gyroïde et le raffinement en temps sur un champ variable. La comparaison
entre les deux cadences mesure une sensibilité. Elle ne résout ni les
fluctuations au-delà de la cadence enregistrée, ni les effets des collecteurs
ou de la conduction tridimensionnelle dans la paroi.
