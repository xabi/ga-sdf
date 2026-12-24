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
Les 5 206 W ne constituent donc pas une borne basse garantie. Le
[banc entre plaques](#canal-oblique) isole la contribution du traitement
de paroi.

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

## Canal oblique

Le [banc](channel.jl) garde la largeur H et la vitesse moyenne égales à 1.
On impose un gradient longitudinal de paroi unitaire et une vitesse parallèle
aux plaques. Le diamètre hydraulique vaut 2H. Le tableau donne l’erreur
relative maximale en valeur absolue sur Nu pour cinq orientations et cinq
positions de paroi. Le [CSV complet](channel.csv) donne aussi la moyenne
signée et les extrêmes par orientation, en fractions.

| Profil | H/Δx visé | Mi-maille | Aire globale | Distance locale | Distance ≥ 0,10 Δx le long du lien |
|---|---:|---:|---:|---:|---:|
| Plat, Nu = 12 | 16 | 1,56 % | 7,49 % | 0,76 % | 0,87 % |
| Plat, Nu = 12 | 32 | 0,94 % | 3,90 % | 0,19 % | 0,45 % |
| Poiseuille, Nu = 140/17 | 16 | 1,38 % | 5,18 % | 0,88 % | 1,50 % |
| Poiseuille, Nu = 140/17 | 32 | 0,73 % | 2,69 % | 0,22 % | 0,54 % |
| Diffusivité variable, δ/Δx = 0,8 | 20 | 5,89 % | 18,57 % | 10,60 % | 13,05 % |
| Diffusivité variable, δ/Δx = 0,4 | 20 | 24,99 % | 33,67 % | 15,87 % | 17,73 % |

**La distance locale améliore les deux cas analytiques bien résolus.**
Son avantage disparaît dans certains cas à couche mince. La mi-maille
reste la référence pour les traces LBM. Le banc ne quantifie ni l’erreur
sur la puissance du gyroïde ni le décalage entre paroi hydrodynamique
et thermique en présence d’advection transverse.

### Géométrie et références

Pour une normale entière **p** parmi (1,0,0), (2,1,0), (3,2,0), (1,1,0)
et (1,1,1), on utilise 2m points par axe, avec m l’entier le plus proche
du produit de H/Δx visé par ‖**p**‖. Le champ stationnaire dépend seulement
de la couche **p**·**i** modulo 2m. Les m couches fluides sont espacées
de Δx/‖**p**‖. La première se situe à 0,05, 0,15, 0,25, 0,35 ou 0,45 fois
cet espacement de la plaque. La réflexion couvre les positions symétriques.
La réduction conserve chaque lien cartésien. Un test réinjecte la solution
pour (2,1,0) dans le transport 3D périodique avec vitesse selon z.

Pour les profils plat et parabolique, la solution de −θ″ = u entre deux
plaques à déficit nul donne ∫uθ = 1/12 et 17/140. Avec les unités choisies,
Nu = 1/∫uθ. Le profil synthétique à couche mince prend u(s) = 9(1−(2s)⁸)/8
et α = 1+(d/δ)³, où s est la distance signée au centre et d la distance
à la paroi. La référence indépendante intègre F²/α par quadrature de Simpson,
avec F(s) = ∫₀ˢ u. Les valeurs de δ/Δx constituent des cas de sensibilité
distincts. Ce profil ne modélise pas la turbulence du gyroïde.

Pour le mode `cut`, l’intersection d’un lien avec la paroi est à la fraction
λ = φᵢ/(φᵢ−φⱼ), avec φ positif dans le fluide. Sur un plan, 1/λ inclut déjà
la projection d’aire et la distance normale. Les variantes `cut05`, `cut10`
et `cut25` imposent un minimum de 0,05, 0,10 et 0,25 à λ. L’option
`levelset` de `TransientHeat.geometry` modifie la diffusion vers la paroi
et la borne de stabilité explicite. Le limiteur d’advection conserve son
point fantôme à mi-maille. Aucun seuil n’a été choisi pour le dimensionnement.

### Contrôle exploratoire sur le gyroïde à 48³

Les essais séparés d’Agy sur les traces LBM à pleine cadence donnent
7 446, 8 516 et 9 055 W pour des seuils de 0,25, 0,10 et 0,05, contre
7 198 W à mi-maille. Cette sensibilité empêche de retenir une nouvelle
puissance de référence. Ces essais proviennent d’un prototype séparé
du banc reproductible entre plaques.

Un second contrôle côté chaud utilise un champ sur quatre. Les faces à
λ < 0,10 représentent 8,72 % des faces de paroi. Leur part du flux change
fortement alors que le flux thermique total de la cellule, contraint par
le gradient imposé et le débit, reste entre 0,1686 et 0,1694 W.

| Vitesses | Part du flux à mi-maille | Part du flux au seuil 0,05 | Déficit moyen à mi-maille | Déficit moyen au seuil 0,05 |
|---|---:|---:|---:|---:|
| LBM | 7,79 % | 31,07 % | 0,09758 K | 0,07125 K |
| WaterLily MAC | 7,31 % | 29,24 % | 0,10074 K | 0,07722 K |

Les deux calculs gardent des volumes thermiques entiers, le même masque
et la même projection. On ne peut donc pas isoler l’effet du décalage entre
parois hydrodynamique et thermique en soustrayant leurs variations de h.
Une comparaison sur un maillage conforme à la paroi fournirait un contrôle
indépendant.

### Reproduction du banc entre plaques

Pour reproduire le tableau depuis la racine du dépôt, exécuter

```sh
julia --project=. -t 1 validation/lbm/unsteady/channel.jl > channel.csv
julia --project=. -t 1 validation/lbm/unsteady/test.jl
```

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
