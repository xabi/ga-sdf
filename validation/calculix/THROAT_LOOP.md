# Forme des canaux du col déduite de la carte de température

`solve_throat_cooling` (`src/models/aerospike_throat_loop.jl`) part de la carte 3D du
col et en déduit, station par station, l’épaisseur de paroi, le rayon des canaux CH₄ et la
largeur de métal entre deux canaux. La géométrie globale ne change pas, et le moteur
par défaut non plus : le tracé vit dans le champ facultatif `AerospikeSpec(spike_profile=...)`,
lu par la marche 1D, la carte 3D et la géométrie.

## La boucle

1. `throat_sector_map` calcule la conduction 3D sur une tranche de 5 canaux
   (4 s à 0,4 mm). Voir plus bas son écart à la carte complète. La
   marche 1D ne donne que 653 K au même endroit : elle ne peut pas servir de retour.
2. L’écart entre la carte et la cible corrige la température demandée au modèle 2D de nervure.
3. À chaque station, `_throat_shape` retient la forme la moins coûteuse en pression et en
   métal qui atteint cette température.
4. Le moteur est redimensionné : pertes, débit entre les deux branches et réchauffement
   suivent. Puis retour en 1.

La boucle oscille de ±10 K autour de la cible. Le meilleur passage admissible est gardé.
Hors du point chaud, la forme reste nominale.

## Effet de chaque levier

Pics calculés avant la correction de la carte (section suivante) : trop hauts de 9 à 25 K sur
les trois tracés recalculés, surtout l’actuel. Ils classent les leviers, sans plus. Carte à 0,25 mm. « Long » : 14 mm et plus. « Court » : quelques millimètres.

| Forme au col | Pic | ΔP CH₄ | CH₄ vers la branche basse |
|---|---:|---:|---:|
| Actuelle | 835 K | 2,27 MPa | 29,5 % |
| Paroi 0,7 mm | 804 K | 2,28 MPa | 29,6 % |
| Nervure 0,8 mm | 794 K | 2,52 MPa | 32,3 % |
| Rayon 0,5 mm, long | **851 K** | 4,02 MPa (refusé) | 49,9 % |
| Paroi 0,7 et nervure 0,8 | 764 K | 2,54 MPa | 32,5 % |
| Idem, avec rayon 0,55 mm court | 726 K | 2,89 MPa | 36,4 % |

**Un resserrement long réchauffe le col** : la branche haute devient plus résistante et
le CH₄ passe par le bas. Il doit rester court.

## Correction de la carte

La première version mesurait la distance à la paroi depuis des points, avec un signe qui
sautait de ±0,035 mm à la surface. L’aire chauffée était surestimée de 3 % et le pic
montait quand la grille s’affinait. La distance est maintenant prise à des segments. Le film
du CH₄ est lu à la station de la peau, comme dans la marche 1D (`film_at=:skin`), et non au `z`
du canal. Pic en K :

| Grille | Actuel | Paroi 1,0 | Paroi 0,89 |
|---|---:|---:|---:|
| Avant, 0,25 / 0,18 mm | 835 / 844 | 756 / 764 | 734 / 740 |
| Corrigée, 0,25 / 0,18 mm | 809 / 806 | 745 / 744 | 725 / 722 |
| Éléments finis du même col (`throat_sector.jl`) | 797 | 734 | 711 |

Le gain des tracés passe de 79 et 101 K à **64 et 84 K** (0,25 mm). L’accord affiché avant avec
la carte complète (831 K à 0,4 mm) était fortuit : elle a un bord adiabatique qui coupe
les canaux et lit encore le film au `z` du canal. La carte locale corrigée donne 813 K à 0,4 mm.

Les tracés ont été choisis avec l’ancienne carte. Ils restent valables comme formes, mais la boucle
relancée avec les mêmes cibles en donnerait d’autres.

## Deux tracés

| | Actuel | [Paroi 1,0](throat_loop/wall_1.0.csv) | [Paroi 0,89](throat_loop/wall_0.9.csv) |
|---|---:|---:|---:|
| Limites imposées (paroi, cible) | – | 1,0 mm, 750 K | 0,8 mm, 730 K |
| Paroi, rayon mini | 1,00 / 0,65 mm | 1,00 / 0,54 mm | 0,89 / 0,52 mm |
| Pic de l’arête à 0,18 mm, carte corrigée | 806 K | 744 K | 722 K |
| ΔP CH₄ (limite 3,5 MPa) | 2,27 MPa | 2,51 MPa | 2,64 MPa |
| Canaux lisses, 0,25 mm, ancienne carte | 1 185 K | 1 082 K | 1 049 K |
| Carte complète à 0,4 mm : pic du noyau haut | 831 K | 773 K | 751 K |

La carte complète donne 12 K de plus que le centre de l’ancienne tranche locale au bord de son
secteur, où la coupe adiabatique traverse les canaux. La géométrie construite à 0,4 mm passe
tous les contrôles (canaux ouverts, étanchéité, poudre). La lèvre reste à 893 K et la
face d’injection monte de 810 à 816–820 K.

## Tenue du cuivre : gain non démontré

Mêmes cycles que [COPPER_THROAT.md](COPPER_THROAT.md), devant la nervure à 30°. Le film chaud
est multiplié (×1,23 à ×1,57) pour amener la tranche plane au pic 3D de
l’ancienne carte, à 820 K pour l’arête actuelle (843 K sortait des données, limitées à 823 K).
Par rapport à la carte corrigée (806, 744 et 722 K), les trois tracés sont donc calculés
14, 20 et 19 K trop chauds. Le moteur actuel n’est plus nettement favorisé.

Le bridage vient du reste de la pointe. Recalculé pour chaque tracé, il chute :

| Bridage | Actuel | Paroi 1,0 | Paroi 0,89 |
|---|---:|---:|---:|
| Circonférence | −0,127 % | −0,045 % | −0,026 % |
| Méridienne | −0,010 % | −0,035 % | −0,039 % |

Le sens est logique : la paroi refroidie se dilate moins, le cœur bouge peu. Mais la bande
refroidie ne couvre que deux blocs de 2 mm. Un témoin applique donc le bridage du moteur
actuel aux trois tracés. Aller-retour au cycle 30, en % par cycle :

| 1 344 C3D10 | Actuel, 820 K | Paroi 1,0 | Paroi 0,89 |
|---|---:|---:|---:|
| PH, bridage recalculé, z = 3,9 mm | 0,072 | 0,041 | 0,018 |
| PH, bridage actuel, z = 3,9 mm | 0,072 | 0,068 | 0,052 |
| PH, bridage actuel, z = 5,05 mm | 0,054 | **0,084** | 0,057 |
| AS, bridage recalculé, z = 3,9 mm | 0,467 | 0,432 | 0,397 |
| AS, bridage actuel, z = 3,9 mm | 0,467 | 0,487 | 0,464 |
| AS, bridage actuel, z = 5,05 mm | 0,430 | **0,518** | 0,475 |

- **L’essentiel du gain vient de la baisse du bridage**, pas du refroidissement seul. À
  bridage égal, là où les canaux sont le plus étroits (z = 5,05 mm), les tracés ne font pas
  mieux que le moteur actuel, et la paroi de 1,0 mm fait moins bien.
- La cause est l’écart de température dans la paroi : le dos refroidit plus que la peau.
- Le témoin est plutôt sévère. Il ignore la baisse du bridage, le film multiplié gonfle le
  gradient, et les trois pics sont 14 à 20 K trop hauts. La réalité est entre les deux
  lignes, sans que ce calcul dise où.
- La dérive reste de 0,002 à 0,003 % en PH et de 0,018 à 0,025 % en AS. En PH, l’aller-retour
  croît encore au cycle 30 partout.
- Sur 5 376 C3D10, au cycle 10 et avec le bridage recalculé, l’aller-retour PH monte de 11 %
  (paroi 1,0) et 22 % (paroi 0,89) ; AS, de 2 %.

Acquis : l’arête est plus froide, ce qui retarde l’adoucissement du cuivre. Avec la carte
corrigée, l’actuelle est déjà sous la limite des données (806 K contre 823 K). La mécanique 3D ci-dessous remplace ces cycles.

Tableaux : [bridage recalculé](throat_loop/cycles.csv), [bridage actuel](throat_loop/fixed_restraint.csv).

## Mécanique 3D du col : pas de gain net en fatigue

`throat_sector.jl` maille un pas de canal (32 256 C3D10) avec symétrie cyclique. La chaleur est
résolue sur le même maillage, sans film multiplié. Le dos, à 4 mm, suit le déplacement du
modèle de pointe recalculé pour chaque tracé, devant la nervure. Cinq allumages, pic à
797, 734 et 711 K. Maximum dans 0 < z < 10 mm, en % :

| | Actuel | Paroi 1,0 | Paroi 0,89 |
|---|---:|---:|---:|
| PH, déformation définitive du 1er allumage | 0,186 | 0,116 | 0,112 |
| PH, aller-retour, tous les cycles | 0 | 0 | 0 |
| AS, aller-retour au cycle 5, peau | 0,328 | 0,325 | 0,317 |
| AS, aller-retour au cycle 5, bord du canal | 0,305 | 0,288 | 0,300 |
| AS, dérive au cycle 5 | 0,053 | 0,049 | 0,049 |

- **Cuivre durci (PH)** : adaptation élastique dès le premier allumage, pour les trois tracés.
  Les nouveaux réduisent de 40 % la déformation initiale.
- **Cuivre adouci (AS)** : l’aller-retour maximal ne baisse que de 1 et 3 %. C’est l’ordre de
  l’écart entre deux maillages en élastique (1 à 3 %) : pas de différence démontrée.
- L’intérêt des tracés est donc de garder le cuivre plus froid, donc durci plus longtemps, et
  non de mieux tenir une fois adouci. Le délai est estimé ci-dessous.
- En AS, l’aller-retour baisse encore à chaque cycle : cinq allumages ne donnent pas l’état stable.
- Un seul maillage pour les cycles. Pression des gaz négligée. Ni fluage, ni durée de vie.
  Les cycles plans plus haut donnaient un aller-retour en PH : bridage uniforme et film multiplié.

Tableau : [sector_cycles.csv](throat_loop/sector_cycles.csv).

## Durée avant adoucissement : ordre de grandeur

Une durée mesurée à `T₀` est transposée à la température du col par
`t(T) = t₀ · exp[Q/R · (1/T − 1/T₀)]`. `Q` suit la diffusion du chrome, qui fait grossir les
précipités : 192 kJ/mol (1,99 eV, 366–556 °C, citée par
[Hughes et al. 2022](https://pure-oai.bham.ac.uk/ws/portalfiles/portal/215681972/HughesJ2022Full-stage.pdf))
et 201 kJ/mol (48 kcal/mol, grossissement mesuré par Rezek, cité par le
[NIST](https://srd.nist.gov/jpcrdreprint/1.555516.pdf), p. 198).

Durée **cumulée à chaud**. Première température : modèle 3D des efforts. Seconde : carte
corrigée à 0,18 mm. `Q` = 192 à 201 kJ/mol :

| Point de départ | Actuel, 797–806 K | Paroi 1,0, 734–744 K | Paroi 0,89, 711–722 K |
|---|---:|---:|---:|
| Corroyé : −11 % de dureté, 24 h à 753 K (Hughes) | 3 à 4 h | 35 à 55 h | 90 à 160 h |
| Imprimé : −11 % de dureté, 1,5 h après le pic à 773 K (Wegener) | 0,4 à 0,6 h | 5 à 8 h | 12 à 23 h |
| Imprimé : −17 % de limite élastique, 5 h après le pic à 823 K (Candela) | 9 à 13 h | 100 à 180 h | 250 à 510 h |
| Corroyé : −31 % de limite élastique, 1 h à 873 K (Risø) | 9 à 14 h | 100 à 190 h | 250 à 550 h |

- **La comparaison est plus solide que les durées** : le col actuel s’adoucit 11 à 14 fois plus vite
  que la paroi 1,0, et 28 à 39 fois plus vite que la paroi 0,89. Avec `Q` de 145 à 241 kJ/mol,
  ces rapports vont de 6 à 23 et de 12 à 81.
- **Vingt kelvins de plus divisent la durée par deux.** L’incertitude sur les films pèse donc
  plus que le choix de `Q`. En canaux lisses (plus de 1 000 K), aucun tracé ne tient.
- Une mesure contredit ce tableau : Ma et al. perdent 10 % de résistance en 1 h à 723 K. Elle
  donnerait 2 à 3 min pour l’actuel et 1 à 2 h pour la paroi 0,89.
- Taille des précipités : 8,5 nm à 753 K et 8,7 nm après 1 h à 873 K (Risø). Hughes indique
  24 h dans le texte, mais la figure 2c place ce point vers 96 h. Cela donne `Q` = 145 ou 208 kJ/mol.
- Hypothèses : lots différents, dureté et limite élastique mesurées à froid, effet des
  allumages supposé cumulable, aucune accélération par la déformation. L’adoucissement commence
  au point chaud seulement. Les sources de mesure sont dans
  [copper_softening.md](../../docs/copper_softening.md).

## Limites

- Paroi 0,7 mm, rayon 0,5 mm et nervure 0,8 mm sont des bornes choisies, pas des
  capacités démontrées. Un atelier annonce pour le cuivre 1 mm de paroi et 2 mm de canal au
  minimum ([DTI](https://dti.dk/_/media/93327%5F2025%5FPulvertyper%20%2D%20kobber%5FEN.pdf)).
  Le moteur actuel (canaux de 1,3 mm) est déjà en dessous. Un essai d’impression est nécessaire.
- Un canal bouché ou un débit inégal entre canaux n’est pas étudié. Le risque croît quand le rayon baisse.
- Films de Bartz et de canaux rugueux, non mesurés. Lisse, l’arête dépasse 1 000 K.
- Le film chaud des cycles est un équivalent plan. Ni fluage, ni cuivre imprimé, ni durée de vie.
- Le bridage est calculé avec le film ×1, la tranche avec le film multiplié : leurs températures
  moyennes diffèrent. À 0,4 mm, canaux et nervures ne font que 1,3 à 2,2 voxels.
- Le bridage du moteur actuel recalculé vaut −0,127 % en circonférence, contre −0,151 % dans
  `throat_restraint.csv`. Ce fichier date d’avant la correction du tore de séparation (`2d66aec`),
  cause probable mais non vérifiée. Les cycles des étapes 9 et 724/788 K sont à relire avec cela.

## Reproduction

```sh
CCX=.../ccx-copper-af CCX_STOCK=.../ccx julia -t 4 --project=. validation/calculix/throat_loop.jl
CCX=.../ccx-copper-af julia -t 4 --project=. validation/calculix/throat_loop.jl control
```
