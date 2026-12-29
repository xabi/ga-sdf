# Contrainte thermique dans la paroi du col de l’aérospike

`throat_slice.jl` calcule une tranche plane de la paroi du noyau, perpendiculaire à un canal CH₄ : un demi-canal, une demi-nervure, 4,5 mm d’épaisseur. Maillage C3D10 à arc exact. Températures issues de `solve_solid_conduction` avec les flux de la station `z = 3,88 mm` en conduits rugueux. Matériaux : [CuCrZr et GRCop-42 à chaud](../../docs/materials_hot_copper.md).

```bash
CCX=/chemin/vers/ccx julia -t 4 --project=. validation/calculix/throat_slice.jl
CCX=/chemin/vers/ccx julia -t 4 --project=. validation/calculix/test_throat_slice.jl
```

La tranche est calculée entre deux cas extrêmes, car le bridage réel par le reste du noyau n’est pas connu :

- **libre** : la section reste plane mais se dilate sans effort net ;
- **bloquée** : la section garde la longueur du métal à la température du CH₄ (225 K).

## Résultats élastiques, CuCrZr

| Cas | Température max | σ von Mises | σ_y local moyen / bas | Contrainte / limite moyenne |
|---|---|---|---|---|
| Pression seule | – | 20 MPa | 229 / 181 | 0,09 |
| Libre | 724 K | 337 MPa | 184 / 136 | 1,83 |
| Libre, film chaud ×1,15 | 786 K | 372 MPa | 162 / 113 | 2,30 |
| Bloquée | 724 K | 1 639 MPa | 209 / 161 | 7,8 |
| Bloquée, film chaud ×1,15 | 786 K | 1 829 MPa | 192 / 144 | 9,5 |

Le film ×1,15 ramène la tranche plane à la température de l’arête du modèle 2D axisymétrique (786 K). Avec un maillage trois fois plus fin, les contraintes changent de moins de 1,5 %. En GRCop-42, la contrainte libre baisse de 2 % et la limite élastique de 28 % : le rapport passe de 1,83 à 2,47.

L’estimation `_hot_wall_thermal_stress` donne 142 MPa à cette station. Elle ne compte que l’écart de température dans le millimètre de paroi chaude. Ici la peau à 724 K pousse aussi contre une section dont la moyenne est à 579 K, ce qui multiplie la contrainte par 2,4.

## Lecture

- La pression n’est pas le problème. La chaleur l’est.
- La peau chaude plastifie dès la première mise à feu, même dans le cas libre.
- Au-dessus de la limite élastique, les MPa calculés ne sont plus physiques. La grandeur utile est la déformation : 0,39–0,45 % en libre, 1,84–2,11 % en bloqué.
- Avec la courbe de fatigue moyenne du recueil EUROfusion, établie surtout sous 350 °C, ces déformations correspondent à environ 35 000 à 60 000 cycles en libre et 100 à 170 en bloqué. Ce sont des ordres de grandeur, sans fluage ni vieillissement.
- Un quart du bridage total suffit à passer de 337 à 538 MPa (tenseurs combinés puis von Mises, donc pas une moyenne des deux valeurs du tableau). **Le bridage par le cœur froid décide donc de la durée de vie, et il reste à calculer.**

## Limites

Seule la pression du CH₄ est appliquée, pas celle des gaz sur la face chaude. Tranche plane sans courbure ni pente des canaux, donc sans l’arrondi du col. Courbure de la section empêchée. Conductivité constante. Élastique. Conduits lisses non calculés : leur paroi dépasse 1 000 K.

## Contrôles

Tranche chauffée uniformément sans contrainte, effort net nul en section libre, vérifié aussi sur une coupe indépendante sous pression seule, volume exact, pics stables à 3 % entre deux maillages.
