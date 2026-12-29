# CuCrZr corroyé en plasticité cyclique

Cette implémentation en petites déformations utilise les paramètres distincts
de You et Miskiewicz pour les états durci (PH) et adouci (AS). Le nom
`ABAQUSCOPPERPH` ou `ABAQUSCOPPERAS` sélectionne l’état. Le modèle interpole
linéairement les cinq paramètres entre 20, 200, 400 et 550 °C. Les entrées
de température sont en **degrés Celsius**, les contraintes en MPa. Une
température hors domaine interrompt le solveur avec la valeur en cause.
Une tolérance de 16 ulp aux deux bornes couvre l’arrondi de l’interpolation
aux points d’intégration. Les entrées utilisateur sont E et ν. La passerelle
peut les interpoler en température. Les éprouvettes utilisent E = 81 GPa
et ν = 0,28. [Source des paramètres, tableaux 2 et 3](https://pure.mpg.de/rest/items/item_2142098/component/file_2142097/content).

## Mise à jour locale

La passerelle `ABAQUS` transmet la déformation mécanique à la fin de
l’incrément. Le noyau stocke la déformation plastique équivalente p en SDV1,
le dernier C accepté en SDV2, la déformation plastique en SDV3–8 et la
contrainte de rappel X en SDV9–14. Les deux tenseurs internes utilisent
la base de Mandel (xx, yy, zz, √2 xy, √2 xz, √2 yz). L’historique est
local à chaque point d’intégration.

Le changement de température transforme d’abord X en X₀ = X C(T)/C(précédent).
Ce choix intègre le terme X dC/C à déformation plastique fixe. Le rayon
isotrope est σ₀(T) + Q(T) [1 − exp(−b(T) p)]. Ces choix anisothermes
prolongent les données isothermes de l’article.

Avec a = √(3/2), G le module de cisaillement et s la contrainte déviatorique
d’essai, la bissection détermine l’incrément plastique d par

```text
h = exp(−γd)
a ‖s − h X₀‖ − 3Gd − (C/γ)(1 − h) − σ₀ − Q[1 − exp(−b(p+d))] = 0
```

La direction de retour n est le vecteur unitaire de s − h X₀. La mise à
jour exponentielle du rappel emploie la direction de fin d’incrément. Elle
est exacte sur une branche proportionnelle isotherme de sens constant.
La dérivée implicite de l’équation scalaire et celle de n donnent les
36 coefficients de DDSDDE, à état initial et température finale fixes.
Sur trajet non proportionnel cette matrice peut être non symétrique.
Le noyau renvoie la dérivée complète. Pour l’assemblage global, la
passerelle amont `umat_abaqus.f` utilise sa partie symétrique.

## Reproduire

Depuis la racine du worktree, construire le solveur et vérifier le noyau
compilé dans ce même binaire avec

```sh
nix-build validation/calculix/copper_af --cores 4 --max-jobs 1 -o tmp/ccx-copper-af
python3 validation/calculix/copper_af/check_tangent.py tmp/ccx-copper-af/lib/libcopper-af.so
python3 validation/calculix/copper_af/check.py tmp/ccx-copper-af/bin/ccx-copper-af tmp/af-validation
```

La bibliothèque de test et l’exécutable utilisent le même fichier objet.
Le banc conserve les séries axiales incrément par incrément dans le dossier
de sortie et y écrit `summary.csv`. Le nombre de points des anciennes tables
cinématiques ne s’applique plus à cette intégration de la loi.

`check_path.py` contrôle la loi sur des trajets où la direction de déformation
tourne, à 550 °C puis avec une température variable :

```sh
python3 validation/calculix/copper_af/check_path.py tmp/ccx-copper-af/lib/libcopper-af.so
```

## Résultats

| Contrôle | Écart maximal |
|---|---|
| 20 éprouvettes axiales, 15 cycles, PH et AS, 20 à 550 °C | 0,00005 MPa |
| Cisaillements xy, xz, yz, 64 éléments, PH et AS | 0,00005 MPa |
| Gradient thermique et trajet tournant, 512 points rejoués un par un | 0,0005 MPa |
| Même essai avec E(T), dilatation et 15 pas refusés puis repris | 0,001 MPa |
| 1 contre 4 fils | 0,00001 MPa, dernier chiffre imprimé |
| 36 dérivées par différences finies, 8 états | 0,000006 MPa |

Au cycle 15 à ±0,5 % et 550 °C, le solveur donne +213,5/−212,5 MPa pour PH et
+80,9/−80,9 MPa pour AS. Le banc refuse aussi 19,9 et 550,1 °C,
les valeurs non finies et un module négatif.

Le rejeu du gradient emploie le noyau compilé : il vérifie la passerelle et la
mémoire de chaque point, pas la loi. La loi est vérifiée par les éprouvettes
et par `check_path.py`, dont la référence intègre séparément les équations.

**Le pas compte quand la direction tourne.** Sur deux tours de déformation,
l’écart maximal à la référence fine décroît au premier ordre :

| Cas | 40 pas | 160 pas | 640 pas | 2560 pas |
|---|---|---|---|---|
| PH 550 °C | 16,7 MPa | 4,5 | 1,1 | 0,28 |
| PH, 20 à 550 °C | 9,8 MPa | 2,6 | 0,7 | 0,16 |
| AS 550 °C | 7,8 MPa | 2,1 | 0,5 | 0,13 |
| AS, 20 à 550 °C | 8,6 MPa | 2,0 | 0,5 | 0,13 |

La déformation plastique cumulée converge au même ordre. Un calcul de structure
doit donc comporter une étude du pas. `*STEP,NLGEOM` n’est pas validé avec cette loi. Ces essais
vérifient la programmation de la loi, pas son accord avec le cuivre imprimé.
