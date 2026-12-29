# CuCrZr corroyé en traction-compression

**CCX 2.23 présente deux problèmes distincts sur cette éprouvette.**
En petites déformations, un défaut de signe inverse la mise à jour de la
contrainte de rappel. Activer `NLGEOM` rétablit la première traction du
test bilinéaire. Sur le CuCrZr, les inversions restent incompatibles avec
la loi d’Armstrong–Frederick.

## Diagnostic sur un matériau bilinéaire

Avec E = 81 000 MPa, un seuil de 10 MPa et une table atteignant 30 MPa
à p = 0,01, la première traction à ε = 0,005 donne analytiquement
σ = E (10 + 2 000 ε) / (E + 2 000) = 19,518 MPa. Le même cube, les mêmes
appuis et les mêmes incréments donnent les résultats suivants.

| Carte | Première traction, petites déformations | Première traction, NLGEOM |
|---|---:|---:|
| ISOTROPIC | 19,518 MPa | 19,497 MPa |
| KINEMATIC | 1,314 MPa | 19,518 MPa |
| COMBINED avec partie isotrope constante | 1,314 MPa | 19,518 MPa |

Le source 2.23, `mechmodel.f` lignes 86–94, sélectionne
`incplas_lin.f` ou `incplas.f` selon le mode géométrique.
Dans `incplas_lin.f`, ligne 139, la direction d’essai vient de
`stril - stbl`. Aux lignes 371–373, pour une table cinématique croissante,
`c7` est positif et la mise à jour **retranche**
`c7*xitril` à la contrainte de rappel. Le témoin isotrope donne aussi
−30,000 puis +30,000 MPa aux deux inversions. Ce défaut de signe
épargne l’isotrope, y compris les lois utilisées aux étapes 8 et 9.

Dans `incplas.f`, la courbe cinématique est évaluée en fonction de la
déformation plastique équivalente cumulée (`ident(xkin,ep,...)`). À mesure
que cette courbe s’aplatit, la variation de rappel disponible devient très
faible, y compris au changement de sens. La loi publiée conserve une
restauration dynamique dépendant du rappel courant. Le tableau donne
les contraintes axiales aux extrémités, en MPa, pour ±0,5 % à 550 °C,
avec 129 points de table et 16 incréments par demi-cycle.

| État | Première traction CCX NLGEOM / référence | Cycle 15 traction | Cycle 15 compression |
|---|---:|---:|---:|
| PH | 250,1 / 258,0 | 169,4 / 213,5 | −25,5 / −212,5 |
| AS | 50,8 / 55,5 | 76,0 / 80,9 | −30,2 / −80,9 |

Dans ce contrôle, CCX utilise une cinématique finie. Le déplacement
imposé détermine la déformation de Green–Lagrange vérifiée dans le DAT,
ε + ε²/2. La référence conserve les petites déformations.

Exécuter `python3 check_ccx_backstress.py` dans le même environnement
que l’éprouvette. Le garde-fou compare la première traction à la solution
bilinéaire dans les six configurations et vérifie aussi les deux inversions
isotropes. Il affiche ensuite les cycles PH et AS. Le code de sortie 1
signale les échecs cinématique et combiné en petites déformations avec
le binaire 2.23 testé.

## Protocole reproductible

Un cube C3D8 de côté unité reçoit un déplacement axial. Les faces de
symétrie permettent la contraction transversale. À chaque incrément, le
script contrôle la déformation axiale, la température et les cinq autres
composantes de contrainte. Un module commun de 81 GPa, un coefficient de
Poisson de 0,28 et une dilatation nulle isolent l’écrouissage. La rampe
thermique impose donc directement la déformation mécanique. La température
minimale du métal dans le cycle nominal documenté à l’étape 9 vaut
293,15 K au retour à froid. Les 225 K caractérisent le fluide.

Les constantes σ₀, Q, b, C et γ ont été relues pour les deux états à 20, 200,
400 et 550 °C. Chaque ligne conserve son γ. Avec p la déformation plastique
équivalente, les ordonnées proposées pour les cartes cinématique et isotrope
sont respectivement σ₀ + (C/γ)(1 − exp(−γp)) et σ₀ + Q(1 − exp(−bp)).
La première décrit un trajet vierge monotone. Les points sont plus serrés
près de p = 0. Le calcul utilise les petites déformations. [Article, équations
2 et 3, tableaux 2 et 3](https://pure.mpg.de/rest/items/item_2142098/component/file_2142097/content)
et [manuel CCX 2.23, *PLASTIC](https://www.dhondt.de/ccx_2.23.pdf#page=576).

La référence uniaxiale intègre exactement la restauration dynamique à
température fixe sur chaque branche de signe constant. Une bissection
impose la condition de plasticité. Pour le cycle thermique, on interpole
linéairement les cinq paramètres en température. On adopte le terme
X dC/C pour la contrainte cinématique X, intégré avant le retour plastique
à la nouvelle température. Il s’agit d’une hypothèse pour le trajet
anisotherme. L’article calibre des essais isothermes. CCX interpole ses
tables en température, ce qui diffère en général de l’interpolation
des constantes de la référence.

## Écart maximal de contrainte axiale pendant le cycle 15

| Trajet de déformation mécanique | Température | PH | AS |
|---|---|---:|---:|
| −0,50 à +0,50 % | 550 °C | 219,4 MPa | 55,8 MPa |
| −0,18 à +0,18 % | 550 °C | < 0,01 MPa | 45,3 MPa |
| −0,21 à +0,21 % | 550 °C | 0,9 MPa | 49,6 MPa |
| 0 à +0,46 % | 550 °C | 133,2 MPa | 54,0 MPa |
| 0 à +0,42 % | 20 à 550 °C, en phase | 184,0 MPa | 77,6 MPa |

Chaque valeur porte sur 16 incréments par demi-cycle avec 129 points de
table jusqu’à p = 0,5. À ±0,5 %, 33 puis 257 points donnent des erreurs de
217,7 puis 216,2 MPa pour PH, et de 55,7 puis 55,8 MPa pour AS.
Doubler la résolution temporelle conserve l’écart isotherme à 0,03 MPa
près. En cycle thermique, les écarts passent à 185,5 et 82,2 MPa. Le
petit écart du PH à ±0,18 % correspond à un cycle entièrement élastique.

Une table cinématique synthétique se termine à p = 0,002 avec une pente
non nulle. En dépassant ce point, la table courte reproduit exactement
les 64 valeurs de contrainte du prolongement horizontal explicite à la
précision du DAT. Prolonger la pente donne jusqu’à 136 MPa de différence.
Ce contrôle garde la partie isotrope constante et ne concerne que le
mode de calcul testé. Le grand écart du cas principal apparaît bien
avant la fin de sa table à p = 0,5.

Au cycle 15 de l’essai PH à ±0,5 %, CCX donne p = 0,20850 et la référence
0,12321. La dérive axiale signée entre les deux dernières extrémités basses
est respectivement de −0,0000162 et −0,0000260. Ces quantités distinguent
le cumul des allers-retours du déplacement progressif de la boucle.
Les résultats ne déterminent pas la stabilisation dans une structure.

## Option de loi utilisateur à décider

Estimation de charge pour une personne connaissant CCX et Nix, à réviser
après le premier essai de compilation. L’ordre de grandeur initial est de **3 à 5 jours de travail**.
Compter 0,5 à 1 jour pour une copie de CCX construite par Nix et une UMAT
élastique témoin, 1 à 2 jours pour le retour plastique Armstrong–Frederick
avec isotrope, le terme thermique et la tangente cohérente vérifiée par
différences finies, puis 1 jour pour rejouer les éprouvettes PH et AS.
Si ces contrôles passent, compter 0,5 à 1 jour pour les trois zones et
l’analyse, hors attente du créneau. Le temps solveur sera mesuré sur un
cas pilote. Une autre option consiste à présenter des scénarios matériau
distincts. Les qualifier de bornes demanderait une justification.
L’implémentation attend la décision de Xabi.

Depuis ce répertoire, exécuter `python3 copper_coupon.py /tmp/coupon`
avec `ccx` dans le PATH ou la variable `CCX`. Le script écrit toutes
les boucles par incrément, le contrôle du dernier point et le
[tableau de synthèse](copper_coupon_summary.csv).
