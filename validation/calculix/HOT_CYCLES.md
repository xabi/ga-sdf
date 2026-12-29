# Étape 8 · Cycles à chaud du col et de la lèvre

Le [module de cycles](../../src/calculix_cycles.jl) accepte des propriétés
constantes ou des lois en fonction de la température. Les tests sur barre
vérifient la variation de l’écrouissage avec la température. L’étude du
col et de la lèvre utilise les [données cuivre](../../docs/materials_hot_copper.md)
et suppose une **plasticité parfaite à seuil variable**. On ne dispose pas
de courbes d’écrouissage à chaud pour les états métallurgiques étudiés.

## Utilisation

```julia
using GaSdf
include("validation/calculix/cycles.jl")
m = CycleCases.bar(false)
a = copper_alloy(:cucrzr)
s = solve_calculix_cycles(m; E_MPa=a.E_MPa, nu=a.nu,
    alpha_per_K=a.alpha_mean, reference_K=293.15,
    plastic_curve=T -> [(a.yield_MPa(T),0.)],
    material_temperatures_K=[293.15; 300.:25.:850.],
    fixed=p -> (p[1]==0,p[2]==0,p[3] in (0,4)),
    temperatures_K=repeat([700.,293.15],3), mechanical_strain=true)
@show maximum(last(s).peeq) extrema(last(s).mechanical_strain[3,:,:])
```

- Sans `material_temperatures_K`, l’[appel à propriétés constantes](CYCLES.md)
  reste valable. Avec ce mot-clé, fournir au moins deux températures en K,
  strictement croissantes. Chaque propriété peut rester constante ou être
  une fonction de T. Le coefficient de Poisson reste constant.
- GaSdf échantillonne les trois lois aux mêmes températures pour les cartes
  [ELASTIC](https://www.feacluster.com/CalculiX/ccx_2.18/doc/ccx/node260.html),
  [EXPANSION](https://web.mit.edu/calculix_v2.7/CalculiX/ccx_2.7/doc/ccx/node201.html)
  et [PLASTIC](https://www.feacluster.com/CalculiX/ccx_2.18/doc/ccx/node314.html).
  La table doit couvrir la référence et toutes les températures aux nœuds.
  Pour les éléments quadratiques, le contrôle inclut aussi les points de
  Gauss où l’interpolation peut sortir de la plage nodale.
- Le coefficient de dilatation est **sécant** depuis `reference_K`. La
  déformation thermique vaut α(T) × (T − T₀). La référence est commune à
  `*EXPANSION,ZERO` et à la température initiale. La loi plastique fournit
  à chaque température les couples (contrainte en MPa, déformation plastique
  équivalente), avec les mêmes abscisses croissantes à partir de zéro.
- `equal_displacements=[(axe, identifiants)]` impose le même déplacement
  aux nœuds de chaque groupe sur l’axe choisi via des
  [équations linéaires](https://www.feacluster.com/CalculiX/ccx_2.18/doc/ccx/node269.html).
  Ces translations doivent être libres et appartenir à un seul groupe.
  Les appuis `fixed` doivent déjà supprimer les mouvements rigides.
  `prescribed_mm(étape, nœud, axe)` fixe les valeurs en mm sur ces appuis.
- `mechanical_strain=true` demande les [déformations mécaniques ME](https://feacluster.com/CalculiX/ccx_2.18/doc/ccx/node266.html)
  aux points d’intégration, hors dilatation thermique. Passer aussi cette
  option à `read_calculix_cycles` en cas de relecture séparée. Le tableau
  possède les mêmes axes que les contraintes, dans l’ordre xx, yy, zz, xy,
  xz et yz. Sans cette option, il vaut `nothing`.

## Vérification analytique

La [barre bloquée axialement](test_cycles.jl) passe de 300 à 400 puis
500 K avant décharge à 300 K. Entre 300 et 500 K, E décroît de 100 à
80 GPa, α passe de 10 à 15 µm/(m·K) et la limite élastique de 200 à
100 MPa. La pente d’écrouissage passe de 20 à 10 GPa. À 400 K, la
contrainte est de −112,5 MPa, ce qui vérifie l’interpolation de E et α.
À 500 K, la dilatation thermique est de 0,003 et la déformation plastique
équivalente vaut (80 000 × 0,003 − 100)/(80 000 + 10 000) = 0,00155556.
Les C3D8 et C3D10 retrouvent −115,56 MPa à chaud et +155,56 MPa après
retour à froid. Sans écrouissage, ils donnent −100 puis +175 MPa.

## Étude sur tranches

Le [calcul](hot_cycles.jl) applique trois fois une rampe de température
et de pression suivie du retour à 293,15 K et pression nulle. Il s’agit
d’une succession d’états quasi statiques. Aucune durée physique des
allumages ou des refroidissements n’est prescrite. Le maillage mécanique
et l’histoire du matériau sont conservés entre les étapes.

**Col.** La [tranche du col](THROAT.md) utilise ici 1 344 C3D10 et un
champ de 515 à 724 K. La pression du CH₄ vaut 8,52 MPa. En section libre,
les deux plans opposés aux symétries peuvent se déplacer tout en restant
plans. Leurs translations sont résolues dans le système non linéaire.
Le bilan des efforts inclut la pression sur l’arc du canal. Le contrôle
élastique donne 334 MPa contre 337 MPa dans l’étude plus fine. En section
bloquée, les deux déplacements imposés suivent la contraction du cuivre
à 225 K, avec la même extrapolation sous la température ambiante que
dans l’étude élastique. Le bridage réel du cœur est traité à [l’étape 9](RESTRAINED_CYCLES.md).

**Lèvre.** Le champ de `solve_cowl_lip_2d` est calculé à environ 0,1 mm
avec le facteur de panache de 25 %. On déroule localement la partie
comprise entre le bas de la lèvre et z = 2,5 mm. Chaque brique prend
la cellule thermique la plus proche. La température nodale est la moyenne
des cellules métalliques adjacentes. Le pic de face thermique de 847 K
devient 837 K sur les 1 635 C3D8 de 0,25 mm. On ne charge que le tore LOX
à 7,29 MPa. La coupe supérieure est bloquée axialement avec un point
fixe radial. La section peut se dilater dans la direction circonférentielle
tout en restant plane. Au contrôle élastique, le pic vaut 448 MPa.
Le travail virtuel des dilatations vérifie les contraintes intégrées
sur les trois axes, avec la contribution de la cavité pressurisée.
Le résidu est inférieur à 0,001 N dans les deux contrôles élastiques.

Cette tranche de lèvre néglige la courbure, les raccordements 3D, la pression
des canaux ascendants et la charge des gaz. Les pics aux marches et aux
appuis demandent une vérification sur un autre maillage. Le facteur de
panache est une hypothèse. La température du métal est imposée.

## Résultats des trois cycles

[Tableau des 36 résultats](hot_cycles.csv). Les grandeurs sont des fractions
dans le CSV et des pourcentages dans le tableau ci-dessous. Le tableau
utilise cinq sous-pas minimum par rampe pour comparer les lois matériau.

| Tranche | Loi | Écart normal chaud-froid au cycle 3 | PEEQ cumulée à froid après 3 cycles | PEEQ ajoutée au cycle 3 |
|---|---|---:|---:|---:|
| Col libre | CuCrZr moyen | 0,286 % | 0,316 % | < 0,00001 % |
| Col libre | CuCrZr bas | 0,285 % | 0,560 % | < 0,00001 % |
| Col libre | GRCop-42 | 0,284 % | 0,836 % | 0,152 % |
| Col bloqué | CuCrZr moyen | 4,194 % | 26,325 % | 8,496 % |
| Col bloqué | CuCrZr bas | 4,419 % | 27,844 % | 9,033 % |
| Col bloqué | GRCop-42 | 4,469 % | 27,921 % | 9,127 % |
| Lèvre | CuCrZr moyen | 0,554 % | 0,867 % | 0,183 % |
| Lèvre | CuCrZr bas | 0,556 % | 1,489 % | 0,402 % |
| Lèvre | GRCop-42 | 0,546 % | 1,609 % | 0,465 % |

Chaque différence est calculée au même point de Gauss, avant la recherche
du maximum. L’écart normal est le plus grand écart absolu entre extrémités
chaude et froide sur xx, yy ou zz dans les axes de la tranche. Il exclut
le cisaillement et ne mesure pas un maximum entre les extrémités. La PEEQ
additionne les déformations plastiques dans les deux sens. La dernière
colonne mesure son augmentation entre les fins des cycles 2 et 3.
Le CSV fournit aussi la moyenne de cette augmentation pondérée en volume.

Pour le CuCrZr moyen, passer de cinq à dix sous-pas minimum fait varier la
PEEQ cumulée maximale de moins de 0,4 % en relatif dans les trois cas.
La lèvre accumule encore 0,183 % localement au troisième cycle, pour une
moyenne volumique de 0,000945 %. La localisation justifie de vérifier le
maillage avant toute conclusion sur le pic.

**Le bridage du col change le régime calculé.** Avec le CuCrZr moyen, la
section libre plastifie à la première chauffe, puis le cumul varie à peine.
À l’autre extrême, l’écart mécanique dépasse 4 % sur la section bloquée,
ce qui fragilise l’hypothèse des petites déformations. Ces valeurs servent à
repérer la sensibilité aux appuis. Trois cycles ne démontrent ni une
stabilisation à long terme ni une durée de vie. Le module du GRCop-42 est
celui du CuCrZr par hypothèse. Son seuil bas est inconnu. Les données ne
couvrent pas l’écrouissage cyclique, le vieillissement ni le fluage. En
particulier, [`docs/copper_softening.md`](../../docs/copper_softening.md) montre
que le CuCrZr se survieillit entre 450 et 570 °C et répertorie les lois cycliques
de You & Miskiewicz à 550 °C (état durci `PH` vs adouci `AS`) : les deux états
sont à encadrer, jamais à moyenner, et demandent un écrouissage cinématique
combiné (hors de la plasticité parfaite isotrope ci-dessus).

## Reproduire

Depuis la racine du worktree, avec le projet Julia instancié et CCX dans le
PATH ou la variable `CCX` pointant vers l’exécutable, lancer

```sh
julia --threads=1 --project=. validation/calculix/test_cycles.jl
julia --threads=1 --project=. validation/calculix/test_hot_cycles.jl
julia --threads=1 --project=. validation/calculix/hot_cycles.jl
```

La dernière commande écrit le CSV et les six volumes VTU dans
`output/calculix/hot_cycles/`. Sur les trois cas en CuCrZr moyen à dix
sous-pas minimum, comparer `PEEQ_max` et `T_K` dans les fichiers
`*_hot.vtu` et `*_cold.vtu` du troisième cycle.
