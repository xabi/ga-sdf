# Étape 3 · Températures 3D aux nœuds de CalculiX

Sur le tube à profil radial connu, l’écart quadratique moyen vaut **0,099 K**
sur les 10 901 nœuds et **0,123 K** sur les 5 868 nœuds de surface.
Le plus grand écart atteint **1,52 K**. Ces écarts incluent la discrétisation
de la conduction, la géométrie du tube et le transfert.

## Utilisation

Partir du même `SparseGrid` pour la conduction et le maillage. Une fois
le résultat de `solve_solid_conduction` disponible, le même vecteur sert
au calcul mécanique et à l’affichage du champ volumique.

```julia
mesh = tetra_mesh(g; size_mm=0.4)  # ou voxel_mesh(g)
T = nodal_temperatures(mesh, g, result)
export_vtk(mesh, "output/calculix/metal.vtu"; temperature_K=T)
# Dans une étape *STATIC du fichier de calcul
export_calculix_temperature(mesh, io, T)
```

Le vecteur est en kelvins, dans l’ordre de `mesh.nodes_mm`.
`export_calculix_temperature` écrit la carte `*TEMPERATURE` et renvoie le
nombre de nœuds et les deux températures extrêmes. Le modèle mécanique
définit le coefficient de dilatation, la température initiale et la référence
sans contrainte. Le [cas exécutable](thermal.jl) utilise 300 K pour les deux
références, un coefficient constant de 10⁻⁵ K⁻¹ et les autres propriétés
de la [plaque](README.md#plaque-de-référence).

### Reproduire les essais

Depuis la racine du dépôt, avec le projet instancié, Gmsh et CalculiX dans
le PATH ou indiqués par `GMSH` et `CCX`, lancer

```sh
julia --threads=1 --project=. validation/calculix/test.jl
julia --threads=1 --project=. validation/calculix/test_thermal.jl
julia --threads=1 --project=. validation/calculix/thermal.jl
```

La dernière commande écrit les fichiers `radial.inp`, `patch.inp`,
`radial.vtu` et `patch.vtu` dans `output/calculix/thermal/`. Dans ParaView,
colorer par la donnée nodale `T_K` et utiliser *Clip* pour voir l’intérieur.
Les fichiers DAT sont conservés. Les VTU contiennent les températures
imposées et les [résultats mécaniques de l’étape 4](RESULTS.md).

## Traitement des parois

- **C3D8.** Les nœuds intérieurs reçoivent la moyenne des centres incidents.
  Sur les faces convectives, les températures de paroi ont priorité et
  sont pondérées par les aires du solveur. Un bord adiabatique conserve
  la moyenne des centres en l’absence de face convective. Les identifiants
  de nœuds distinguent les solides en contact par un sommet ou une arête.
- **C3D10.** Les sommets et les milieux d’arête suivent la même règle.
  L’interpolation est trilinéaire quand les huit centres sont métalliques.
  En bordure, la recherche part du centre métallique le plus proche parmi
  les huit et avance de deux pas maximum par faces solides. Elle utilise
  les températures des centres et les températures de paroi aux intersections
  des arêtes de grille avec le zéro du SDF. Un ajustement affine pondéré
  par l’inverse du carré de la distance évalue la température au nœud.
  La valeur est bornée par les extrêmes locaux. Dans une direction sans
  information, la pseudo-inverse donne une pente nulle.

Le [transfert](../../src/thermal_transfer.jl) refuse un calcul non convergé,
une composante sans ancrage thermique, une grille incompatible et les
températures manquantes aux centres utilisés. Un calcul sur un secteur
doit alimenter un maillage limité au domaine résolu. Il n’y a aucune
réplication automatique vers les autres secteurs. La méthode interpole
une température et ne garantit pas la conservation d’un flux thermique.

## Vérification mécanique

La plaque C3D8 retrouve 340 et 420 K sur ses deux faces. Les tests comparent
chaque température nodale au profil analytique et les déplacements et
contraintes à la solution sous pression et gradient thermique.

Le tube C3D10 reprend le [maillage issu du SDF](SDF.md) de 5 912 éléments
avec un pas de grille de 0,125 mm et une maille cible de 0,40 mm. Ses
extrémités sont adiabatiques. Les fluides intérieur et extérieur sont à 460
et 300 K, avec des coefficients d’échange de 50 000 W/(m²·K) et une
conductivité de 100 W/(m·K). La solution radiale théorique s’écrit, pour
un rayon r en mm compris entre 2 et 4,

```text
T(r) = 460 − 160 × (1 + ln(r/2)) / (1 + ln(2) + 0,5)  [K]
```

Le deuxième cas chauffe seulement la partie de l’alésage où x > 0 et
z > 0,5 mm. Le reste de l’alésage est adiabatique. Six degrés de liberté
sur trois nœuds non alignés éliminent les modes rigides. Il n’y a pas
de pression. Pour un matériau élastique homogène isotrope en dilatation
libre, la déformation volumique moyenne doit valoir 3α fois l’élévation
moyenne de température. Le test intègre séparément la divergence des
déplacements de CalculiX et la température imposée aux quatre points
d’intégration de chaque élément, avec les jacobiens du maillage courbe.

| Cas | Températures nodales | Dilatation volumique calculée | Valeur attendue |
|---|---:|---:|---:|
| Tube radial | 336,31 à 387,45 K | 0,168465 % | 0,168465 % |
| Chauffage localisé | 303,23 à 362,92 K | 0,059790 % | 0,059790 % |
| Chauffage uniforme | 375 K | 0,225000 % | 0,225000 % |
| Milieux d’arête seuls | 300 et 310 K | 0,036000 % | 0,036000 % |

Le dernier essai isole la contribution des six milieux d’arête. Avec les
quatre sommets à 300 K, les fonctions quadratiques donnent 312 K aux points
d’intégration. Le bornage des valeurs nodales ne garantit donc pas celui
du champ dans un élément quadratique. L’accord sur la dilatation globale
ne valide pas les pics locaux de contrainte.
