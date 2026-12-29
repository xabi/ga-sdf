# Étape 2 bis A · Comparaison des maillages sur le tube de Lamé

À environ 10 000 degrés de liberté, les C3D10 courbes donnent une contrainte
circonférentielle de **10,001 à 10,009 MPa** aux centres des faces chargées.
La solution de Lamé vaut 10 MPa sur toute la face intérieure. Ce résultat
concerne le cylindre analytique. Le [cas sans CAO](SDF.md) part de la surface
extraite de `SparseGrid`.

## À taille de système comparable

| Élément | Couches radiales | Équations libres | σθ aux centres des faces (MPa) | Erreur L2 de σθ près de l’alésage | Temps CCX | Mémoire |
|---|---:|---:|---:|---:|---:|---:|
| C3D8 voxels | 32 | 10 048 | −6,820 à 20,432 | 17,298 % | 0,185 s | 32,7 Mio |
| C3D4 linéaires | 32 | 10 032 | 9,870 à 10,323 | 2,300 % | 0,223 s | 29,6 Mio |
| C3D10 courbes | 13 | 10 044 | 10,001 à 10,009 | 0,053 % | 0,221 s | 33,1 Mio |

Les trois cas reprennent les [hypothèses de Lamé](README.md) avec deux
plans de symétrie. Le quart de tube a des rayons de 2 et 4 mm et subit une
pression intérieure de 6 MPa. La déformation axiale est nulle. L’épaisseur
de la tranche axiale unique vaut le pas radial h = 2/n mm. Cette hauteur
varie avec n, comme dans la série complète C3D8. La solution analytique
en déformation plane est indépendante de la hauteur. Chaque variante
garde les mêmes appuis de symétrie et les mêmes propriétés du matériau.

### Comment lire les contraintes

Deux mesures complémentaires évitent de confondre la contrainte dans la
matière et celle de sa surface.

- **Dans la matière**, on moyenne les contraintes CalculiX aux points
  d’intégration de chaque élément avant de les projeter dans la base
  cylindrique au centre de référence de l’élément. Le CSV donne le maximum
  de ces valeurs dans la bande r < 2,5 mm (`peak`) et leur erreur relative
  L2 par rapport à Lamé au même rayon (`inner`), pondérée par le volume
  des éléments. Les colonnes `ur`, `radial`, `hoop`, `axial` couvrent
  2,5 ≤ r ≤ 3,5 mm. Les erreurs dans le CSV sont des fractions.
- **Sur la paroi**, on reconstruit le gradient du déplacement nodal au
  centre paramétrique de chaque face chargée avec les fonctions de forme
  de l’élément. On applique la loi élastique isotrope et on projette
  selon la tangente au cercle. Les extrema de ces échantillons sont
  `wall_min` et `wall_max`. Ils ne bornent pas les valeurs aux coins.

Ainsi, le C3D8 fin conserve le maximum par élément de **14,398 MPa**
mesuré à l’étape 2. Sa valeur maximale reconstruite au centre des faces
atteint **20,432 MPa**. La géométrie en escalier reste impropre à une
estimation directe du pic à la paroi lisse.

## Influence de la courbure

Le témoin `C3D10_flat` replace les nœuds intermédiaires au milieu des
segments tout en conservant la connectivité et les faces chargées du
C3D10. Il permet de comparer les effets de l’ordre d’interpolation et
de la position des nœuds.

| Pas radial (mm) | C3D8 | C3D4 | C3D10 à faces planes | C3D10 courbe |
|---|---:|---:|---:|---:|
| 0,5000 | 16,024 | 11,369 | 10,069 | 10,078 |
| 0,2500 | 16,882 | 10,954 | 10,023 | 10,023 |
| 0,1250 | 17,934 | 10,579 | 10,009 | 10,006 |
| 0,0625 | 20,432 | 10,323 | 10,004 | 10,002 |

Le tableau donne le maximum aux centres des faces chargées, en MPa.
Dans ce cas, le passage aux tétraèdres quadratiques explique une grande
partie du gain. La courbure réduit l’erreur de volume et l’erreur au cœur,
mais ne réduit pas systématiquement l’erreur dans la bande intérieure.
À 0,25 mm, celle-ci vaut 0,127 % pour le témoin et 0,137 % pour la variante
courbe. L’étape 2 bis B reprend ce témoin pour isoler l’effet de la
projection sur le SDF.

## Reproduire les 17 cas

Le projet Julia doit être instancié. Les outils externes sont Gmsh
(essai avec 4.15.2-git), CalculiX (2.23) et GNU time. Les variables
`GMSH`, `CCX` et `GNU_TIME` permettent de fournir leurs chemins.
Depuis la racine du dépôt, sur Nix par exemple, exécuter

```sh
export GMSH="$(nix-build '<nixpkgs>' -A gmsh --no-out-link)/bin/gmsh"
export CCX="$(nix-build '<nixpkgs>' -A calculix-ccx --no-out-link)/bin/ccx"
export GNU_TIME="$(nix-build '<nixpkgs>' -A time --no-out-link)/bin/time"
julia -t 1 --project=. validation/calculix/test_gmsh.jl
julia -t 1 --project=. validation/calculix/compare_meshes.jl
```

[Le script](compare_meshes.jl) écrit les maillages Gmsh, les fichiers
CalculiX et un CSV dans `output/calculix/compare/`. Les [résultats de
référence](comparison.csv) incluent les 16 cas du tableau et le C3D10 à
13 couches. Le temps est la médiane de trois lancements de CCX sur un
thread avec les entrées-sorties et le lancement du processus. La mémoire
est le maximum de mémoire résidente mesuré par GNU time sur les trois
exécutions. Ces coûts dépendent de la machine. La génération Gmsh, la
compilation Julia et le post-traitement sont exclus.

La [géométrie analytique](quarter.geo) utilise deux arcs de cercle et
une discrétisation structurée extrudée. Le [lecteur MSH 2.2 ASCII](gmsh_tube.jl)
est spécifique aux groupes physiques SOLID et BORE. Il convertit l’ordre
des deux derniers nœuds du [tétraèdre Gmsh](https://gmsh.info/doc/texinfo/gmsh.html#Node-ordering)
vers celui du [C3D10](https://www.feacluster.com/CalculiX/ccx_2.18/doc/ccx/node34.html),
associe les triangles de l’alésage aux [faces de pression CalculiX](https://feacluster.com/CalculiX/ccx_2.18/doc/ccx/node198.html)
et vérifie les rayons de leurs nœuds. Les jacobiens sont contrôlés aux
quatre points d’intégration C3D10. Le volume est intégré par une formule
de degré trois. Ces contrôles ne prouvent pas la positivité du jacobien
en tout point d’un tétraèdre courbe.
