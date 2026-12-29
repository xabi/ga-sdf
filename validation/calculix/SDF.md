# Étape 2 bis B · Maillage C3D10 depuis une grille de distances

Sur le tube de Lamé, à taille de maille cible de 0,30 mm, la projection
ramène l’erreur L2 de contrainte circonférentielle près de l’alésage
de **3,83 % à 3,27 %**. La plage mesurée sur la partie centrale de
l’alésage est de **9,88 à 10,59 MPa** pour 10 MPa théoriques. Les pics
sur une arête de pièce réelle restent à valider.

## Utilisation

Le maillage seul demande Gmsh en ligne de commande. Pour reproduire les
calculs, installer aussi CalculiX et GNU time selon les
[instructions de l’étape A](GMSH.md#reproduire-les-17-cas).

```julia
using GaSdf
include("examples/demo_voxel_mesh.jl")
g = TubeMesh.tube_grid(16; layers=8)
mesh = tetra_mesh(g; size_mm=0.30, min_wall_mm=0.65)
export_calculix(mesh, "output/calculix/tube10.inp")
export_vtk(mesh, "output/calculix/tube10.vtu")
```

Le fichier INP contient le maillage. Pour le calcul complet avec appuis,
matériau et pression, exécuter les commandes suivantes à la racine du dépôt.

```sh
julia --threads=1 --project=. validation/calculix/test_sdf.jl
julia --threads=1 --project=. validation/calculix/sdf_mesh.jl
```

La deuxième commande produit les variantes `flat` et `projected` dans
`output/calculix/sdf/{coarse,fine}/` et un [CSV de comparaison](sdf_comparison.csv).
Les erreurs relatives du CSV sont des fractions. Les résultats dépendent
du découpage de surface de Gmsh. Essais avec Gmsh 4.15.2-git et CCX 2.23.

## Du champ de distances aux éléments volumiques

1. Marching Cubes parcourt les blocs de la grille. Après soudure, chaque
   arête doit avoir deux triangles de sens opposés. Une enveloppe fermée
   connexe est admise, y compris avec des trous traversants. Les enveloppes
   séparées et cavités entièrement fermées sont refusées. Laisser des
   échantillons extérieurs autour de la pièce.
2. Gmsh classe et paramètre les portions de surface STL, les remaille puis
   remplit le volume de tétraèdres linéaires. GaSdf contrôle la fermeture
   et la caractéristique d’Euler de la nouvelle enveloppe. Il ajoute un
   nœud partagé par arête dans l’ordre CalculiX et identifie chaque face
   extérieure par le couple `(élément, côté)` dans `mesh.boundary`.
3. Le centre de chaque face plane est projeté localement sur le zéro
   trilinéaire. Un rayon suit le gradient opposé vers la matière avec
   un pas de ¼ de voxel. Une sortie avant `min_wall_mm` déclenche un
   refus. Par défaut le seuil vaut deux voxels. Ce sondage peut manquer
   un défaut entre deux rayons ou une fente plus fine que le pas. Il ne
   garantit ni une épaisseur minimale globale ni un nombre de couches
   d’éléments dans la paroi.
4. `tetra_mesh(g; size_mm, project=false)` donne le témoin droit.
   `project_tetra_mesh(témoin, g)` déplace les sommets et les milieux
   des arêtes extérieures par Newton local avec le gradient trilinéaire.
   Un déplacement demandé supérieur à un voxel provoque un refus.
   Les nœuds intérieurs restent fixes. La projection vise le SDF interpolé,
   qui conserve les arrondis dus à la discrétisation des arêtes.
5. Pour un élément quadratique, la matrice jacobienne est affine en
   coordonnées barycentriques. On prend une colonne dans chacune des
   matrices aux sommets, avec répétition possible. Le déterminant en tout
   point est une moyenne des 64 déterminants ainsi obtenus, de poids
   λᵢ λⱼ λₖ positifs ou nuls et de somme 1. Leur minimum fournit une borne
   inférieure conservatrice. Si elle tombe sous 10 % du déterminant initial,
   les mouvements des nœuds concernés sont divisés par deux puis l’ensemble
   des éléments est revérifié. Échec après 12 vérifications. Le champ
   `min_det_ratio` donne la plus petite borne relative et `limited_nodes`
   compte les nœuds freinés. Ce contrôle local ne détecte pas toutes les
   auto-intersections entre éléments éloignés.

## Comparaison mécanique

| Cible (mm) | C3D10 | Projection | Moyenne de abs(SDF) aux nœuds de surface (µm) | L2 σθ au cœur | L2 σθ près de l’alésage | σθ en paroi (MPa) |
|---:|---:|:---:|---:|---:|---:|---:|
| 0,40 | 5 912 | non | 4,30 | 3,54 % | 5,19 % | 9,28 à 11,84 |
| 0,40 | 5 912 | oui | 1,77 | 2,36 % | 3,99 % | 9,86 à 11,03 |
| 0,30 | 11 801 | non | 2,82 | 2,48 % | 3,83 % | 9,80 à 10,88 |
| 0,30 | 11 801 | oui | 1,22 | 1,84 % | 3,27 % | 9,88 à 10,59 |

Le [calcul](sdf_mesh.jl) utilise le tube entier, de rayons 2 et 4 mm
et de hauteur 1 mm, discrétisé à 0,125 mm. Chaque paire conserve ses
éléments, ses faces chargées, les identifiants des trois appuis tangentiels
et le nombre d’équations libres (21 799 ou 41 193). Le déplacement axial
est nul partout. La pression de 6 MPa couvre l’alésage et son bord arrondi
jusqu’au rayon 3 mm sur les extrémités. Sur les portions planes des
extrémités, la pression axiale ne travaille pas. La résultante dans le
plan reste inférieure à 10⁻¹² N.

La comparaison de Lamé reprend les [bandes radiales](README.md) et les
moyennes des contraintes aux points d’intégration pondérées par volume.
La mesure en paroi utilise le gradient de déplacement aux centres des
faces du témoin sélectionnées entre z = 0,3 et 0,7 mm avec une composante
axiale de normale inférieure à 0,1 en valeur absolue. Ces mêmes faces
sont suivies après projection. Ce relevé exclut les lèvres arrondies.
Le quart de tube CAO de l’étape A a une géométrie, des appuis et un
nombre d’équations différents.

À 0,30 mm, 1 857 des 9 596 nœuds de surface ont un déplacement réduit.
La borne relative minimale vaut 0,108. Le résidu maximal du SDF atteint
encore 64,5 µm. Le volume passe de 37,096 à 37,299 mm³ pour 37,699 mm³
théoriques. Les moyennes seules masquent ces écarts locaux.

## Parois minces et limites du remaillage

Le [test du tore](test_sdf.jl) prend un grand rayon de 2 mm et un petit
rayon de 0,51 mm sur une grille à 0,10 mm. Gmsh signale des triangles
étirés sur le STL initial. Le remaillage à 0,32 mm donne 3 719 éléments,
un volume de 10,198 mm³ contre 10,268 mm³ théoriques et une borne minimale
de 0,121. Le test accepte 0,85 mm d’épaisseur demandée et refuse 1,10 mm.

Sur le tube, les couples (voxel, maille cible) de (0,0833, 0,30) et
(0,0625, 0,25) mm demanderaient des déplacements de centres de faces
de 0,0978 et 0,0675 mm. Le contrôle les refuse. Avec le voxel de
0,0833 mm, le remaillage à 0,22 mm passe le contrôle géométrique.
Le second cas passe à 0,18 mm. Ces deux reprises vérifient la géométrie
seule. Les quatre calculs mécaniques du tableau gardent la même grille.

### Deux perçages traversants

Sur une sphère de rayon 2,51 mm percée de deux trous de rayon 0,56 mm,
les arêtes vives compliquent la paramétrisation. À 40° Gmsh échoue sur
la géométrie brute. À 60°, un rayon allant de la sphère au débouché du
trou traverse 0,246 mm de matière, sous le seuil de 0,25 mm. Ce contrôle
est sensible aux bords en biseau. Le message indique la face et la position
du sondage. Changer `angle_deg` agit sur le découpage en portions de
surface, sans modifier le SDF.

Le [test](test_sdf.jl) utilise une seconde géométrie avec des entrées
arrondies par `sdf_smooth_union` de paramètre 0,40 mm. À 60° et 0,30 mm,
Gmsh 4.15.2 signale deux éléments de surface invalides malgré un code
de sortie nul. GaSdf intercepte ce diagnostic et refuse le maillage.
À 0,25 mm, le remaillage conserve les deux perçages et produit
25 742 tétraèdres de volume total 56,72 mm³. La comparaison au volume
voxelisé (56,01 mm³) est un contrôle de cohérence géométrique.
