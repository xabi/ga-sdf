# Vérification thermo-mécanique avec CalculiX

## Étape 1 · Maillage volumique

`voxel_mesh(g)` transforme chaque valeur strictement négative d’une
`SparseGrid` en hexaèdre C3D8 à huit nœuds. Les coordonnées de la grille
désignent les **centres** des cellules, en mm. Les faces extrêmes se trouvent
donc à un demi-pas du dernier centre solide. Les voxels nuls restent vides.

```julia
using GaSdf
g = voxelize_on(p -> sdf_sphere(p, 3f0),
                make_grid(Vec3(-4,-4,-4), Vec3(4,4,4), 0.25f0))
mesh = voxel_mesh(g)
export_calculix(mesh, "output/calculix/sphere.inp")
export_vtk(mesh, "output/calculix/sphere.vtu")
```

Le fichier `.inp` contient les nœuds `NALL` et les éléments `SOLID`. Pour
un calcul statique, ajouter matériau, section, appuis et chargement.
`export_calculix(mesh, io)` insère ces deux ensembles dans un fichier déjà
ouvert. Le `.vtu` contient les cellules volumiques. Dans ParaView, choisir
*Surface With Edges* et appliquer *Clip* pour voir l’intérieur.

- `mesh.nodes_mm[i]` donne la position du nœud i. `mesh.elements[e]`
  contient les huit indices de nœuds de l’élément e, numérotés à partir de 1.
- `mesh.voxels[e]` donne le triplet d’indices de la grille source.
  `mesh.component[e]` identifie les composantes connexes par faces. Prévoir
  des appuis pour chacune d’elles. Les contacts limités à une arête ou un
  sommet ne créent aucune liaison mécanique à cet endroit.
- Le parcours tient compte des blocs intérieurs compactés et du fond
  négatif sans matérialiser toute la grille. La mémoire dépend du nombre
  de voxels solides, y compris au cœur des pièces massives. Le maillage
  exige des voxels cubiques et au moins un axe ayant deux échantillons.

### Tube creux

```sh
julia --project=. examples/demo_voxel_mesh.jl
```

La démo produit `output/calculix/tube.inp` et `output/calculix/tube.vtu`.
Pour des rayons de 2 et 4 mm et une hauteur de 2 mm, le volume exact vaut
24π mm³. Les tests comparent les deux discrétisations suivantes.

| Pas | Éléments | Volume (mm³) | Écart |
|---|---:|---:|---:|
| 0,50 mm | 624 | 78,0 | +3,45 % |
| 0,25 mm | 4 832 | 75,5 | +0,135 % |

Le test externe impose une déformation axiale de −0,001 au tube grossier.
La traction latérale est nulle. Avec E = 100 000 MPa et ν = 0,25, on attend
σzz = −100 MPa et une déformation transversale de +0,00025. Les tests
comparent tous les déplacements nodaux et les six composantes de contrainte
aux huit points d’intégration de chaque élément. La section reste constante
selon Z, même avec une frontière en escalier. Cette vérification ne suffit
donc pas pour conclure sur les contraintes sous pression radiale.

## Étape 2 · Pression interne et cylindre de Lamé

Dans une étape statique, `export_calculix_pressure(mesh, io, pression)` écrit
le bloc `*DLOAD` selon la [numérotation des faces C3D8 de CalculiX](https://feacluster.com/CalculiX/ccx_2.18/doc/ccx/node198.html).
Chaque face partagée entre deux éléments solides est éliminée lors du
maillage. La fonction de pression reçoit les faces exposées, y compris les coupes en
bord de grille. Elle retourne la pression en MPa, positive en compression,
ou zéro pour ignorer la face. Une sélection vide, négative ou non finie
déclenche une erreur avant écriture.

```julia
# Tube de rayons 2 et 4 mm autour de Z, sans pression sur ses extrémités.
bore(f) = f.normal[3] == 0 && hypot(f.center_mm[1], f.center_mm[2]) < 3
loads = export_calculix_pressure(mesh, io, f -> bore(f) ? 6.0 : 0.0)
```

Le critère radial est propre à ce tube. Pour un circuit quelconque, on
peut tester l’appartenance de `f.neighbor` à un masque de fluide, après
vérification des bornes. `f.solid` est le voxel de métal, `f.element` et
`f.side` les indices CalculiX, `f.normal` la normale sortante du solide.
Le bilan donne le nombre de faces `n_faces`, leur aire en escalier
`area_mm2` et la résultante `force_N` obtenue par somme de −p n Δx².
Le test sur un demi-alésage de hauteur 2 mm retrouve 48 N selon +X
(6 MPa × 4 mm × 2 mm). Sur l’alésage complet, les efforts se compensent.

### Calcul de référence

```sh
julia --threads=1 --project=. validation/calculix/lame.jl
```

Cette commande requiert `ccx` et conserve le cas fin complet dans
`output/calculix/lame.inp`. Sur chaque grille, une couche suffit pour la
déformation plane. Le déplacement axial est bloqué partout, les plans
x = 0 et y = 0 bloquent leur déplacement normal. La paroi extérieure
est libre. Les propriétés élastiques sont celles de la plaque ci-dessous.

Pour le rayon intérieur a = 2 mm, le rayon extérieur b = 4 mm et la pression
interne p = 6 MPa, la [solution de Lamé en déformation plane](https://link.springer.com/article/10.1007/s00466-026-02751-4)
s’écrit avec C = p a² / (b² − a²) = 2 MPa.

```text
σr = C (1 − b²/r²)       σθ = C (1 + b²/r²)       σz = 2 ν C
ur = (1 + ν) C [(1 − 2ν) r + b²/r] / E
```

On compare les valeurs au centre de chaque élément à la solution au même
rayon. Le déplacement provient des huit nœuds, les contraintes des huit
points d’intégration après moyenne puis projection dans le repère cylindrique.
Chaque erreur relative L2 vaut ‖calcul − référence‖₂ / ‖référence‖₂.
Les quatre premières erreurs portent sur 2,5 ≤ r ≤ 3,5 mm. Les deux
dernières colonnes portent sur la bande intérieure r < 2,5 mm.

| Pas (mm) | Éléments | ur | σr | σθ | σz | σθ près de l’alésage | Pic σθ (MPa) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0,5000 | 156 | 7,79 % | 30,46 % | 7,94 % | 13,71 % | 28,69 % | 11,12 |
| 0,2500 | 604 | 7,75 % | 13,45 % | 7,92 % | 9,98 % | 27,31 % | 12,17 |
| 0,1250 | 2 416 | 3,24 % | 6,58 % | 3,34 % | 4,39 % | 20,88 % | 13,19 |
| 0,0625 | 9 664 | 1,60 % | 1,86 % | 1,64 % | 1,81 % | 17,30 % | 14,40 |

**Limite de validité.** Les quatre erreurs au cœur de la paroi passent
sous 2 % dans ce cas. Le pic circonférentiel est le maximum des moyennes
par élément dans la bande intérieure. Il s’éloigne des 10 MPa de la paroi
lisse quand le pas diminue. Les marches introduisent des angles rentrants.
Ce maximum local ne constitue donc pas une estimation fiable du pic sur
une paroi courbe. Il faudra le comparer à un maillage épousant la courbure
avant de s’en servir pour modifier localement la géométrie.

## Étape 2 bis A · Maillages Gmsh

La [comparaison sur le quart de tube analytique](GMSH.md) reprend le même
chargement en C3D8, C3D4 et C3D10. Le contrôle courbe du C3D10 retrouve
10,001 à 10,009 MPa aux centres des faces avec 10 044 équations libres.

## Étape 2 bis B · Tétraèdres depuis le SDF

Le [cas de référence sans CAO](SDF.md) part de la grille du tube entier.
`tetra_mesh` fait remailler la surface par Gmsh, construit les C3D10 et
projette les nœuds de surface sous contrôle des jacobiens. La sélection des
faces de pression se fait par leur centre et leur normale. La validation
compare deux tailles de maille et vérifie aussi un tore mince.

## Étape 3 · Transfert thermique 3D

Le [transfert de température](THERMAL.md) utilise les valeurs de conduction
dans le métal et aux parois. Les essais couvrent la plaque C3D8 et le tube
C3D10 sous chauffage radial ou localisé. La commande de démonstration
produit les fichiers de calcul et les volumes colorés pour ParaView.

## Étape 4 · Résultats mécaniques

Le [réimport des résultats CalculiX](RESULTS.md) conserve les déplacements,
les tenseurs de contrainte et les valeurs de von Mises. Il produit les
champs GaSdf et les volumes pour ParaView avec la température et les
déplacements nécessaires à la visualisation de la déformée.

## Étape 5 · Vibrations libres

L’[analyse modale](MODES.md) calcule les fréquences propres, les déformées
et les masses effectives. La démonstration vérifie les vibrations axiales
et la flexion d’une barre, puis compare les modes proches d’un tube sur
deux maillages C3D10. Les déformées sont accessibles dans GaSdf et ParaView.

## Étape 6 · Plasticité cyclique

Les [cycles de température et de pression](CYCLES.md) conservent
l’historique plastique lors des décharges. Les essais sur barre et plaque
vérifient la déformation plastique cumulée, les contraintes résiduelles et
le déplacement après décharge. Les exemples utilisent un matériau fictif.

## Étape 7 · Renforcement de la géométrie

La [boucle de renforcement](FEEDBACK.md) choisit une zone à partir des
contraintes locales, ajoute une couche au SDF et réévalue le pic global
sur le nouveau maillage. La démonstration compare le résultat à un ajout
de matière identique dans une autre zone, puis vérifie les deux solutions
au demi-pas.

## Étape 8 · Propriétés du matériau en fonction de la température

Les [cycles à chaud](HOT_CYCLES.md) utilisent le module de Young, la
dilatation moyenne et la loi plastique à chaque température. L’essai
analytique sur barre précède les calculs sur le col et la lèvre du capot.

## Étape 9 · Bridage du col par le cœur

Le [transfert du bridage](RESTRAINED_CYCLES.md) projette les déformations
de la pointe dans les axes du canal. La tranche C3D10 suit ensuite les
cycles de pression, de température et de déplacement imposés.

## Vérifications externes

Le cas de la plaque vérifie le transfert à sens unique de la température calculée
par `solve_solid_conduction` vers un calcul statique élastique sur une plaque.
La solution analytique sert de référence pour chaque couche et chaque nœud.

### Reproduire

Depuis la racine du dépôt, avec [CalculiX CrunchiX](https://www.dhondt.de/)
dans le PATH (essai réalisé avec ccx 2.23) et le projet Julia instancié, lancer

```sh
julia --threads=1 --startup-file=no --project=. validation/calculix/test.jl
```

Sous Nix, on peut aussi fournir le chemin du binaire sans modifier son profil.

```sh
export CCX="$(nix-build '<nixpkgs>' -A calculix-ccx --no-out-link)/bin/ccx"
julia --threads=1 --startup-file=no --project=. validation/calculix/test.jl
```

Le test externe reste indépendant de `Pkg.test()`. Chaque résolution utilise
un répertoire temporaire, un fichier d’entrée `.inp` et les résultats `.dat`.
Pour conserver un fichier d'entrée, depuis Julia à la racine du dépôt, exécuter

```julia
include("validation/calculix/slab.jl")
(; mesh, T) = CalculixSlab.temperatures(4, 460.0)
open("slab.inp", "w") do io
    CalculixSlab.write_deck(io, mesh, T, 6.0)
end
```

### Plaque de référence

La plaque de 2 × 2 × 4 mm est isolée thermiquement sur les côtés. Les deux
faces normales à Z échangent avec des fluides à 300 et 460 K à travers des
films de 50 000 W/(m²·K). Le matériau fictif a une conductivité de 100 W/(m·K),
un module de Young de 100 000 MPa, un coefficient de Poisson de 0,25 et un
coefficient de dilatation de 10⁻⁵ K⁻¹. La référence sans contrainte est 300 K.

La résistance thermique en série donne 2 MW/m² en valeur absolue et des
températures de paroi de 340 et 420 K. Chaque voxel solide devient un
hexaèdre C3D8. Comme la température est uniforme dans chaque plan XY, on
moyenne les centres des deux couches adjacentes aux nœuds intérieurs.
Aux extrémités, on utilise les températures de paroi renvoyées par GaSdf.

Chaque face latérale bloque uniquement le déplacement normal. La base bloque
le déplacement en Z. Une pression positive p sur la face supérieure comprime
la plaque. En mm, N, MPa et K, avec ΔT(z) = T(z) − 300 K, la solution est

```text
σzz = −p
σxx(z) = σyy(z) = −(ν p + E α ΔT(z)) / (1 − ν)
uz(z) = z [α ΔT(z/2) − (p + 2 ν σxx(z/2)) / E]
```

La dernière formule intègre une déformation affine en Z. Le test vérifie
les déplacements nodaux, les cisaillements et les contraintes normales
moyennées sur les huit points d’intégration de chaque élément.

| Charge | Éléments | Déplacement du sommet (µm) | Écart entre σxx moyen de la dernière couche et σxx en surface (MPa) |
|---|---:|---:|---:|
| Pression seule de 6 MPa à 300 K | 16 | −0,200000 | 0 |
| Gradient seul | 16 | 5,333333 | 13,3333 |
| Gradient et pression de 6 MPa | 16 | 5,133333 | 13,3333 |
| Gradient et pression de 6 MPa | 128 | 5,133333 | 6,6667 |

Sous charge combinée, σxx atteint −162 MPa à la face chaude selon la
solution exacte. La moyenne de la dernière couche vaut −148,67 MPa à
1 mm et −155,33 MPa à 0,5 mm. Cet écart vient de la distance entre le
centre de couche et la surface. Il subsiste même avec un déplacement
du sommet exact.

La solution analytique de cette plaque suppose un champ unidimensionnel.
Les surfaces courbes, les gradients latéraux, les appuis réels et la
plasticité restent hors de ce cas. Le calcul ne qualifie aucune pièce moteur.
