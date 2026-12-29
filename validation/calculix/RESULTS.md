# Étape 4 · Déplacements et contraintes de von Mises

Les volumes ParaView conservent les déplacements aux nœuds et la contrainte
équivalente par élément. Pour rechercher un pic, utiliser le maillage éléments
finis. Sur le tube chauffé localement, le maximum passe de **39,885 MPa**
aux points d’intégration à **37,870 MPa** après échantillonnage aux centres
des voxels. Les petites cellules entre ces centres peuvent échapper à la grille.

## Reproduire et visualiser

Depuis la racine du dépôt, avec CalculiX pour les deux cas et Gmsh pour le
tube, exécuter les démonstrations de la [plaque](slab.jl) et du [tube](thermal.jl).

```sh
julia --threads=1 --project=. validation/calculix/slab.jl
julia --threads=1 --project=. validation/calculix/thermal.jl
```

Le répertoire `output/calculix/thermal/` contient pour chaque cas le modèle
`.inp`, les résultats `.dat` de CalculiX et le volume `.vtu` pour ParaView.

| Cas | Nœuds | Éléments | Déplacement maximal (µm) | von Mises maximal (MPa) |
|---|---:|---:|---:|---:|
| `slab` · plaque chauffée et comprimée | 225 | 128 | 5,133 | 149,333 |
| `radial` · tube, chauffage uniforme de l’alésage | 10 901 | 5 912 | 3,507 | 36,823 |
| `patch` · tube, chauffage localisé | 10 901 | 5 912 | 1,307 | 39,885 |

1. Ouvrir le VTU et appliquer *Warp By Vector* avec `U_mm`. Le facteur 1
   donne la déformation réelle. Un facteur de 100 facilite la lecture sur
   ces exemples. Les coordonnées du fichier restent celles du solide initial.
2. Choisir la donnée de cellule `von_mises_max_MPa`. Le champ
   `von_mises_mean_MPa` est la moyenne arithmétique des valeurs aux points
   d’intégration de chaque élément. Le calcul du maximum et de la moyenne
   intervient après le calcul de von Mises à chaque point.
3. Utiliser *Clip* pour voir l’intérieur ou sélectionner un élément par son
   numéro `element`. La température nodale `T_K` est aussi disponible.

## Réimporter dans GaSdf

Lors de l’écriture de l’étape statique, appeler `export_calculix_output(io)`
avant `*END STEP`. Cette fonction demande les déplacements `U` de `NALL` et
les contraintes `S` de `SOLID`. Après exécution de CCX, utiliser la grille
`g` et **le même maillage** que pour l’écriture du modèle.

```julia
r = read_calculix(mesh, "output/calculix/thermal/patch.dat")
peak_MPa, index = findmax(r.von_mises_MPa)
point, element = Tuple(index)
tensor_MPa = r.stress_MPa[:, point, element]
fields = calculix_fields(g, r)
@show fields.n_mapped fields.n_unmapped
export_vtk(r, "output/calculix/thermal/mechanics.vtu")
```

`export_vtk` accepte aussi le mot-clé `temperature_K=T` de l’[étape 3](THERMAL.md).
Le [lecteur](../../src/calculix_results.jl) attend un seul incrément statique
complet. Il contrôle les en-têtes, le temps, les numéros, les valeurs finies,
les doublons et les lignes absentes. Le fichier DAT ne donne pas les
coordonnées du maillage. Deux numérotations différentes ayant les mêmes
effectifs ne peuvent pas être distinguées.

- `r.displacement_mm[:, n]` donne le vecteur du nœud n.
- `r.stress_MPa[:, i, e]` conserve les composantes xx, yy, zz, xy, xz, yz du
  point i de l’élément e. On compte huit points par C3D8 et quatre par C3D10.
- `r.von_mises_MPa[i, e]` est calculé par `von_mises` sur les six composantes.
  Pour `patch`, le maximum se trouve au point 2 de l’élément 4 504 dans le
  maillage testé. La numérotation peut varier avec le remaillage.

## Passage aux voxels

`calculix_fields(g, r)` renvoie un `VectorField` de déplacements en mm,
un `ScalarField` de maxima élémentaires en MPa et un champ d’identifiants
`element`. Les valeurs sont accessibles par `fields.displacement_mm[i,j,k]`
et `fields.von_mises_max_MPa[i,j,k]`. Dans le vide et aux centres solides non
couverts, les deux champs physiques gardent `NaN` et l’identifiant vaut zéro.

Pour les C3D8, chaque centre correspond à un élément. Son déplacement est
la moyenne des huit déplacements nodaux. La plaque couvre 128 centres sur 128.

Pour les C3D10, les points de contrôle de Bernstein délimitent une boîte
englobant le tétraèdre courbe. Pour chaque centre solide candidat, Newton
inverse la transformation quadratique. Le code contrôle le résidu et les
coordonnées barycentriques avant d’interpoler les dix déplacements. Sur une
face partagée, l’élément de plus grand maximum de von Mises est retenu.

Le tube couvre 19 117 des 19 328 centres solides. Les 211 centres non couverts
jouxtent le vide, dont 197 dans les deux couches d’extrémité. Aucun centre
entouré de six voisins solides ne manque. Les exemples utilisent une grille
de 0,125 mm et une cible Gmsh de 0,40 mm. Ces contrôles vérifient le transfert.
La convergence des contraintes locales reste à établir avant de dimensionner
une pièce à partir des maxima.
