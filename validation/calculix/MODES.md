# Étape 5 · Fréquences propres et déformées modales

Le [module modal](../../src/calculix_modes.jl) lance une analyse linéaire
avec appuis, sans amortissement ni précontrainte. Il accepte les C3D8 de
`voxel_mesh` et les C3D10 courbes de `tetra_mesh`. La déformée indique la
direction relative du mouvement. Son amplitude physique sous excitation
reste inconnue.

## Utilisation

```julia
using GaSdf
include("examples/demo_voxel_mesh.jl")
g = TubeMesh.tube_grid(16; layers=8)
mesh = tetra_mesh(g; size_mm=0.30, min_wall_mm=0.65)
m = solve_calculix_modes(mesh; E_MPa=100_000.0, nu=0.25,
                         density_kg_m3=7800.0, fixed=p -> p[3] <= 0.0625,
                         n_modes=7, output_base="output/calculix/modal/tube")
export_vtk(m, "output/calculix/modal/tube.vtu")
@show m.frequencies_Hz m.effective_mass_kg
f = calculix_fields(g, m; mode=1)
@show f.n_mapped f.n_unmapped
```

- `fixed(p)` reçoit les coordonnées du nœud en mm. Un booléen fixe ou
  libère les trois translations. Un triplet de booléens les sélectionne
  suivant X, Y, Z. Le contrôle des appuis vérifie que les six mouvements
  rigides sont bloqués sur chaque composante.
- Le matériau est homogène, isotrope et élastique. Le modèle utilise les
  unités mm, N et s. La densité d’entrée en kg/m³ est multipliée par
  10⁻¹² pour obtenir des tonnes/mm³. La fréquence en Hz provient de la
  colonne cycles par seconde du DAT, vérifiée avec la pulsation en rad/s
  et la valeur propre. Les modes nuls ou instables sont refusés.
- `m.shapes[:, n, k]` donne le vecteur sans dimension au nœud n pour le
  mode k. La norme maximale sur tous les nœuds vaut 1 par mode. Le signe
  global est arbitraire. `m.effective_mass_kg[:, k]` donne les masses
  modales effectives de translation suivant X, Y et Z, lues dans le DAT.
- `f.shape` est un `VectorField` sur les centres solides couverts.
  Les autres valeurs restent à `NaN`, comme à l’[étape 4](RESULTS.md).
- Sans `output_base`, les fichiers intermédiaires sont temporaires. Pour
  exécuter CCX séparément, utiliser `export_calculix_modal(mesh, chemin; …)`
  puis `read_calculix_modes(mesh, chemin_dat; n_modes=7)` avec le même
  maillage. Le lecteur attend une seule étape [*FREQUENCY](https://feacluster.com/CalculiX/ccx_2.18/doc/ccx/node276.html)
  réelle avec les déplacements de tous les nœuds et la table des masses.

## Démonstration et tests

Avec Gmsh et CCX dans le PATH ou les variables `GMSH` et `CCX`, lancer
depuis la racine du dépôt

```sh
julia --threads=1 --project=. validation/calculix/test_modal.jl
julia --threads=1 --project=. validation/calculix/modal.jl
```

La [démonstration](modal.jl) écrit dans `output/calculix/modal/` les INP,
DAT et VTU des six cas, le tableau `frequencies.csv` et la matrice
`tube_mac.csv`. Les [tests du lecteur](../../test/test_calculix_modes.jl)
fonctionnent sans solveur externe.

Dans ParaView, ouvrir `bending_4.vtu` ou `tube_fine.vtu`, appliquer
*Warp By Vector* et choisir `mode_1`, `mode_2`, etc. Un facteur de 0,1
affiche une déformation maximale de 0,1 mm pour le tube, à titre
d’illustration. Les champs `frequency_Hz` et `effective_mass_kg` se
trouvent dans *Field Data*. La première ligne correspond à `mode_1`.

## Références sur une barre de 40 × 2 × 2 mm

Les cas utilisent un matériau fictif de module E = 100 GPa et de masse
volumique ρ = 7 800 kg/m³. Les deux maillages C3D8 ont respectivement
160 et 1 280 éléments. Le pas passe de 1 à 0,5 mm.

| Cas | Théorie (Hz) | Pas de 1 mm (Hz) | Pas de 0,5 mm (Hz) |
|---|---:|---:|---:|
| Longitudinal 1 | 22 378,59 | 22 380,03 | 22 378,95 |
| Longitudinal 2 | 67 135,77 | 67 174,60 | 67 145,48 |
| Longitudinal 3 | 111 892,95 | 112 072,80 | 111 937,90 |
| Longitudinal 4 | 156 650,13 | 157 143,80 | 156 773,50 |
| Première paire de flexion | 723,01 | 767,56 | 734,44 |

**Vibrations longitudinales.** La barre est fixée en z = 0 et libre à
l’autre extrémité. Le coefficient de Poisson est nul et les mouvements
latéraux sont bloqués. Avec L en mètres, la fréquence d’ordre k vaut
(2k − 1)√(E/ρ)/(4L). La forme est proportionnelle à sin((2k − 1)πz/(2L)).
Les quatre fréquences du maillage fin sont à moins de 0,08 % de la
solution. Le test vérifie aussi la forme, la fraction de masse effective
8/π² du premier mode et la division des fréquences par deux lorsque
la masse volumique quadruple.

**Flexion.** Seule la base est encastrée, avec ν = 0,25. La section carrée
donne deux modes de même fréquence. La [référence de poutre élancée](https://eng.ox.ac.uk/media/9248/sim.pdf#page=45)
vaut β²√(EI/(ρA))/(2πL²), avec β ≈ 1,875104 et I/A = largeur²/12.
L’écart passe de 6,16 % à 1,58 %. La formule d’Euler-Bernoulli est une
approximation du problème élastique 3D.

## Tube court sur deux maillages C3D10

Le tube a des rayons de 2 et 4 mm et une hauteur de 1 mm. La grille
source a un pas de 0,125 mm. Les nœuds à z ≤ 0,0625 mm sont encastrés.
Le matériau est celui du cas de flexion. On exclut la pression, la
précontrainte thermique et la masse ajoutée du fluide.

| Taille cible | Éléments | Modes 1 à 4 (kHz) | Mode 5 (kHz) | Modes 6 et 7 (kHz) |
|---|---:|---:|---:|---:|
| 0,40 mm | 5 912 | 502,88 à 507,85 | 515,94 | 537,66 et 539,21 |
| 0,30 mm | 11 801 | 507,06 à 511,28 | 520,50 | 541,61 et 542,37 |

À rang égal, les [fréquences](modal_frequencies.csv) changent d’au plus
0,93 % par rapport au maillage grossier. Deux niveaux de raffinement
mesurent la sensibilité au maillage sans établir l’erreur absolue.

La [matrice MAC](tube_mac.csv) compare les déformées aux 19 080 centres
de voxels communs aux deux maillages. Chaque colonne de déplacement
regroupe les trois composantes avec le même poids pour chaque centre.
Le critère MAC(u,v) = |uᵀv|² / ((uᵀu)(vᵀv)) vaut 1 pour deux formes
proportionnelles, quel que soit leur signe. Il vaut 0,975 pour le mode 5.
Le mode 6 grossier ressemble davantage au mode 7 fin (0,715) qu’au
mode 6 fin (0,279).

Quand plusieurs fréquences sont proches, les directions propres peuvent
tourner au sein du groupe. On compare donc les espaces engendrés par
les modes, après orthonormalisation par QR. Les valeurs singulières
de Q₁ᵀQ₂ sont les cosinus des angles principaux. Le plus petit vaut
0,988 pour les modes 1 à 4 et 0,996 pour les modes 6 et 7. Les deux
maillages reproduisent ainsi des déformations d’ensemble proches.
Ces résultats concernent le tube d’essai seul et ne donnent aucune
marge de résonance pour un moteur.
