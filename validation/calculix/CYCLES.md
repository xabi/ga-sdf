# Étape 6 · Plasticité sous chargements cycliques

Le [module](../../src/calculix_cycles.jl) suit un solide C3D8 ou C3D10 sur
plusieurs rampes de température et de pression. Le même calcul CalculiX
conserve les déformations plastiques et l’écrouissage à chaque inversion
de charge. Les appuis restent fixes.

Le modèle suppose de petites déformations, une élasticité isotrope et
une plasticité de von Mises avec
[écrouissage isotrope](https://www.feacluster.com/CalculiX/ccx_2.18/doc/ccx/node314.html).
Les exemples ci-dessous utilisent un matériau fictif à propriétés constantes.
L’[étape 8](HOT_CYCLES.md) ajoute les lois en température et deux cas de
paroi en cuivre. Le modèle ne prédit ni l’effet Bauschinger, ni le fluage, ni
le nombre de cycles avant rupture.

## Exemple

Depuis la racine du dépôt, avec CCX dans le PATH ou la variable `CCX`
pointant vers l’exécutable, lancer les vérifications et la démonstration.

```sh
julia --threads=1 --project=. validation/calculix/test_cycles.jl
julia --threads=1 --project=. validation/calculix/cycles.jl
```

On peut aussi calculer les trois cycles d’une barre bloquée axialement.

```julia
using GaSdf
include("validation/calculix/slab.jl")
g = CalculixSlab.slab_grid(2)
mesh = voxel_mesh(g)
fixed(p) = (p[1] == 0, p[2] == 0, p[3] in (0,4))
history = solve_calculix_cycles(mesh; E_MPa=100_000., nu=0.25,
    alpha_per_K=1e-5, reference_K=300., plastic_curve=[(100.,0.)],
    fixed, temperatures_K=repeat([600.,300.],3),
    output_base="output/calculix/cycles/bar")
s = last(history)
@show maximum(s.peeq) extrema(s.mechanics.stress_MPa[3,:,:])
fields = calculix_fields(g,s)
export_vtk(s,"output/calculix/cycles/bar_cold.vtu")
```

- Chaque couple de `plastic_curve` donne la contrainte d’écoulement
  en MPa puis la déformation plastique équivalente, en fraction. La
  première déformation vaut zéro. Une ligne suffit pour la plasticité
  parfaite. Plusieurs lignes décrivent une courbe d’écrouissage croissante
  ou avec paliers. Avec plusieurs lignes, `solve_calculix_cycles` avertit
  si la PEEQ dépasse le dernier point fourni.
- Chaque entrée de `temperatures_K` est une température uniforme ou un
  vecteur de températures nodales issu par exemple de `nodal_temperatures`.
  Pour un seul état non uniforme, écrire `temperatures_K=[T]`.
- La fonction optionnelle `pressure_MPa(i, face)` donne la pression
  appliquée à la fin de la rampe i, positive en compression.
  Renvoyer zéro sur les faces déchargées. Le module annule explicitement
  les pressions appliquées à la rampe précédente. Une pression qui ne
  touche aucune face sur tout l’historique déclenche une erreur.
  `export_calculix_cycles` renvoie dans `loads` le nombre de faces, l’aire
  et la résultante de chaque rampe.
- Une rampe dure une unité de pseudo-temps. Le solveur peut réduire le
  pas maximal de `1/substeps` (0,1 par défaut). Le lecteur conserve la fin
  de chaque rampe. Pour observer des points intermédiaires, les inclure
  dans les états prescrits. Les champs thermiques sont interpolés entre
  les états imposés, sans calcul thermique transitoire.
- Pour une exécution séparée, utiliser `export_calculix_cycles(mesh, chemin; …)`
  puis `read_calculix_cycles(mesh, chemin_dat; n_steps=6)`. Conserver les
  mêmes identifiants de nœuds et d’éléments. Le lecteur vérifie l’ordre
  des étapes, leur temps final et la présence de chaque enregistrement.

## Lire les résultats

`s.mechanics` fournit les [résultats mécaniques](RESULTS.md). Le tableau
`s.peeq[point, élément]` contient la [déformation plastique équivalente
cumulée](https://www.feacluster.com/CalculiX/ccx_2.18/doc/ccx/node266.html).
Elle compte le trajet plastique dans les deux sens. Pour connaître le
raccourcissement permanent, mesurer le déplacement après décharge complète.
Pour quantifier la plasticité supplémentaire au cours d’un cycle, soustraire
les tableaux aux deux extrémités du cycle avant de chercher le maximum.

La [démonstration](cycles.jl) produit les INP, DAT et un [tableau des
résultats](cycles.csv) dans `output/calculix/cycles/`. Ouvrir la série
`slab_1.vtu` à `slab_6.vtu` dans ParaView. Les numéros impairs correspondent
à la plaque chaude sous pression, les pairs au retour à froid sans pression.
`PEEQ_max` donne le maximum de chaque élément. Le champ `peeq_max` de
GaSdf utilise les centres de voxels couverts. En cas de face commune,
il retient l’élément présentant le plus grand cumul. Pour chercher le
pic global, utiliser directement le tableau aux points d’intégration.

## Vérification sur barre de 2 × 2 × 4 mm

Les [tests](test_cycles.jl) comparent deux briques C3D8 et six tétraèdres
C3D10 aux mêmes solutions uniaxiales. E = 100 GPa, ν = 0,25 et
α = 10⁻⁵ K⁻¹. La température initiale est de 300 K.

**Cycles thermiques.** Les extrémités sont bloquées axialement et les
faces latérales peuvent se dilater. Avant plastification, la contrainte
axiale vaut −EαΔT. La limite d’élasticité reste à 100 MPa. Pour inverser
complètement la plastification, il faut traverser les 200 MPa du domaine
élastique lors du retour à froid.

| Pic | σ axiale à chaud | σ axiale à froid | PEEQ après les cycles 1, 2 et 3 |
|---|---:|---:|---:|
| 380 K | −80 MPa | 0 MPa | 0 · 0 · 0 |
| 450 K | −100 MPa | +50 MPa | 0,05 % · 0,05 % · 0,05 % |
| 600 K | −100 MPa | +100 MPa | 0,30 % · 0,50 % · 0,70 % |

À 450 K, la première montée plastifie la barre et les cycles suivants
sont élastiques. À 600 K, le cumul augmente de 0,20 point de pourcentage
par cycle supplémentaire malgré des contraintes extrêmes inchangées.

**Décharge mécanique.** Une seule extrémité reste bloquée axialement.
L’écrouissage vaut 10 GPa. À 120 MPa en compression, la déformation
plastique vaut (120 − 100)/10 000 = 0,002 en valeur absolue. La barre
raccourcit de 12,8 µm sous pression et conserve 8 µm de raccourcissement
après décharge. Les deux cycles suivants reproduisent cette valeur.

## Plaque sous gradient et pression

On reprend la [plaque](README.md) bloquée latéralement. Le transfert
thermique donne un profil de 380 à 540 K sous 6 MPa. Chaque décharge
ramène la plaque à 300 K et la pression à zéro. L’écrouissage est celui
de l’essai de compression. Les appuis latéraux demeurent en place à froid.

Le test calcule indépendamment la réponse de chaque couche à sa température
moyenne. Avec σzz = −p, σxx = σyy et q = σxx − σzz, la contrainte d’essai
vaut q⋆ = ((1 − 2ν)p − E(αΔT + εᵖxx))/(1 − ν). Si |q⋆| dépasse la limite
courante Y, l’incrément de PEEQ vaut (|q⋆| − Y)/(H′ + E/(2(1 − ν))), où
H′ est la pente d’écrouissage. On ajoute la moitié de cet incrément,
avec le signe de q⋆, à chacune des deux déformations plastiques latérales.

| Fin du 3ᵉ cycle | PEEQ maximale | Écart à la surface |
|---|---:|---:|
| 4 couches | 0,4026 % | 0,1116 point |
| 8 couches | 0,4584 % | 0,0558 point |
| Solution analytique à la surface chaude | 0,5142 % | — |

La valeur de la dernière couche sous-estime celle de la surface. Le test
compare aussi les contraintes et le déplacement axial à chaque rampe.
Avec huit couches, réduire le pas maximal de 0,1 à 0,05 conserve la PEEQ
finale maximale à 10⁻⁹ près en fraction.
