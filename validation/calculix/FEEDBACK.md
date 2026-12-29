# Étape 7 · Renforcement guidé par les contraintes

[La boucle](../../src/calculix_feedback.jl) épaissit une pièce voxelisée
à partir du champ de von Mises calculé par CalculiX. La grille de départ
est conservée. L’utilisateur délimite les zones modifiables et fixe la
quantité de matière disponible. La boucle choisit quelle zone renforcer,
reconstruit le maillage et recalcule les contraintes après chaque essai.

## Essai à volume égal

La [démonstration](feedback.jl) représente un quart d’éprouvette en
compression. Les plans x = 0 et y = 0 sont des plans de symétrie. La base
est bloquée selon z. La face supérieure reçoit 10 MPa sur 1,5 mm², soit
15 N en compression. L’aire et la résultante sont vérifiées avant chaque
calcul. Le matériau fictif est élastique, avec E = 100 GPa et ν = 0,25.

La pièce modélisée mesure 20 mm de long et 0,5 mm d’épaisseur. Sa largeur
de 3 mm est réduite à 1,5 mm dans la zone A (z entre 3 et 8 mm) et à
2,25 mm dans la zone B (z entre 12 et 17 mm). Le noyau, les appuis et les
surfaces chargées sont protégés. L’objectif de démonstration est une baisse
du pic de 20 % avec au plus 1,25 mm³ supplémentaires.

| Variante | Volume (mm³) | Pic à 0,25 mm (MPa) | Pic à 0,125 mm (MPa) |
|---|---:|---:|---:|
| Initiale | 24,375 | 34,64 | 43,77 |
| Première couche en A | 25,000 | 30,10 | — |
| Deux couches en A | 25,625 | 26,15 | 32,76 |
| Témoin avec deux couches en B | 25,625 | 34,84 | 44,10 |

[Résultats numériques](feedback.csv). L’algorithme choisit A deux fois.
Le pic baisse de **24,52 %** au pas de 0,25 mm et de **25,15 %** au pas de
0,125 mm, pour **5,13 %** de volume supplémentaire. Placer le même volume
en B laisse le pic près de sa valeur initiale. La vérification fine divise
chaque brique en huit en conservant la géométrie des marches.

**Limite de lecture.** Les angles rentrants vifs concentrent les contraintes.
La hausse du pic absolu quand le pas diminue empêche de conclure à une
contrainte de surface convergée. Le gain relatif est retrouvé aux deux
résolutions. Un seuil absolu doit être vérifié séparément. Cette expérience
ne qualifie aucune pièce et n’évalue ni flambement, ni fatigue, ni plasticité.

## Reproduire

Depuis la racine du dépôt, avec CCX dans le PATH ou la variable `CCX`
pointant vers l’exécutable, lancer

```sh
julia --threads=1 --project=. validation/calculix/test_feedback.jl
julia --threads=1 --project=. validation/calculix/feedback.jl
```

Ouvrir `initial.vtu`, `step_1_A.vtu`, `step_2_A.vtu` et `control.vtu`
dans `output/calculix/feedback/` avec la même échelle de couleur pour
`von_mises_max_MPa`. Le fichier `comparison.csv` inclut les calculs fins.

```julia
using GaSdf
include("validation/calculix/feedback.jl")
using .Reinforcement: coupon, solve, zone, intact
r = reinforce_calculix(coupon(), solve; zone, check_geometry=intact,
    max_added_mm3=1.25, target_ratio=0.8, max_evaluations=4, confirm=true)
@show r.status r.feasible r.confirmed r.best.metrics
if r.feasible && r.confirmed === true
    g = r.best.candidate
    fields = calculix_fields(g,r.best.artifact)
    export_vtk(r.best.artifact,"output/calculix/feedback/accepted.vtu")
end
```

## Adapter la boucle

- `zone(p, face)` renvoie un symbole qui regroupe les centres libres
  adjacents par face, ou `nothing` pour ignorer cette face. Un voxel de
  coin rentrant touchant plusieurs faces exposées peut encore être proposé
  par une face voisine : pour protéger un volume, filtrer sur `p` (en mm)
  et vérifier les zones protégées dans `check_geometry`. Réserver
  une marge dans la grille. Les additions ne sortent jamais des axes.
  La protection concerne le signe aux centres. La redistanciation peut
  changer les valeurs du SDF et la position interpolée de son niveau zéro.
- `check_geometry(g, mesh)` doit vérifier les invariants propres à la
  pièce, notamment la préservation des passages et des interfaces. Avec
  `confirm=true`, cette fonction (comme `solve`) est aussi appelée sur la
  grille subdivisée au demi-pas `dx/2` (centres décalés de `±dx/4`,
  `8×` éléments) : tester les géométries par coordonnées mm plutôt que
  par indices fixes. Le code vérifie déjà le budget volumique et exige un
  seul solide connexe par faces. Une géométrie refusée ne déclenche aucun
  calcul mécanique.
- `solve(g, mesh)` doit restituer un `CalculixResult` sur le nouveau maillage
  C3D8, à sollicitations comparables. `solve_calculix_pressure` fournit
  le cas élastique sous pression avec contrôle de charge obligatoire.
  Si la thermique dépend de la géométrie, recalculer puis transférer la
  température pour chaque essai. Les fonctions doivent laisser leurs
  arguments intacts.
- La [boucle de conception](../../src/design_loop.jl) essaie les zones
  par pic local décroissant. Une proposition ajoute une couche entière
  et reconstruit le SDF. Le critère de décision est le maximum global
  aux points d’intégration. La première amélioration dépassant
  `min_improvement_MPa` ou atteignant la cible est retenue. Un essai
  rejeté laisse la meilleure grille inchangée. Il n’y a ni retrait de
  matière ni garantie d’optimalité.
- Si `limit_MPa` et `target_ratio` sont tous deux donnés, la cible la plus
  stricte s’applique. Le rapport est calculé par rapport au pic initial
  de chaque résolution. `max_evaluations` inclut le calcul initial. La
  confirmation facultative ne se lance que si la boucle grossière atteint
  une solution faisable (`best.feasible`) ; elle ajoute alors jusqu’à deux
  calculs hors budget (sinon le statut d’échec initial est conservé avec
  `confirmed === nothing`). Vérifier `r.feasible` et `r.confirmed` avant de retenir la pièce.
  `r.history` conserve les essais et leurs résultats, y compris les refus.
  Pour les grandes grilles, prévoir la mémoire des maillages conservés.
