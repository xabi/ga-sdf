# Architecture SDF vs Voxel — notes de conception

## Le problème du pipeline actuel

Le pipeline enchaîne des allers-retours entre deux représentations :

```
SDF analytique
  → voxelize          (SDF → grille voxel, résolution A)
  → carve_path!       (opération sur la grille voxel)
  → recompute_sdf!    (grille voxel → SDF approché, par BFS*)
  → voxelize          (SDF → grille voxel, résolution B pour topopt)
  → topopt_to_sdf_fn  (grille voxel → SDF approché, par interpolation trilinéaire)
  → marching cubes    → STL
```

*BFS = Breadth-First Search, parcours en largeur, ici utilisé pour recalculer des distances à la surface depuis la grille voxel. C'est une approximation — les gradients résultants sont bruités, surtout aux courbures.*

Chaque conversion introduit une erreur et un coût. Le `recompute_sdf!` est particulièrement problématique : c'est une re-distanciation approximative d'une géométrie déjà approximée, et dans la plupart des cas personne n'a besoin d'un SDF ferme à ce moment-là — juste d'une grille voxel mise à jour.

---

## Deux représentations, pas deux phases

La question n'est pas "quand passer de SDF à voxel" — les deux représentations coexistent tout au long du design. Le harmonic path planning et le topopt FEM sont tous les deux du design, et ils utilisent tous les deux naturellement la grille voxel. La vraie question est : **quelle représentation est naturelle pour quelle opération ?**

### Ce qui est naturel sur grille voxel

**Solveur harmonique (Laplace) et planification de chemins**

Le solveur résout `∇²φ = 0` sur le domaine intérieur, puis les chemins suivent le gradient `∇φ` (intégration Runge-Kutta d'ordre 4). Le SDF analytique n'intervient pas ici — il sert uniquement à définir quels voxels sont intérieurs (masque binaire) et où sont les ports d'entrée/sortie (conditions aux limites). Une grille voxel binaire remplit exactement ce rôle.

**Optimisation topologique (SIMP + critères d'optimalité)**

Le maillage Ferrite (éléments hexaédriques Q1) *est* la grille voxel. Le filtre de densité, le calcul de sensibilité, la mise à jour par critères d'optimalité — tout tourne nativement sur la grille.

**Découpe et remplissage**

`carve_path!`, `paint_path!` : flipper des voxels de solide à vide. La détection de zones connexes (`InfillProblem`) utilise déjà un DFS (Depth-First Search, parcours en profondeur) sur la grille.

### Ce qui est naturel avec le SDF analytique

**Normales de surface exactes**

Le gradient d'un SDF analytique a la propriété eikonale : `|∇SDF| = 1` partout, et `∇SDF(p)` pointe toujours vers la surface la plus proche, avec une précision arbitraire. Sur une grille voxel, la normale s'obtient par différences finies — bruité aux courbures et aux arêtes.

`surface_coverage_paths` trace des chemins *sur* la surface et a besoin de cette normale pour projeter les points et orienter les trajectoires.

**Requêtes de distance à la paroi**

`sdf(p)` donne directement l'épaisseur de matière entre un point et la surface la plus proche. Sur une grille voxel il faudrait calculer une transformée de distance (Fast Marching, i.e. propagation de front de distance par voisinage) — coûteux et toujours moins précis.

**Géométrie paramétrique et lissage**

`sdf_smooth_union(a, b, k)` produit des congés continus entre deux formes. Sur voxels c'est juste `min(a_grid, b_grid)` — frontière pixelisée. Changer `R_mm = 25 → 30` relance le pipeline analytiquement en quelques ms ; en voxels pur la géométrie est figée.

---

## Ce qu'il faudrait changer

Le seul vrai problème est `recompute_sdf!` : il convertit une grille voxel en SDF approché alors que les étapes suivantes auraient juste besoin de la grille voxel directement. Supprimer ces conversions inutiles suffirait à nettoyer le pipeline sans abandonner aucune des deux représentations.

`CEMSolution.remaining_solid` pourrait retourner soit une fonction SDF (pour les opérations qui en ont besoin : normales, épaisseur) soit directement une référence à la grille voxel courante (pour les opérations qui travaillent sur la grille). Les deux en parallèle, chacun utilisé là où il est naturel.

---

## Résumé

| Opération | SDF analytique | Grille voxel |
|-----------|---------------|--------------|
| Définition géométrique | ✓ exact, paramétrique | approché, figé |
| Smooth unions / congés | ✓ continus | arêtes pixelisées |
| Normales de surface | ✓ exact (`\|∇SDF\| = 1`) | bruité (différences finies) |
| Distance à la paroi | ✓ direct | coûteux (transformée de distance) |
| Domaine harmonique + chemins | indifférent | ✓ naturel |
| Topopt FEM | indifférent | ✓ natif |
| Découpe (carve) | détour inutile | ✓ direct |
| Reparamétrisation | ✓ trivial | re-voxelisation nécessaire |
