# Optimisation topologique avec Ferrite.jl

*Document de conception — 2026-03-19*

---

## Objectif

Intégrer un module d'optimisation topologique dans le pipeline ga-sdf, de façon à produire
automatiquement un champ de densité optimisé (structurel ou thermique) qui alimente
directement la conversion SDF → structures CEM existantes.

```
load / heat source
       ↓
  [FEM Ferrite]  ←── densités ρ ∈ [0,1]
       ↓
  sensibilités dC/dρ
       ↓
  [filtre spatial]
       ↓
  [OC update]
       ↓
  density field ──→ SDF (marching cubes) ──→ lattice / canaux CEM
```

---

## Pourquoi Ferrite plutôt que TopOpt.jl

TopOpt.jl existe mais est bloqué sur une ancienne API Ferrite (pré-0.4). Le porter
représente autant de travail que repartir from scratch, avec en plus une dette technique
héritée. Ferrite.jl actuel est propre, activement maintenu, et le champ de densité produit
sur maillage hex s'interface naturellement avec le pipeline SDF existant.

---

## Méthode : SIMP + OC

**SIMP** (Solid Isotropic Material with Penalization) est la méthode standard.
Chaque cellule du maillage a une densité ρ ∈ [0, 1]. La propriété matériau est pénalisée :

```
E(ρ) = Emin + (E0 - Emin) · ρ^p       # mécanique
κ(ρ) = κmin + (κ0 - κmin) · ρ^p       # thermique
```

Avec `p ≥ 3`, les densités intermédiaires deviennent "coûteuses" : l'algo converge
vers des solutions binaires (solide / vide).

**OC** (Optimality Criteria) est le schéma de mise à jour. À chaque itération :
1. Résoudre le système linéaire `K·u = f`
2. Calculer les sensibilités `dC/dρ`
3. Filtrer (évite le damier)
4. Mettre à jour ρ par bisection sur le multiplicateur de Lagrange

---

## Physiques supportées

### Mécanique structurelle

| Grandeur        | Description                              |
|-----------------|------------------------------------------|
| `u`             | Déplacement nodal (3 dofs/noeud)         |
| `f`             | Force extérieure                         |
| `K`             | Matrice de raideur                       |
| `C = f·u`       | Compliance (à minimiser)                 |
| Matrice `C`     | Loi de Hooke 3D (6×6, notation Voigt)    |
| Matrice `B`     | Déformation–déplacement (6×24 par élém) |
| CL Dirichlet    | Déplacement imposé (encastrement)        |
| CL Neumann      | Force / pression imposée                 |

```julia
ip = Lagrange{RefHexahedron, 1}()^3   # 3 composantes
# → 8 noeuds × 3 = 24 dofs/élément, ke de taille 24×24
```

### Thermique (conduction)

| Grandeur        | Description                              |
|-----------------|------------------------------------------|
| `T`             | Température nodale (1 dof/noeud)         |
| `q`             | Flux de chaleur imposé                   |
| `K_th`          | Matrice de conductivité                  |
| `C = q·T`       | Compliance thermique (à minimiser)       |
| Conductivité    | Scalaire κ (isotrope)                    |
| Assemblage      | `ke[i,j] = ∫ κ · ∇Nᵢ · ∇Nⱼ dΩ`        |
| CL Dirichlet    | Température imposée (paroi froide)       |
| CL Neumann      | Flux imposé (source de chaleur)          |

```julia
ip = Lagrange{RefHexahedron, 1}()      # scalaire (^1 implicite)
# → 8 noeuds × 1 = 8 dofs/élément, ke de taille 8×8
```

### Correspondance mécanique ↔ thermique

| Mécanique       | Thermique           |
|-----------------|---------------------|
| Déplacement `u` | Température `T`     |
| Force `f`       | Flux de chaleur `q` |
| Raideur `K`     | Conductivité `K_th` |
| Module `E`      | Conductivité `κ`    |
| Matrice C (6×6) | Scalaire `κ`        |
| Matrice B (6×24)| Gradients `∇N` (3×8)|
| Encastrement    | T imposée           |

Les sensibilités ont la même structure dans les deux cas (problème auto-adjoint) :

```
dC/dρ = -p · ρ^(p-1) · xₑᵀ · k₀ · xₑ     # x = u ou T
```

---

## Filtre spatial

Sans filtre, SIMP converge vers un **damier** (alternance solide/vide à l'échelle d'un
pixel) — artefact numérique non fabricable.

Le filtre de densité remplace chaque ρₑ par une moyenne pondérée des cellules voisines
dans un rayon `r` :

```
ρ̃ₑ = Σⱼ Hₑⱼ · ρⱼ / Σⱼ Hₑⱼ       avec  Hₑⱼ = max(0, r - ‖cₑ - cⱼ‖)
```

La matrice `H` est creuse et calculée une seule fois avant la boucle. Les sensibilités
sont également filtrées par la règle de dérivation en chaîne.

---

## Structure du code

```
topopt/
├── params.jl          # SIMPParams
├── mesh.jl            # génération maillage + facesets
├── fem.jl             # DofHandler, assembly mécanique et thermique
├── sensitivity.jl     # calcul dC/dρ
├── filter.jl          # build_filter_matrix, apply_filter!
├── oc.jl              # oc_update! (bisection)
├── solve.jl           # boucle principale
└── export.jl          # VTK + conversion → SDF ga-sdf
```

Les modules `fem.jl`, `sensitivity.jl` sont les seuls à changer entre mécanique et
thermique. Tout le reste est partagé.

---

## Intégration dans ga-sdf

Le champ de densité `ρ ∈ [0,1]` sur grille hex est directement utilisable comme
champ scalaire dans le pipeline SDF existant :

- Seuil `ρ > 0.5` → géométrie binaire → SDF via marching cubes
- Utiliser `ρ` comme `density_fn` dans `sdf_adaptive_lattice` pour une infill
  dont l'épaisseur suit la carte de densité optimisée
- Combiner avec `InfillProblem` pour appliquer lattice/canaux uniquement dans
  les zones denses

---

## Pistes à explorer

- [ ] Implémenter le cas mécanique de base (cantilever 3D) et valider contre les
      résultats classiques de la littérature (99-line MATLAB, etc.)
- [ ] Implémenter le cas thermique et valider sur un problème de conduction simple
- [ ] Connecter la sortie density field au pipeline SDF (`marching_cubes` ou
      `sdf_adaptive_lattice`)
- [ ] Tester sur une géométrie réelle ga-sdf (ex : corps de tuyère, ailette de
      refroidissement)
- [ ] Évaluer si un solveur itératif (CG + préconditionneur) est nécessaire pour
      les maillages fins (> 100k éléments)
- [ ] Multi-physique : contrainte thermique + mécanique simultanée (deux solves,
      une mise à jour OC commune)
