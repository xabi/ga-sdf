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

### Fonctions de pont (export.jl)

| Fonction | Sens | Description |
|---|---|---|
| `density_to_sdf(result)` | topopt → SDF | Grille `Float32` (négatif = matière), pour marching cubes |
| `density_as_modulation(result)` | topopt → SDF | Closure `Vec3→Float32`, module un lattice adaptatif |
| `topopt_to_sdf_fn(result)` | topopt → SDF | Closure `Vec3→Float32` en convention SDF, pour booleans |
| `passive_from_sdf(m, sdf_solid, sdf_void)` | SDF → topopt | Indices d'éléments passifs depuis une géométrie SDF |

### Sens SDF → topopt : `passive_from_sdf`

Permet d'injecter une géométrie CEM existante dans le domaine topopt :
forcer solide la paroi externe d'un aerospike, forcer vide les canaux de refroidissement,
et laisser l'optimiseur décider du reste.

```julia
# Domaine : boîte englobante du composant
m  = TopOptMesh(80, 40, 20, lx=100f0, ly=50f0, lz=25f0)
pr = SIMPParams(physics=:mechanical, volfrac=0.35, rmin=2.5)

# Géométrie existante
outer_shell = p -> sdf_sphere(p, 40f0) |> x -> max(x, -sdf_sphere(p, 38f0))  # coque
cooling_ch  = p -> sdf_cylinder(p, 2f0, 60f0)  # canaux à vider

passive_solid, passive_void = passive_from_sdf(m, outer_shell, cooling_ch)

grid = ferrite_grid(m)
dh   = setup_dofhandler(pr, grid)
# ... BCs, charges ...
result = simp_solve(pr, m, ch, f;
                    passive_solid=passive_solid, passive_void=passive_void)
```

### Sens topopt → SDF : `topopt_to_sdf_fn`

Retourne une closure `Vec3→Float32` utilisable directement dans les booleans ga-sdf.
Contrairement à `density_to_sdf` (tableau discret), la closure est continue et
s'intègre dans le pipeline SDF sans conversion intermédiaire.

```julia
result = simp_solve(pr, m, ch, f)

struct_sdf = topopt_to_sdf_fn(result)          # Vec3 → Float32
shell_sdf  = aerospike_spike_body_sdf(spike)

# Intersecter la géométrie optimisée avec l'enveloppe CEM
final_sdf  = p -> sdf_intersect(shell_sdf(p), struct_sdf(p))

# Voxeliser et exporter
vox = voxelize(final_sdf, bbox_min, bbox_max, resolution=1.0f0)
export_stl(vox, "output/structural_spike.stl")
```

### Intégration dans la chaîne CEM : `TopOptProblem` / `TopOptSolution`

Maillon CEM défini dans `cem/cem_topopt.jl` :

```
SpikeProblem → SpikeSolution
  → CoolingProblem → CoolingSolution
    → TopOptProblem → TopOptSolution   ← topopt ici
      → InfillProblem → render
```

Le bbox, les contraintes passives (vide hors du remaining_solid amont)
et l'offset de coordonnées sont tous déduits automatiquement de `upstream`.
L'utilisateur ne fournit que la physique (SIMPParams) et les CL/charges
via `setup_fn` :

```julia
cooling_sol = solve(CoolingProblem(...))

topopt_pr = TopOptProblem(
    cooling_sol,
    SIMPParams(volfrac=0.35, rmin=2.0, physics=:mechanical),
    (m, grid, dh) -> begin
        ch = ConstraintHandler(dh)
        add!(ch, Dirichlet(:u, getfacetset(grid, "left"), (x,t)->zeros(3)))
        close!(ch); update!(ch, 0.0)
        f = zeros(ndofs(dh))
        f[3*node_id(m, m.nx, m.ny÷2, m.nz÷2) - 1] = -1.0
        ch, f
    end;
    resolution_mm = 2.0)

topopt_sol = solve(topopt_pr)

# geometry_sdf retourne une closure Vec3→Float32 en coords monde
sdf_fn = geometry_sdf(topopt_sol)
vox    = voxelize(sdf_fn, bmin, bmax, 1.0f0)
export_stl(vox, "output/structure.stl")
```

---

## Pistes à explorer

- [x] Implémenter le cas mécanique de base (cantilever 3D)
- [x] Implémenter le cas thermique
- [x] Connecter la sortie density field au pipeline SDF
- [x] `passive_from_sdf` : domaine topopt depuis une géométrie SDF
- [x] `topopt_to_sdf_fn` : résultat topopt comme closure SDF continue
- [x] `TopOptProblem` / `TopOptSolution` dans la chaîne CEM
- [ ] Tester sur une géométrie réelle (corps de tuyère, ailette)
- [ ] Évaluer si un solveur itératif (CG + préconditionneur) est nécessaire
      pour les maillages fins (> 100k éléments)
- [ ] Multi-physique : contrainte thermique + mécanique simultanée
