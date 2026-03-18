# Méthodes de résolution du problème de refroidissement (Cooling Path Planning)

*Document de référence — 2026-03-18*

---

## Vue d'ensemble

Le problème de refroidissement consiste à générer des chemins de canaux qui couvrent uniformément une surface chaude, depuis une zone d'entrée vers une zone de sortie du fluide caloporteur. Ce document recense l'ensemble des familles de méthodes : analytiques 1D, géométriques SDF/topologiques, CFD, et heuristiques/optimisation.

---

## 1. Méthodes analytiques / 1D

Utilisées pour le dimensionnement rapide et la validation physique. Pas de simulation 3D — hypothèses d'écoulement uniforme ou 1D.

### LMTD (Log Mean Temperature Difference)
- Applicable aux échangeurs à contre-courant ou co-courant
- Calcule le flux thermique à partir des températures d'entrée/sortie des deux fluides
- **Limites :** suppose un écoulement uniforme, pas de géométrie complexe

### NTU-Effectivité
- Ne nécessite pas de connaître les températures de sortie a priori
- Paramètre clé : `NTU = UA / (ṁ·cp)_min`
- **Avantage :** adapté aux échangeurs où une sortie est inconnue

### Modèle de Bartz (tuyères)
- Corrélation semi-empirique pour le flux thermique paroi dans les tuyères
- Utilisé dans `cem_aerospike.jl` pour le dimensionnement des canaux régénératifs

---

## 2. Méthodes de conception géométrique (SDF / topologique)

### 2.0 Structures TPMS et Lattice

**Principe :** Remplacement des canaux discrets par des structures périodiques à surface minimale (TPMS) ou des réseaux de lattice avec porosité modulée.

**TPMS (Gyroid, Schwartz P/D, Lidinoid) :**
- Surface/volume d'échange maximaux à perte de charge réduite
- Intégrés dans `ga_sdf.jl` : `sdf_gyroid`, `sdf_schwartz_p`, `sdf_lidinoid`
- Applicable à tout volume SDF par intersection : `sdf_intersect(volume_sdf, tpms_sdf)`
- **Avantage :** pas de chemin à planifier — la géométrie est le canal

**Lattice + contrôle de porosité :**
- Perméabilité locale modulée par un champ scalaire (température cible, flux thermique)
- Densité du lattice `ρ(x,y,z) ∈ [0,1]` pilotée par le champ de sensibilité topologique
- **Lien avec VoxelTopOpt :** les sensibilités SIMP peuvent directement moduler `ρ`

---

## 2b. Méthodes géométriques SDF (implémentées dans ce projet)

### 2.1 Canaux de révolution — `surface_revolution_channels`

**Fichier :** `src/surface_paths.jl`

**Principe :** Algorithme de fusion de canaux méridionaux pour corps de révolution (axisymétrique). Pas de voxelisation — calcul purement analytique.

**Signature :**
```julia
surface_revolution_channels(R_fn, z_base, z_tip, d;
    n_channels=16, n_arc=1000, spiral_turns=0) → Vector{Vector{Vec3}}
```

**Fonctionnement :**
1. Discrétise le profil radial `R_fn(z)` sur `[z_base, z_tip]`
2. Distribue `n_channels` points en entrée sur le périmètre de base
3. Fait progresser chaque canal vers le sommet en maintenant un espacement `d`
4. Fusionne les canaux voisins quand la circonférence diminue (pour le cône/spike)

**Avantages :** très rapide, pas de voxelisation
**Limites :** uniquement surfaces de révolution

---

### 2.2 Couverture volumétrique harmonique — `coverage_paths`

**Fichier :** `src/harmonic_paths.jl`

**Principe :** Résolution de l'équation de Laplace dans le volume, suivi du gradient par intégration RK4.

**Signature :**
```julia
coverage_paths(volume_sdf, entry_sdf, exit_sdf, n_channels;
    bbox_min, bbox_max, resolution,
    entry_dilate, exit_dilate,
    project_sdf, project_level,
    spiral_strength, spiral_dir) → Vector{Vector{Vec3}}
```

**Pipeline :**
1. **Voxelisation** — évalue `volume_sdf` sur une grille 3D
2. **Résolution Laplace** — `harmonic_map(mask, entry_mask, exit_mask)` résout ∇²φ = 0 par solveur LU creux (conditions de Dirichlet φ=0 en entrée, φ=1 en sortie)
3. **Échantillonnage des points de départ** — points frontière de `entry_mask`, triés par PCA angulaire
4. **Intégration RK4** — suit ∇φ de l'entrée vers la sortie dans le volume

**Usage :** canaux internes dans une pièce épaisse (manifold, chambre de combustion)

---

### 2.3 Couverture de surface géodésique — `surface_coverage_paths`

**Fichier :** `src/harmonic_paths.jl`

**Principe :** Identique à `coverage_paths` mais restreint à une coque mince à profondeur constante sous la surface chaude.

**Signature :**
```julia
surface_coverage_paths(hot_surface_sdf, entry_sdf, exit_sdf, n_channels;
    channel_depth, channel_d,
    bbox_min, bbox_max, resolution, solid_sdf,
    entry_dilate, exit_dilate,
    spiral_strength, spiral_dir) → Vector{Vector{Vec3}}
```

**Fonctionnement :**
1. Construit un masque de coque : `hot_surface_sdf(p) ∈ [-channel_depth - ε, 0]`
2. Résout Laplace dans cette coque
3. Intègre ∇φ avec **projection Newton** sur l'iso-surface SDF à chaque pas pour rester sur la surface

**Usage :** canaux de refroidissement régénératif sur une paroi mince (spike, tuyère, chambre)

---

### 2.4 Couverture par champ vectoriel — `field_coverage_paths`

**Fichier :** `src/harmonic_paths.jl`

**Principe :** Combine le champ harmonique (progression entrée→sortie) avec un suivi d'iso-contours (spirale). C'est la méthode la plus robuste pour les surfaces courbées complexes.

**Signature :**
```julia
field_coverage_paths(hot_surface_sdf, entry_sdf, exit_sdf, n_channels;
    channel_depth, channel_d,
    bbox_min, bbox_max, resolution, solid_sdf,
    progress_weight,   # pondération dérive vs spirale
    spiral_dir,        # direction de la spirale (Vec3)
    n_steps) → Vector{Vector{Vec3}}
```

**Construction du champ vectoriel :**

```
n = ∇SDF(p)                         # normale à la surface
d = proj(∇φ(p), plan tangent)       # direction de progression (vers sortie)
l = spiral_dir × cross(n, d)        # direction perpendiculaire (spirale)
v = normalize(l + progress_weight × d)
```

**Fonctionnement :**
- Chaque canal suit `v` indépendamment par RK4
- `progress_weight` contrôle le compromis :
  - `progress_weight ≈ 0` → spirale pure (suit les iso-contours de φ)
  - `progress_weight >> 1` → progression directe entrée→sortie (comme `surface_coverage_paths`)
- **Détection de stagnation** : si un canal ne progresse pas, `progress_weight` est multiplié par 1.5 automatiquement

**Usage :** surface de tout type (cône, bicône, géométrie complexe), couverture uniforme

---

## 3. Méthodes CFD

Méthodes de simulation complète du champ thermo-fluidique. Utilisées en validation ou en boucle d'optimisation externe.

### Volumes finis — OpenFOAM / Fluent
- Résout les équations de Navier-Stokes + énergie sur un maillage volumique
- Champ complet : température `T(x,y,z)`, vitesse `u(x,y,z)`, pression `p`
- **Intégration possible :** exporter le STL issu de `voxelize` + Marching Cubes → maillage OpenFOAM

### Lattice-Boltzmann (LBM)
- Simule l'écoulement via la distribution de particules sur une grille régulière
- **Particulièrement adapté aux géométries issues de voxels** : la grille LBM est directement la grille `Array{Float32,3}` de `voxelize` — pas de conversion de maillage
- Bien adapté aux géométries complexes (TPMS, canaux tortueux, lattice)
- Implémentations Julia : [Oceananigans.jl](https://github.com/CliMA/Oceananigans.jl) (GPU-ready), ou LBM custom avec KernelAbstractions
- **Workflow envisagé :**
  ```julia
  grid, xs, ys, zs = voxelize(solid_sdf, bmin, bmax, 0.5f0)
  # grid < 0 → fluide, grid > 0 → solide
  lbm_solve(grid, inlet_mask, outlet_mask)   # → champ u, T, p
  ```

### FEM couplé thermo-mécanique
- Couple le champ thermique avec les déformations mécaniques (contraintes thermiques)
- Pertinent pour les pièces soumises à des gradients thermiques élevés (chambre, spike)
- Outils : CalculiX, FEniCS, ou `Ferrite.jl` en Julia

---

## 4. Méthodes heuristiques / optimisation

### Algorithmes génétiques
- Exploration topologique large : nombre de canaux, trajectoire, rayon variable
- Pas de gradient requis — adapté aux espaces discrets (topologie de canal)
- **Lien avec ce projet :** le nom `ga-sdf` vient de l'origine GA (Geometric Algebra), mais la combinaison GA-SDF + optimisation génétique est naturelle

### Recuit simulé
- Optimisation de layout de canaux : minimise la température max ou l'écart de température
- Perturbations locales : déplacer un point de chemin, fusionner/séparer deux canaux
- Plus lent que gradient mais évite les minima locaux

### Gradient + méthode adjointe
- Optimisation différentiable : calcule le gradient de la fonction objectif par rapport aux paramètres de conception
- **Implémenté dans VoxelTopOpt** : sensibilités SIMP par méthode adjointe
- Peut piloter directement `progress_weight`, `channel_depth`, ou la densité TPMS

---

## 5. Optimisation topologique (VoxelTopOpt)

Approche différente : pas de génération de chemins explicites, mais optimisation de la distribution de matière.

### FEM thermique 2D/3D — `solve_thermal`, `solve_thermal_3d`

**Principe :** Résout l'équation de la chaleur sur une grille voxel avec densités ρ ∈ [0,1] (SIMP).

**Pipeline :**
1. Assemble la matrice de rigidité thermique `K(ρ)`
2. Résout `K·T = f` (CPU, GPU via KernelAbstractions)
3. Calcule les sensibilités par méthode adjointe → gradient pour l'optimiseur

**Variantes disponibles :**
- `solve_thermal` / `solve_thermal_3d` — solveur direct CPU
- `solve_thermal_3d_fast` — solveur préconditionné (DiagPrecond, SgsPrecond)
- `solve_thermal_3d_gpu` — kernel GPU (CUDA/Metal)

---

## 6. Tableau comparatif

| Méthode | Géométrie | Vitesse | Robustesse | Contrôle |
|---------|-----------|---------|------------|---------|
| LMTD / NTU / Bartz | 1D | Instantané | Limitée | paramètres physiques |
| `surface_revolution_channels` | Révolution uniquement | Très rapide | Bonne | `n_channels`, `spiral_turns` |
| TPMS / Lattice | Volume 3D | Très rapide | Excellente | paramètre d'échelle, `ρ(x)` |
| `coverage_paths` | Volume 3D | Moyenne | Bonne | `n_channels`, `spiral_strength` |
| `surface_coverage_paths` | Surface quelconque | Moyenne | Moyenne | `channel_depth`, `spiral_strength` |
| `field_coverage_paths` | Surface quelconque | Moyenne | **Très bonne** | `progress_weight`, `spiral_dir` |
| FEM TopOpt (SIMP) | Volume 3D | Lente (itératif) | Excellente | `ρ` par voxel |
| LBM | Volume 3D | Moyenne–lente | Excellente | résolution grille |
| Volumes finis (OpenFOAM) | Volume 3D | Lente | Excellente | paramètres solveur |
| Algorithmes génétiques | Quelconque | Très lente | Bonne | population, mutations |

---

## 7. Intégration dans le framework CEM

Le choix de la méthode est contrôlé par `CoolingProblem.path_method` :

```julia
CoolingProblem(
    ...
    path_method = :field,              # ou :surface_revolution, ou rien (harmonic par défaut)
    progress_weight = 0.3,
    spiral_dir = Vec3(0, 0, 1),
)
```

Le dispatcher `solve()` dans `cem_framework.jl` route automatiquement vers la bonne fonction.
