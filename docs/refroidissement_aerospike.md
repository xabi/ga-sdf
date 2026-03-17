# Conception d'un moteur aérospike — Notes de session

Notes de conception — session du 2026-03-15.

---

## Table des matières

1. [Algorithmes sur ensembles de voxels](#1-algorithmes-sur-ensembles-de-voxels)
2. [Couverture de volume vs chemin le plus court](#2-couverture-de-volume-vs-chemin-le-plus-court)
3. [CEM refroidissement aérospike](#3-cem-refroidissement-aérospike)
4. [Path planning : couvrir une couche du spike](#4-path-planning--couvrir-une-couche-du-spike)
5. [Pipeline complet refroidissement](#5-pipeline-complet-refroidissement)
6. [Généralisation à tout volume 3D](#6-généralisation-à-tout-volume-3d)
7. [CEM chambre de combustion et nozzle](#7-cem-chambre-de-combustion-et-nozzle)
8. [Connexion avec le code existant](#8-connexion-avec-le-code-existant)
9. [À implémenter](#9-à-implémenter-prochaine-session)

---

## 1. Algorithmes sur ensembles de voxels

### Pathfinding (chemin optimal)

| Algorithme | Principe | Usage idéal |
|---|---|---|
| **Fast Marching Method (FMM)** | Propagation de front de distance continue | Chemin optimal dans volume SDF — généralise `offset()` |
| **A\* sur graphe de voxels** | Graphe nœuds/arêtes, heuristique SDF | Chemin discret avec obstacles |
| **Jump Point Search (JPS)** | A* optimisé pour grilles régulières | Grilles denses, haute performance |
| **Medial Axis / Squelettisation** | Maxima locaux de `\|∇SDF\|` | Couloirs naturels d'un volume |
| **Flow Fields** | Champ de gradient vers destination | Multi-agents, GPU-friendly |

La **FMM** est le point d'entrée naturel : elle opère directement sur le champ SDF existant et produit des chemins optimaux dans des volumes 3D avec obstacles.

### Optimisation de forme

| Algorithme | Principe | Usage idéal |
|---|---|---|
| **Topology Optimization (SIMP/BESO)** | Densité par voxel ∈ [0,1], gradient de performance | Distribution de matière optimale |
| **Level-Set Evolution** | EDP `∂φ/∂t + v\|∇φ\| = 0`, vitesse = gradient de perf. | Évolution de surface, compatible SDF |
| **CMA-ES / Algorithmes évolutionnaires** | Optimisation de paramètres continus | Paramètres de forme |
| **Differentiable SDF** | Gradient descent via `ForwardDiff.jl` / `Zygote.jl` | Si paramètres SDF différentiables |

---

## 2. Couverture de volume vs chemin le plus court

Problème différent : **Coverage Path Planning (CPP)** — visiter tous les voxels d'un volume, pas trouver le plus court chemin.

| Algorithme | Principe | Usage idéal |
|---|---|---|
| **Spanning Tree Coverage (STC)** | Arbre couvrant + parcours Euler | Couverture complète garantie |
| **Boustrophedon 3D** | Zigzag par couches, orienté selon l'inertie | Géométries allongées |
| **Courbe de Hilbert 3D** | Courbe fractale espace-remplissant | Grilles régulières, GPU-friendly |
| **Wavefront BFS** | Propagation depuis source, ordre de visite par distance | Spirale naturelle depuis centre |
| **Carte harmonique + lignes de flux** | `∇²φ = 0`, chemins = lignes de gradient | Couverture avec entrée/sortie fixées |

La **carte harmonique** est la plus adaptée au cas des canaux de refroidissement : elle produit des chemins qui vont naturellement de l'entrée à la sortie en couvrant la surface, avec une longueur quasi-uniforme entre canaux.

---

## 3. CEM refroidissement aérospike

### Contexte

Le liquide entre par le bord externe de la couche du spike, circule dans les canaux, et ressort par la partie centrale. Le CEM détermine les dimensions physiques des canaux à partir des conditions opératoires.

### Entrées utilisateur

- Débit volumique `Q` [m³/s]
- Température du fluide `T_fluid` [K]
- Nature du fluide (viscosité `ν`, conductivité `k`, Prandtl `Pr`, densité `ρ`)
- Zone d'entrée du liquide (bord externe de la couche)
- Zone de sortie du liquide (partie centrale du spike)
- Couche SDF à refroidir

### Relations physiques

```
Re = 4Q / (π·d·ν)           # Nombre de Reynolds dans un canal de diamètre d
Nu = 0.023·Re^0.8·Pr^0.4    # Corrélation de Dittus-Boelter (refroidissement forcé)
h  = Nu·k / d               # Coefficient de convection [W/m²K]

q_wall = h·(T_wall - T_fluid)    # Flux thermique absorbé par unité de surface [W/m²]

f  = 0.316·Re^(-0.25)       # Friction de Blasius
ΔP = f·(L/d)·(ρ·v²/2)      # Perte de charge de Darcy-Weisbach
```

### Sorties du CEM

| Variable | Description |
|---|---|
| `d` | Diamètre optimal du canal |
| `n_ch` | Nombre de canaux en parallèle pour couvrir la surface |
| `ΔP` | Perte de charge totale par canal |
| `h` | Coefficient de convection |
| `L_total` | Longueur totale de canal nécessaire |

---

## 4. Path planning : couvrir une couche du spike

### Algorithme principal : Carte harmonique + lignes de flux

#### Principe

1. Définir une fonction scalaire φ sur la couche :
   - `φ = 0` sur la zone d'entrée (bord externe)
   - `φ = 1` sur la zone de sortie (centre)
   - `φ` satisfait l'équation de Laplace `∇²φ = 0`

2. Les **iso-lignes de φ** donnent la distribution circumférentielle uniforme.

3. Les **lignes de gradient ∇φ** donnent la direction naturelle des canaux.

4. On échantillonne `n_ch` points équidistants sur le bord d'entrée → `n_ch` canaux.

```
Entrée (φ=0) ──→ intégration de ∇φ ──→ Sortie (φ=1)
                      ↑
              épouse naturellement
              la forme du spike
```

#### Avantages

- Longueur quasi-uniforme entre canaux → même ΔP → pas de déséquilibre de débit
- Si le flux thermique est non-uniforme (plus chaud près de la gorge) :
  terme source `∇²φ = -q(x)` pour concentrer les canaux où c'est chaud
- ~50 lignes Julia : `SparseArrays` + `KLU`, conditions Dirichlet/Neumann

### Variante simplifiée : spirale multi-départ

Pour une géométrie parfaitement axisymétrique :

```
Diviser 360° en n_ch secteurs angulaires
Chaque canal = spirale d'Archimède dans son secteur :
    r(θ) = r_out - (r_out - r_in) · θ / θ_max
```

Bon point de départ pour valider le CEM, moins robuste pour les géométries irrégulières.

---

## 5. Pipeline complet refroidissement

```
Inputs
  Q, T_fluid, fluide, SDF_spike_layer, zone_entrée, zone_sortie
        │
        ▼
  CEM physique
  ┌─────────────────────────────────┐
  │  d_canal, n_ch, ΔP, h, L_total │
  └─────────────────────────────────┘
        │
        ▼
  Carte harmonique sur la surface SDF
  ┌─────────────────────────────────┐
  │  φ(x) via solveur de Laplace   │
  │  sur le graphe de voxels       │
  └─────────────────────────────────┘
        │
        ▼
  Extraction de n_ch lignes de flux
  ┌─────────────────────────────────┐
  │  intégration RK4 de ∇φ         │
  │  → polylignes 3D               │
  └─────────────────────────────────┘
        │
        ▼
  SDF des canaux (sdf_sweep + profile_circle(d/2))
  → sdf_subtract dans le spike
  → STL final
```

---

## 6. Généralisation à tout volume 3D

L'algorithme de path planning doit fonctionner pour n'importe quel volume, sans supposer de symétrie, de topologie simple, ni de géométrie particulière.

### Interface générique

```julia
function coverage_paths(
    volume_sdf,    # SDF du volume à parcourir (négatif = intérieur)
    entry_sdf,     # SDF de la zone d'entrée  (φ = 0)
    exit_sdf,      # SDF de la zone de sortie (φ = 1)
    n_channels,    # nombre de chemins (vient du CEM)
    channel_radius # rayon des canaux  (vient du CEM)
) :: Vector{Polyligne3D}
```

Les trois SDFs suffisent à tout décrire. Rien d'autre ne change dans l'algorithme :

| Cas d'usage | `volume_sdf` | `entry_sdf` | `exit_sdf` |
|---|---|---|---|
| Aérospike | couche du spike | bord externe | centre |
| Échangeur à plaques | volume de la plaque | face gauche | face droite |
| Frein à disque | disque creux | périmètre ext. | alésage central |
| Refroidissement de paroi | paroi creuse | une face | face opposée |

### Problème de topologie : volumes multiplement connexes

Le Laplacien seul crée des zones mortes (`∇φ ≈ 0`) sur les domaines avec trous, tunnels ou poignées.

```
Volume avec tunnel :

  Entrée → [  ████  ] → Sortie
               ↑
           trou traversant
           → ∇φ = 0 autour du trou
           → les chemins contournent mais ne couvrent pas
```

### Architecture en 3 passes

```
Passe 1 — Analyse topologique
  Graphe de voxels du volume (masque SDF < 0)
  → Solveur de Laplace initial (Ax = b sparse)
  → Détection des points critiques de φ (∇φ ≈ 0 loin des bords)
  → Graphe de Reeb : squelette 1D du volume
  → Détection des cycles (homologie H₁) : tunnels, poignées ?

Passe 2 — Champ harmonique corrigé
  Si domaine simplement connexe : φ du Laplacien suffit
  Si tunnels détectés : ajout de "coupes" (1-form cohomology)
  → φ corrigé, sans zones mortes, gradient non nul partout

Passe 3 — Extraction des chemins
  n_channels points équidistants sur entry_sdf ∩ volume
  → intégration RK4 de ∇φ depuis chaque point
  → n_channels polylignes continues entry → exit
```

### Ce que la généralisation gère automatiquement

| Cas géométrique | Comportement |
|---|---|
| Axisymétrique (aérospike) | Spirales naturelles, sans le spécifier |
| Forme convexe quelconque | Chemins qui épousent la forme |
| Concavités, recoins | Laplacien les remplit naturellement |
| Volume avec tunnel | Détecté en passe 1, coupure ajoutée |
| Plusieurs zones d'entrée | Plusieurs conditions Dirichlet φ=0 |
| Flux thermique non uniforme | Terme source `∇²φ = -q(x)` pondère les chemins |
| Surface 2D ou volume 3D | Même algorithme, masque différent |

### Fondements mathématiques

- **Laplacien discret** sur graphe de voxels (matrice sparse `L`)
- **Théorie de Morse** : points critiques de φ → décomposition topologique
- **Graphe de Reeb** de φ : quotient des lignes de niveau, encode la topologie en 1D
- **Cohomologie de de Rham discrète** : détecte et corrige les cycles

---

## 7. CEM chambre de combustion et nozzle

### Ce qu'on peut dériver des propriétés des gaz seules

À partir des produits de combustion (T_c, γ, M, composition), la thermodynamique donne des grandeurs **adimensionnelles** qui fixent les ratios géométriques indépendamment de la taille :

```
c*    = √(R·T_c/γ) · ((γ+1)/2)^((γ+1)/(2γ-2))        # Vitesse caractéristique
v_e   = √(2γ/(γ-1) · R·T_c · [1-(P_e/P_c)^((γ-1)/γ)]) # Vitesse d'éjection
Isp   = v_e / g₀                                        # Impulsion spécifique
ε_opt = f(γ, P_c/P_a)                                   # Rapport d'expansion optimal
```

### Entrées supplémentaires indispensables

| Entrée | Pourquoi indispensable |
|---|---|
| **Poussée F** (ou débit massique ṁ) | Fixe l'échelle absolue — sans ça tout reste adimensionnel |
| **Pression chambre P_c** | Choix de design fondamental — détermine densité des gaz, taille de gorge, rapport de détente optimal |
| **Pression ambiante P_a** | Nécessaire pour optimiser le rapport d'expansion ε = A_e/A_t |
| **Rapport O/F** | Influence T_c et γ (souvent déjà dans les propriétés des propergols) |

`P_c` est le levier central : plus P_c est élevé, plus la gorge est petite pour une poussée donnée, plus la chambre est compacte — mais plus les contraintes structurelles et thermiques sont sévères.

### Ce qui est calculé vs choisi

| Grandeur | Statut |
|---|---|
| Ratios géométriques (ε, ε_c) | **Calculés** depuis γ, P_c/P_a |
| Contour du nozzle | **Calculé** par MOC/Rao |
| Volume de chambre | **Calculé** via L* |
| Taille absolue | **Choix** — fixé par F ou ṁ |
| Pression chambre P_c | **Choix** — trade-off performance/structure |
| Forme de la chambre | **Partiellement libre** — sphère optimal thermique, cylindre optimal fabrication |
| Longueur du nozzle | **Choix** — trade-off performance/masse |

### Algorithme 1 — Analyse d'équilibre chimique (CEA)

Si on part des propergols bruts (formules chimiques, enthalpies) plutôt que directement des gaz :

```
Propergols (formules chimiques, enthalpies, O/F)
    → minimisation de l'énergie libre de Gibbs
    → T_c, γ, M, composition des gaz en équilibre
```

Solveur Newton-Raphson sur ~100 espèces chimiques. C'est la logique de NASA CEA / RPA.

### Algorithme 2 — Dimensionnement par L* (Characteristic Length)

Le volume de chambre est dicté par le **temps de résidence** nécessaire à la combustion complète :

```
L* = V_c / A_t    [m]   ← empirique selon les propergols

LOX/LH2  :  L* ≈ 0.56–0.71 m
LOX/RP-1 :  L* ≈ 1.02–1.27 m
N2O4/MMH :  L* ≈ 0.76–1.52 m
```

Donne directement V_c une fois A_t connu.

Sizing de gorge :
```
A_t = ṁ · c* / P_c
R_t = √(A_t / π)
```

### Algorithme 3 — Méthode des Caractéristiques (MOC)

**Algorithme central** pour le contour du nozzle. Résout les équations d'Euler supersoniques par intégration le long des caractéristiques (lignes de Mach) :

```
Équations hyperboliques dans le domaine supersonique :
  C+ : dv/du = -tan(θ-μ)
  C- : dv/du = -tan(θ+μ)
  où μ = arcsin(1/M) : angle de Mach

Résolution :
  Réseau de caractéristiques C+ et C-
  Propagation depuis la gorge (point sonique)
  Chaque nœud = intersection de deux caractéristiques
```

Produit le **contour exact** qui donne un écoulement parfaitement uniforme et parallèle en sortie — poussée maximale pour une longueur donnée.

Pour l'**aérospike** : variante du MOC où le flux se détend le long du spike, la frontière externe est libre — on optimise le contour du spike plutôt que celui d'une cloche.

### Algorithme 4 — Contour optimal de Rao

Calcul variationnel (Rao, 1958) : **maximiser la poussée pour une longueur de nozzle fixée**.
C'est le "bell nozzle" qu'on retrouve sur tous les moteurs modernes.

```
Entrées : γ, ε (rapport d'expansion), longueur relative L/R_t
Sortie  : contour de paroi R(x) de la gorge à la sortie
```

### Algorithme 5 — Optimisation multi-objectif

Pour aller au-delà des formules analytiques, les objectifs sont en tension :

```
Objectifs :
  + Maximiser Isp
  - Minimiser le flux thermique aux parois
  - Minimiser la masse de la chambre
  - Minimiser la longueur totale

Méthodes :
  NSGA-II / NSGA-III (algorithmes évolutionnaires Pareto)
  Adjoint CFD (gradient de forme — le plus précis)
  Kriging / surrogate models alimentés par MOC ou CFD RANS
```

### Pipeline complet chambre + nozzle

```
Propergols (formules, O/F)
        │
        ▼
  CEA — minimisation de Gibbs
  → T_c, γ, M, c*
        │
        ├── + P_c, F  (choix de design)
        │         │
        │         ▼
        │   Sizing de gorge
        │   A_t = ṁ·c* / P_c
        │   R_t = √(A_t/π)
        │         │
        │         ├─── Volume chambre
        │         │    V_c = L* · A_t
        │         │    Forme : cylindre + dôme hémisphérique
        │         │
        │         └─── Contour nozzle
        │              MOC → contour Rao (bell)
        │              ou contour spike (aérospike)
        │
        └── → SDF via sdf_sweep + sdf_subtract → STL
```

---

## 8. Connexion avec le code existant

| Étape | Outil existant dans le projet |
|---|---|
| Définition des volumes | SDF dans `ga_sdf.jl` |
| Extraction du masque de voxels | `voxelizer.jl` — `grid .< 0` |
| Canaux → géométrie SDF | `sdf_sweep` + `profile_circle` dans `ga_sdf.jl` |
| Assemblage final | `sdf_subtract` dans `ga_sdf.jl` |
| Contour du spike | `sdf_revolution` dans `ga_sdf.jl` |
| **Graphe de voxels 6-connexe** | **À implémenter** |
| **Solveur de Laplace sparse** | **À implémenter** — `SparseArrays` + `KLU` |
| **Analyse topologique (Reeb)** | **À implémenter** |
| **Intégration RK4 de ∇φ** | **À implémenter** — ~30 lignes Julia |
| **CEA / équilibre chimique** | **À implémenter** ou wrapper NASA CEA |
| **Solveur MOC** | **À implémenter** |

---

## 9. À implémenter (prochaine session)

### CEM refroidissement
1. `cem_cooling` : calcul de `d`, `n_ch`, `ΔP` depuis `Q`, `T_fluid`, fluide

### Path planning générique
2. Construction du graphe de voxels 6-connexe depuis un masque SDF
3. Solveur de Laplace sparse avec conditions Dirichlet/Neumann
4. Détection des points critiques de φ + graphe de Reeb
5. Correction du champ harmonique pour domaines multiplement connexes
6. Intégrateur RK4 de ∇φ → extraction des `n_ch` polylignes
7. Assemblage SDF : `sdf_sweep` + `sdf_subtract`

### CEM chambre de combustion
8. `cem_combustion` : CEA simplifié (ou wrapper) → T_c, γ, M, c*
9. `cem_chamber` : sizing gorge + volume chambre via L*
10. `cem_nozzle_contour` : solveur MOC → contour Rao ou contour spike
11. Optimisation multi-objectif (NSGA-II) sur P_c et longueur nozzle
