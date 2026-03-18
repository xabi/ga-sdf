# Routage du manifold de fluide (ManifoldProblem)

*Document de conception — 2026-03-18*

---

## Contexte

Le `ManifoldProblem` connecte un point source (trunk) aux N ports d'entrée des canaux de refroidissement. L'implémentation actuelle génère une **étoile simple** : une capsule SDF droite du trunk vers chaque port. C'est fonctionnel mais sous-optimal.

Ce document explore les approches pour générer un réseau de tuyaux plus réaliste.

---

## Problème à résoudre

Étant donné :
- Un point source `trunk_pos` (connexion au circuit fluidique externe)
- N points `sinks` (ports d'entrée des canaux, issus de `CoolingSolution._ports_entry`)
- Un débit total `Q` à distribuer uniformément
- Une perte de charge maximale `dp_max_Pa`
- Une contrainte géométrique : les tuyaux ne doivent pas traverser la pièce solide

Trouver : un réseau de tuyaux de **longueur totale minimale** (→ masse minimale, pertes de charge minimales) reliant trunk à tous les sinks.

---

## Topologies envisageables

### 1. Étoile (implémentation actuelle)
- Trunk connecté directement à chaque sink
- **Avantage :** trivial à implémenter
- **Inconvénient :** longueur totale = Σ dist(trunk, sinkᵢ) — souvent bien supérieure à l'optimal

### 2. MST (Minimum Spanning Tree)
- Arbre couvrant minimal sur les N+1 points (trunk + sinks)
- Algorithme de Prim ou Kruskal — O(N² log N)
- **Avantage :** simple, donne une bonne approximation de Steiner (~15% de l'optimal)
- **Inconvénient :** ne réduit pas les angles aux jonctions, peut donner des angles aigus

### 3. Arbre de Steiner
- Réseau de longueur totale minimale avec points de jonction libres (points de Steiner)
- Aux jonctions, les angles sont toujours 120° (condition d'équilibre des forces)
- **Avantage :** optimal en longueur
- **Inconvénient :** NP-difficile pour N grand ; algorithme de Melzak exact pour N≤6 ; heuristiques pour N>6
- Pour N ≤ 20 (cas typique), une descente de gradient sur les positions des jonctions converge bien

### 4. Collecteur annulaire
- Pour les géométries axisymétriques (cylindre, cône, chambre) : un anneau circulaire à la base alimente tous les canaux en parallèle
- Connexion trunk → anneau (1 tuyau), anneau → N ports (N tuyaux courts radiaux)
- **Avantage :** distribution naturellement uniforme, longueur totale réduite, symétrie
- **Inconvénient :** spécifique aux géométries de révolution

### 5. Arbre hiérarchique (binaire / k-aire)
- Division successive : trunk → 2 branches → 4 sous-branches → ... → N ports
- Inspiré des réseaux vasculaires biologiques (loi de Murray)
- **Avantage :** pertes de charge uniformes par construction si les longueurs sont équilibrées
- **Inconvénient :** N doit être une puissance de 2 (ou k) pour une répartition exacte

---

## Contrainte géométrique

Les tuyaux doivent rester à l'extérieur (ou dans la paroi) de la pièce solide. Deux approches :

### A. Post-filtrage
Générer l'arbre géométriquement, puis vérifier que chaque segment ne pénètre pas `solid_sdf`. Rejeter / ré-router les segments invalides.

### B. Routage guidé par SDF
Utiliser le champ SDF comme potentiel de répulsion lors de l'optimisation des positions de jonction. Un point de jonction p est pénalisé si `solid_sdf(p) < margin`.

### C. Champ harmonique (même approche que CoolingProblem)
Résoudre ∇²φ = 0 entre trunk et sinks dans le domaine extérieur à la pièce, puis suivre ∇φ pour tracer les tuyaux. Naturellement évite les obstacles.

---

## Dimensionnement hydraulique

Pour un réseau ramifié, la perte de charge se cumule le long du chemin le plus long (chemin critique). Hagen-Poiseuille sur chaque segment :

```
Δp_segment = 8μLQ / (π r⁴)
```

La loi de Murray donne le rayon optimal aux bifurcations :
```
r_parent³ = r_branche1³ + r_branche2³
```
Ce qui garantit une vitesse de cisaillement uniforme et minimise la puissance de pompage.

---

## Interface de chaining entre problems

Pour pouvoir chaîner `CoolingProblem → ManifoldProblem` (et plus tard `SpikeProblem → CoolingProblem`), chaque `CEMSolution` doit exposer des points de connexion discrets :

```julia
port_positions(sol::CEMSolution) → Vector{Vec3}   # points d'entrée (inlet)
port_exits(sol::CEMSolution)     → Vector{Vec3}   # points de sortie (outlet)
```

État actuel :
- `CoolingSolution` — ✅ `_ports_entry` et `_ports_exit` calculés à la fin de `solve`
- `SpikeSolution` — ✗ expose seulement `_entry_sdf` / `_exit_sdf` (zones continues, pas de points)
- `ManifoldSolution` — à définir (le trunk + les extrémités des branches)

Pour `SpikeSolution`, les ports discrets seront échantillonnés depuis la zone `_entry_sdf` lors de la construction du `CoolingProblem` aval (même logique que `_sample_entry_points` dans `harmonic_paths.jl`).

---

## Topologie comme paramètre explicite

`ManifoldProblem` reçoit un kwarg `topology::Symbol` :

```julia
ManifoldProblem(:distribute, Q, trunk_pos, cooling_sol;
    topology = :mst,       # :star | :mst | :steiner | :annular | :auto
    dp_max_Pa = 50_000)
```

- `:star` — implémentation actuelle (étoile directe)
- `:mst` — arbre couvrant minimal (Prim/Kruskal)
- `:steiner` — MST + optimisation des jonctions par descente de gradient
- `:annular` — collecteur annulaire (pour géométries axisymétriques)
- `:auto` — déduit de la solution amont (axisymétrique → `:annular`, sinon `:steiner`)

---

## Proposition d'implémentation

### Étape 1 — Topologie en paramètre + MST
```julia
function manifold_mst(trunk::Vec3, sinks::Vector{Vec3}) → Vector{Tuple{Vec3,Vec3}}
```
Retourne la liste des segments (from, to) de l'arbre couvrant minimal.

### Étape 2 — Optimisation Steiner locale
```julia
function steiner_optimize(segments; solid_sdf=nothing, iters=200) → Vector{Tuple{Vec3,Vec3}}
```
Déplace les jonctions par descente de gradient pour minimiser la longueur totale, avec pénalité SDF.

### Étape 3 — Collecteur annulaire (pour géométries axisymétriques)
```julia
function annular_manifold(trunk::Vec3, sinks::Vector{Vec3}, R_ring::Float32) → Vector{Tuple{Vec3,Vec3}}
```

### Étape 4 — Dimensionnement par loi de Murray
```julia
function size_manifold_murray(segments, Q_total, dp_max; fluid=WATER_60C) → Dict{Tuple,Float32}
```
Retourne le rayon de chaque segment.

---

## Lien avec le reste du framework

- `ManifoldProblem` ajoute `topology::Symbol`
- `ManifoldSolution.branches` passerait de `Vector{Tuple{Vec3,Vec3}}` (segments directs) à un vrai graphe arborescent avec rayons par segment (loi de Murray)
- La SDF du manifold reste construite comme union de `sdf_pipe` sur chaque segment
- Le rendu voxel utilise `voxelize(manifold_sdf, ...)`
