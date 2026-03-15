# Conception des canaux de refroidissement d'un aérospike

Notes de conception — algorithmes et pipeline envisagés.

---

## Contexte

Concevoir le réseau de canaux de refroidissement d'un spike d'aérospike.
Le liquide entre par le bord externe de la couche, circule dans les canaux,
et ressort par la partie centrale du spike.

**Entrées utilisateur :**
- Débit volumique `Q` [m³/s]
- Température du fluide `T_fluid` [K]
- Nature du fluide (viscosité `ν`, conductivité `k`, Prandtl `Pr`)
- Zone d'entrée du liquide (bord externe de la couche)
- Zone de sortie du liquide (partie centrale du spike)
- Couche SDF à refroidir

---

## Étage 1 — CEM : physique → dimensions des canaux

À partir des entrées, le CEM calcule les paramètres géométriques des canaux.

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

## Étage 2 — Path planning : couvrir la surface du spike

### Algorithme principal : Carte harmonique + lignes de flux

L'approche la plus robuste, adaptée à n'importe quelle géométrie de spike.

#### Principe

1. **Définir une fonction scalaire φ sur la couche** :
   - `φ = 0` sur la zone d'entrée (bord externe)
   - `φ = 1` sur la zone de sortie (centre)
   - `φ` satisfait l'**équation de Laplace** `∇²φ = 0` dans le volume de la surface

2. Les **iso-lignes de φ** donnent la distribution circumférentielle uniforme du fluide.

3. Les **lignes de gradient ∇φ** donnent la direction naturelle des canaux
   (du bord vers le centre, en épousant la géométrie réelle).

4. On échantillonne `n_ch` lignes de gradient régulièrement espacées
   sur le bord d'entrée → `n_ch` canaux indépendants.

```
Entrée (φ=0) ──→ intégration de ∇φ ──→ Sortie (φ=1)
                      ↑
              épouse naturellement
              la forme du spike
```

#### Pourquoi la carte harmonique ?

- S'adapte **automatiquement** à n'importe quelle forme (axisymétrique ou non)
- Les canaux résultants ont une **longueur quasi-uniforme** → même ΔP dans
  tous les canaux → pas de déséquilibre de débit
- Si le flux thermique est non-uniforme (plus chaud près de la gorge),
  on peut déformer φ avec un terme source : `∇²φ = -f(x)` pour concentrer
  les canaux là où la charge thermique est la plus élevée

#### Implémentation sur grille de voxels

Le solveur de Laplace sur grille est ~50 lignes Julia :
- Itération de Gauss-Seidel ou résolution sparse (`KLU`, `SparseArrays`)
- Conditions aux limites : Dirichlet sur entrée/sortie, Neumann (∂φ/∂n=0) sur les parois
- Masque : seulement les voxels de la couche SDF (`|SDF| < δ`)

### Variante simplifiée : spirale multi-départ

Pour une géométrie **parfaitement axisymétrique** :

```
Diviser 360° en n_ch secteurs angulaires
Chaque canal = spirale d'Archimède dans son secteur :
    r(θ) = r_out - (r_out - r_in) · θ / θ_max
```

- Plus simple à paramétrer
- Moins robuste si la géométrie n'est pas parfaitement symétrique
- Bon point de départ pour valider le CEM

---

## Pipeline complet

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
  │  intégration de ∇φ             │
  │  → polylignes 3D               │
  └─────────────────────────────────┘
        │
        ▼
  SDF des canaux (sdf_sweep + profile_circle(d/2))
  → sdf_subtract dans le spike
  → STL final
```

---

## Connexion avec le code existant

| Étape | Outil existant dans le projet |
|---|---|
| Géométrie du spike | SDF dans `ga_sdf.jl` |
| Extraction de la couche | `\|SDF\| < δ` via `voxelizer.jl` |
| Solveur de Laplace | **À implémenter** sur le graphe de voxels |
| Intégration des lignes de flux | **À implémenter** (RK4 sur ∇φ) |
| Canaux → géométrie SDF | `sdf_sweep` + `profile_circle(d/2)` dans `ga_sdf.jl` |
| Assemblage final | `sdf_subtract` dans `ga_sdf.jl` |

---

## Algorithmes alternatifs (pour référence)

### Pour la couverture de surface

| Algorithme | Principe | Usage idéal |
|---|---|---|
| Spanning Tree Coverage (STC) | Arbre couvrant + parcours Euler | Couverture complète garantie |
| Boustrophedon 3D | Zigzag par couches, orienté selon l'inertie | Géométries allongées |
| Courbe de Hilbert 3D | Courbe fractale espace-remplissant | Grilles régulières, GPU-friendly |
| Wavefront BFS | Propagation depuis source, ordre de visite par distance | Spirale naturelle depuis centre |

### Pour le pathfinding dans un volume SDF

| Algorithme | Principe | Usage idéal |
|---|---|---|
| Fast Marching Method (FMM) | Propagation de front de distance continue | Chemin optimal dans volume SDF |
| A* sur graphe de voxels | Graphe nœuds/arêtes, heuristique SDF | Chemin discret avec obstacles |
| Jump Point Search (JPS) | A* optimisé pour grilles régulières | Grilles denses, performance |
| Medial Axis / Squelettisation | Maxima locaux de `\|∇SDF\|` | Couloirs naturels d'un volume |
| Flow Fields | Champ de gradient vers destination | Multi-agents, GPU-friendly |

---

## À implémenter (prochaine session)

1. **CEM aérospike** : calcul de `d`, `n_ch`, `ΔP` depuis `Q`, `T_fluid`, fluide
2. **Solveur de Laplace** sur grille de voxels filtrée par le SDF de la couche
3. **Intégrateur de lignes de flux** (RK4 sur ∇φ) pour extraire les `n_ch` polylignes
4. **Assemblage SDF** : `sdf_sweep` des polylignes + `sdf_subtract` dans le spike
