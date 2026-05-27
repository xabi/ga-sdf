# PicoGK — analyse et pistes d'inspiration

Analyse du projet [LEAP71/PicoGK](https://github.com/leap71/PicoGK) (moteur géométrique C# sous-jacent à LEAP71_ShapeKernel) — recensement de ce qui pourrait enrichir `ga-sdf`. Document de référence, pas un plan d'action immédiat.

## Ce qu'est PicoGK

Kernel géométrique C# compact (cœur natif C++) ciblant l'ingénierie computationnelle : moteurs, échangeurs, structures bio-inspirées. C'est l'étage en-dessous de `LEAP71_ShapeKernel` (dont on a déjà tiré beaucoup — voir `MEMORY.md`).

## Architecture

- **Stockage central** : OpenVDB en bande étroite (sparse) — [`Base/Voxels.cs`](https://github.com/leap71/PicoGK/blob/main/Base/Voxels.cs). Ne stocke que `|sdf| < k·Δ` autour de la surface.
- **Cœur natif C++** : binaires précompilés sous `native/osx-arm64`, `native/win-x64`. C# = couche mince autour de OpenVDB + Embree/marching cubes.
- **4 conteneurs principaux** (`Base/`) :
  - `Voxels` (SDF VDB)
  - `ScalarField` (champ scalaire sparse VDB)
  - `VectorField` (champ vectoriel 3D sparse VDB)
  - `Mesh` (tri soup)
  - Plus `Lattice`, `PolyLine`.
- **Fonctions implicites** = entrée de premier rang via `RenderImplicit(IImplicit)` mais pas la repr. runtime — tout est discrétisé en `Voxels`.

## Features principales

- **Booléens** : `BoolAdd`, `BoolSubtract`, `BoolIntersect` (`+ - &`)
- **Offsets & shells** : `Offset`, `DoubleOffset`, `TripleOffset` (smoothing morphologique), `Fillet`, `Shell`
- **Ingestion** : `RenderMesh`, `RenderImplicit`, `IntersectImplicit`, `RenderLattice`
- **Extraction mesh** : `mshAsMesh()` (marching cubes VDB)
- **Requêtes surface** : `bClosestPointOnSurface`, `vecSurfaceNormal`, `bRayCastToSurface`, `CalculateProperties`
- **Lattice** : `Lattice.AddSphere`, `AddBeam(p0,p1,r0,r1, hemiCaps)` → rendu en voxels
- **Field utilities** (`Utils/FieldUtils.cs`) : gradient field depuis voxels, math champs scalaire/vectoriel
- **Viewer GPU temps réel** (`Viewer/`) : `ViewerGpuTex`, `ViewerCamera`, `ViewerAnimation`, `ViewerTimelapse`, `Viewer_Gui`
- **I/O** : `MeshIo`, `VoxelsIo`, `OpenVdbFile` natif `.vdb`, `Vdb2CLI` standalone
- **Couche 2D** (`Shapes/2D/`) : `Contours`, `Paths`, `ContourSampler`, `IPath3d/IContour3d` paramétrés `t∈[0,1]`
- **3D shape interfaces** (`Shapes/3D/`) : `Frame3d`, `OrientedPath`

## Ce qu'on a déjà côté ga-sdf

Inspiration ShapeKernel déjà absorbée (cf `MEMORY.md`) :
- TPMS (Gyroid/Schwartz P/D/Lidinoid)
- LineModulation, `sdf_capsule_mod`, `sdf_pipe`
- LocalFrame / Frames avec parallel transport GA, `sdf_sweep`
- `sdf_revolve` (axe Z + axe arbitraire), `sdf_lens`, `sdf_pipe_segment`, `sdf_superellipsoid`
- `profile_polygon`, `profile_superformula`
- Motors/PGA, SLERP, B-spline
- `helix_wall_motors`, `paint_helix_walls!`
- IK FABRIK (`ik_trunk.jl`)
- **Narrow-band en évaluation** (double pass coarse/fine, ~10-20% des voxels évalués) — mais stockage reste dense

## Pistes d'inspiration (par valeur)

### Tier 1 — gros gain, scope cernable

**1. Voxelizer narrow-band sparse storage**
- Aujourd'hui : grille dense (`Array{Float32,3}` complet). 308M voxels = 1.2 GB sur le junction final à 0.3mm. Bottleneck.
- VDB : chunks 16³ stockés uniquement près de la surface. Pour `ga-sdf` : structure bloc-creuse + Dict de chunks actifs.
- Impact : résolution 0.15-0.2mm devient accessible sur le junction complet sans changer de machine.
- Référence : [`Base/Voxels.cs`](https://github.com/leap71/PicoGK/blob/main/Base/Voxels.cs)
- **Plan d'implémentation détaillé** : voir le fichier de plan associé.

**2. `Lattice` primitif de premier rang**
- Aujourd'hui : `InfillProblem` remplit avec gyroïde. Pas de lattice octet/BCC/FCC.
- PicoGK : `Lattice.AddSphere`, `Lattice.AddBeam(p0,p1,r0,r1)` → type natif puis `RenderLattice → Voxels`.
- Adaptation Julia : `struct Lattice` (vecteurs sphères + beams) + `rasterize_to_sdf!(lattice, grid)`. Beams = capsules à rayons variables (on a `sdf_capsule_mod`).
- Cas d'usage : infill structural spike base/cowl, supports thermomécaniques, treillis bio-inspirés.
- Référence : [`Base/Lattice.cs`](https://github.com/leap71/PicoGK/blob/main/Base/Lattice.cs)

**3. Ops voxel-domain : `Shell`, `Fillet`, `Offset`, `DoubleOffset`/`TripleOffset`**
- Aujourd'hui : fillets via `smooth_union(k)` analytique — sensible aux jonctions multi-pièces.
- PicoGK : opérateurs morphologiques sur grille voxel.
- Adaptation : passes locales après voxelization.
  - `Shell(t)` = `Offset(t/2) - Offset(-t/2)`
  - `Fillet(r)` = `Offset(-r) ; Offset(+r)`
  - `DoubleOffset` = lisser sans rétrécir
- Référence : `Voxels.Offset`, `Voxels.Shell`, `Voxels.Fillet` dans `Base/Voxels.cs`

### Tier 2 — utile mais demande plus de design

**4. `ScalarField` + `VectorField` jumeaux du SDF**
- Grilles VDB scalaires/vectorielles côtoyant la SDF. Champ température, vitesse coolant, gradient.
- `CEMSolution` porte alors des données physiques en plus de la géométrie : `T_wall(p)`, `v(p)`.
- Permet un vrai pipeline thermique au lieu de `ThermalSolution` rudimentaire actuel.
- Références : [`Base/ScalarField.cs`](https://github.com/leap71/PicoGK/blob/main/Base/ScalarField.cs), [`Utils/FieldUtils.cs`](https://github.com/leap71/PicoGK/blob/main/Utils/FieldUtils.cs)

**5. Requêtes voxel : closest_point, surface_normal, ray_cast**
- Aujourd'hui : `harmonic_paths.jl` ré-évalue les SDF analytiques à chaque pas RK4. Coût élevé.
- PicoGK : ces requêtes sur le grid directement → lecture trilinéaire + gradient central, pas de ré-éval.
- Bénéfice : speedup du snapping de paths cooling/wiring. Réutilisable pour ray-casting (visu, BREP, etc.).
- Référence : `Voxels.cs`

**6. Interfaces `IPath3d` / `IContour3d` paramétrés `t∈[0,1]`**
- Aujourd'hui : `Frames` (polyline+motors) est notre seul "path 3D" formel. `harmonic_paths` retourne `Vector{Vec3}`. Pas de protocole commun.
- PicoGK : `IPath3d` avec `pt_at_t(t)`, `pt_normal_at_t(t)` — sweepers/manifolds génériques.
- Adaptation : `AbstractPath3D` protocol avec `pt_at(p, t)` et `frame_at(p, t)`. `sdf_sweep`, `paint_helix_walls!`, `manifold_routing` partagent une API.
- Référence : [`Shapes/3D/BaseInterfaces.cs`](https://github.com/leap71/PicoGK/blob/main/Shapes/3D/BaseInterfaces.cs)

### Tier 3 — nice-to-have

**7. I/O `.vdb` natif** — interop Houdini/Blender/CFD. Demande binding OpenVDB Julia (lourd) ou export texte VDB.

**8. Viewer GPU temps réel** — Makie.jl peut faire ça, callback depuis `solve(...)` pour visualiser convergence NLP/topopt. Bonus produit.

## Notes

- TPMS/gyroid n'est **pas** dans PicoGK core, ça vit dans LEAP71_ShapeKernel un cran au-dessus. Notre couverture TPMS déjà solide.
- Le viewer et le `.vdb` I/O nécessitent du C++ natif côté PicoGK — Julia n'aura pas la même intégration directe sans wrappers.
- Fichiers à lire plus en détail si on creuse : [`Base/Voxels.cs`](https://github.com/leap71/PicoGK/blob/main/Base/Voxels.cs), [`Base/Lattice.cs`](https://github.com/leap71/PicoGK/blob/main/Base/Lattice.cs), [`Utils/FieldUtils.cs`](https://github.com/leap71/PicoGK/blob/main/Utils/FieldUtils.cs), [`Viewer/Viewer.cs`](https://github.com/leap71/PicoGK/blob/main/Viewer/Viewer.cs).

## Recommandation prioritaire

**Tier 1 #1 (narrow-band sparse storage)** d'abord — c'est le bottleneck qui nous force à rester à 0.3-0.5mm sur le junction. Une fois descendu à 0.15-0.2mm le rendu CEM devient utilisable en design réel.

Suivi naturel : Tier 1 #3 (Shell/Fillet voxel-domain) parce qu'il bénéficie directement du narrow-band (passes morphologiques peu coûteuses quand seule la bande est touchée).
