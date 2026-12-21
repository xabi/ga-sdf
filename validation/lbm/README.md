# Écoulement dans un tube et une cellule gyroïde

Pour l’échangeur de 5 kW, voir [le bilan des essais hydrauliques et thermiques](../../docs/validation_hx.md).
Le script `hx5kw.jl` étudie les débits de fonctionnement sur un gyroïde de 8 mm.
Les essais décrits ci-dessous concernent le gyroïde de 20 mm et des débits plus faibles.

L’[étude de frottement](friction.md) utilise ce solveur pour ajuster un facteur de Darcy et le tester sur deux gyroïdes exclus de l’ajustement.

Depuis la racine du dépôt, lancer `julia -t auto --project=. validation/lbm/benchmark.jl`. Le script utilise le CPU et les dépendances existantes de GaSdf. Il vérifie d’abord le solveur sur un tube. Il lance le gyroïde si les deux erreurs du tube le plus fin sont inférieures à 5 % et si tous les calculs du tube ont convergé.

Dans `output/lbm/`, ouvrir `flow.svg` pour voir le profil radial et une coupe du gyroïde. Les fichiers `tube.csv`, `profile.csv` et `gyroid.csv` conservent les valeurs numériques en SI, avec les erreurs relatives en fractions. Dans ParaView, ouvrir `gyroid.vti` et filtrer sur `fluid = 1` pour isoler les points simulés. Le champ `velocity_m_s` contient les trois composantes de vitesse sur la grille la plus fine. Les positions correspondent aux centres des voxels, en mètres.

## Vérification de Poiseuille

Le tube de 10 mm de diamètre contient de l’eau à 20 °C. Un gradient de pression de 0,04 Pa/m entraîne l’eau suivant +z. L’écoulement pleinement développé est invariant par translation axiale. On utilise donc une seule couche périodique suivant z, avec une bordure solide en x et y. Les tests vérifient également deux couches.

Avec le rayon nominal R, la viscosité dynamique μ et la valeur positive G du gradient moteur, la [solution de Hagen–Poiseuille](https://www.simscale.com/docs/validation-cases/hagen-poiseuille-flow/) donne `u_z(r) = G (R² − r²) / (4 μ)` et `Q = π G R⁴ / (8 μ)`. Le débit de référence vaut 9,79788 × 10⁻⁹ m³/s. Le profil est évalué à chaque centre de voxel fluide, en conservant le rayon nominal. L’erreur de profil est la norme L² des écarts divisée par celle du profil analytique.

| Voxels sur le diamètre | Erreur signée sur le débit | Erreur de profil |
|---:|---:|---:|
| 16 | +5,083 % | 4,527 % |
| 24 | −3,587 % | 3,545 % |
| 32 | +0,790 % | 1,022 % |
| 48 | −1,500 % | 1,533 % |
| 64 | −0,082 % | 0,469 % |

La discrétisation en escalier de la paroi circulaire change avec la résolution. L’erreur décroît globalement, avec une remontée à 48 voxels. La grille de 16 voxels dépasse le seuil de 5 % sur le débit.

## Résistance du gyroïde

La géométrie réutilise le champ du dimensionneur, avec une période de 20 mm et une épaisseur nominale de 0,5 mm. Seul le circuit froid est ouvert. L’autre labyrinthe et la paroi sont exclus du fluide, y compris quand le pas de grille dépasse l’épaisseur nominale. Les trois axes sont périodiques. Cette expérience numérique ne comprend ni raccords, ni enveloppe, ni transfert de chaleur.

On impose G = 0,02 Pa/m, soit Δp = 0,0004 Pa par période. Le solveur calcule la vitesse moyenne axiale sur les sites fluides. Multipliée par la fraction de volume fluide et la section frontale de 20 × 20 mm, elle donne le débit volumique Q. La résistance indiquée est Δp/Q pour cette cellule à ce point de fonctionnement.

| Grille | Q (mL/min) | Résistance (Pa·s/m³) |
|---:|---:|---:|
| 16³ | 0,3475 | 69 068 |
| 24³ | 0,3491 | 68 745 |
| 32³ | 0,3501 | 68 552 |
| 48³ | 0,3493 | 68 706 |
| 64³ | 0,3518 | 68 223 |
| 80³ | 0,3538 | 67 838 |

Entre 64³ et 80³, la résistance diminue de 0,56 %. Cette variation mesure la sensibilité aux deux maillages. Elle ne borne pas l’erreur physique. Sur la dernière grille, la vitesse moyenne axiale du fluide vaut 31,48 µm/s. En reprenant le diamètre hydraulique de 12,13 mm du [cas Dutkowski](../dutkowski_2025/README.md), on obtient Re ≈ 0,38. Une extrapolation aux débits expérimentaux serait prématurée.

## Méthode et contrôles

Par défaut, le solveur `lbm_flow` utilise 19 vitesses en 3D (D3Q19), une collision BGK de temps de relaxation τ = 1 et une réflexion à mi-lien aux parois. Le [forçage de Guo, Zheng et Shi](https://doi.org/10.1103/PhysRevE.65.046308) représente le gradient par une force volumique uniforme. La vitesse macroscopique inclut la correction d’un demi-pas. Pour un pas spatial Δx, une viscosité cinématique ν et une masse volumique ρ, on utilise `Δt = Δx² / (6 ν)` et une force en unités réseau `G Δt² / (ρ Δx)`.

Le masque doit contenir un unique domaine fluide connecté par les liens D3Q19, avec un trajet périodique suivant z. Le solveur vérifie cette condition avant d’itérer. À partir du repos, il contrôle tous les 50 pas la variation relative L² du champ vectoriel complet. Deux intervalles successifs sous 10⁻⁶ sont requis. Une simulation arrêtée avant convergence renvoie `converged = false` et une résistance manquante. Les contrôles interrompent le calcul pour un nombre de Mach réseau ≥ 0,1 ou une variation locale de densité ≥ 5 %. Le script rejette une dérive de masse relative ≥ 10⁻⁹.

Pour examiner un seul résultat depuis Julia, utiliser par exemple

```julia
include("validation/lbm/benchmark.jl")
r = LBMValidation.gyroid(32)
@assert r.converged
@show r.flow_m3_s r.resistance_Pa_s_m3 r.mach r.mass_error
```

## Essais à débit imposé de Re 35,7 à 103,4

Lancer `julia -t auto --project=. validation/lbm/reynolds.jl`. Dans `output/lbm/reynolds/`, les fichiers `tube.csv` et `gyroid.csv` donnent les contrôles par maillage. Le fichier `gyroid.vti` contient le champ au plus fort débit sur la grille 48³.

Les débits froids viennent de [Dutkowski et al., §3](https://www.mdpi.com/1996-1073/18/15/4134). On répartit le débit volumique sur les quatre cellules en parallèle de la section 40 × 40 mm. On multiplie la perte de charge calculée sur une période de 20 mm par dix pour représenter 200 mm d’un cœur entièrement périodique. Les deux calculs excluent les raccords et les zones de transition. Les parois externes et la répartition réelle du débit entre cellules restent inconnues dans cette approximation.

Pour assurer une comparaison à débit identique, la colonne `Re_core` emploie la même géométrie de référence à 128³ pour chaque maillage, avec la vitesse moyenne du circuit et le diamètre hydraulique de 12,13 mm. Les [conventions de l’article](../dutkowski_2025/README.md) donnent d’autres Reynolds. Le CSV fournit aussi la porosité et la vitesse effectivement obtenues sur chaque grille.

| Débit total froid (kg/h) | Re du cœur | Δp 1D (Pa) | Δp 24³ (Pa) | Δp 32³ (Pa) | Δp 48³ (Pa) | Rapport 48³ / 1D |
|---:|---:|---:|---:|---:|---:|---:|
| 7,94 | 35,66 | 0,158 | 0,580 | 0,575 | 0,576 | 3,64 |
| 10,97 | 49,27 | 0,245 | 0,902 | 0,894 | 0,896 | 3,66 |
| 18,87 | 84,74 | 0,529 | 1,877 | 1,869 | 1,881 | 3,55 |
| 23,02 | 103,38 | 0,710 | 2,441 | 2,444 | 2,466 | 3,47 |

Entre 32³ et 48³, la pression change de 0,21 à 0,93 %. Le Mach réseau maximal observé aux contrôles vaut 0,086 et la dérive relative de masse reste sous 4 × 10⁻¹². Sur la grille la plus fine, le pas de 0,417 mm reste proche de l’épaisseur nominale de 0,5 mm. Les calculs donnent un indice de sous-estimation du frottement dans le modèle 1D. Ils ne suffisent pas à déterminer un coefficient universel ni à expliquer les pressions mesurées entre raccords.

### Pas de temps et contrôle du débit

Le paramètre `trt_tau` sélectionne la [collision à deux temps de relaxation](https://www.scd.stfc.ac.uk/Pages/USRMAN.pdf#page=45). Les composantes symétriques et antisymétriques sont relaxées séparément, avec `(τ₊ − 1/2)(τ₋ − 1/2) = 3/16`. La viscosité fixe `Δt = (τ₊ − 1/2) Δx² / (3 ν)`. Pour chaque débit et maillage, on choisit τ₊ pour que la vitesse moyenne de référence en unités réseau soit 0,014. La viscosité physique de l’eau à 20 °C reste inchangée.

Avec `target_flow_m3_s`, un régulateur proportionnel-intégral ajuste la force tous les 2N pas pour N voxels par axe dans cette étude. La consigne est le débit d’une seule cellule. Le régulateur ne reçoit aucune pression expérimentale ou issue du calcul 1D. Les gains numériques sont 0,7 et 0,12 dans la formule incrémentale en unités réseau. La convergence exige deux intervalles consécutifs sous 10⁻⁶ pour la variation du champ de vitesse, l’écart relatif au débit cible et la correction relative de force proposée. La force reste fixe tant que ces trois conditions sont remplies.

Le tube est vérifié à Re ≈ 103,38 en imposant le débit de Poiseuille. Sur 48 voxels de diamètre, l’erreur sur la pression retrouvée vaut +1,63 % et celle sur le profil 1,07 %. Pour contrôler le gyroïde à 23,02 kg/h, on peut réimposer le gradient calculé à 32³ avec le régulateur désactivé et un pas de temps réduit de 20 %. Le débit varie alors d’environ −0,0007 %.

```julia
include("validation/lbm/reynolds.jl")
ref = last(ReynoldsSweep.Dutkowski2025.benchmark().hydraulics)
h, r = ReynoldsSweep.simulate(32, ref)
replay = ReynoldsSweep.LBMValidation.gyroid(32; gradient_Pa_m=r.dp_Pa/0.020,
    trt_tau=0.5 + 0.8*(h.tau-0.5), check_every=64, max_steps=100000)
@assert replay.converged
@show replay.flow_m3_s / r.flow_m3_s - 1
```
