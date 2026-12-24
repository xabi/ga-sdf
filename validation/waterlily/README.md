# Hydraulique du gyroïde avec WaterLily

Ce prototype compare les pertes de charge prédites par WaterLily et la
LBM périodique pour le [cœur de 141 cm³](../lbm/unsteady/README.md).
Le projet Julia local utilise GaSdf depuis la racine du dépôt. Le
dimensionnement de production reste inchangé.

## Résultats à 80³ sur Radeon RX 6400

| Circuit | Cellule WaterLily | Cellule LBM | Circuit WaterLily | Circuit LBM | Écart sur le circuit |
|---|---:|---:|---:|---:|---:|
| Chaud | 240,82 Pa | 265,12 Pa | 2 825 Pa | 3 101 Pa | −8,92 % |
| Froid | 243,37 Pa | 244,73 Pa | 2 394 Pa | 2 407 Pa | −0,54 % |

Le [comparatif à 80³](results/comparison_80.csv) reprend 64 traversées après
32 de mise en régime pour chaque circuit. La dérive entre demi-fenêtres vaut
1,75 % côté chaud et 3,19 % côté froid. Les erreurs de débit moyen sont
respectivement de +0,019 % et −0,005 %. Sur le circuit chaud, les moyennes
par blocs de 16 traversées vont de 224 à 253 Pa par cellule. La faible
dérive entre les deux moitiés ne suffit donc pas à borner la variabilité.

Le [chaud](results/hot_80_32_64.csv) a pris 1 286,7 s et le
[froid](results/cold_80_32_64.csv) 1 265,5 s, soit **42 min 32 s** au total
hors initialisation des grilles. Sur `toko`, le compteur système de mémoire
vidéo a atteint 4 072 Mio sur 4 080 Mio disponibles lors d’un échantillonnage
à une seconde. Cette mesure inclut toutes les utilisations de la carte.

Sur les [traversées 2 et 3 du démarrage côté chaud](results/timing_80.csv),
la Radeon a pris 23,25 s contre 51,62 s avec six threads sur le Ryzen 5
5600G, soit **×2,22**. La colonne des pas est cumulative. Après la première
traversée, le pas adaptatif a conduit à 933 pas GPU et 932 pas CPU pour
la même durée physique. Les environnements Julia utilisent WaterLily 1.13.0
avec KernelAbstractions 0.10.9 sur GPU et 0.9.48 sur CPU. Seul le GPU a
effectué les 96 traversées par circuit à 80³.

## Résultats à 64³ sur Radeon RX 6400

| Circuit | Cellule WaterLily | Cellule LBM | Circuit WaterLily | Circuit LBM | Écart sur le circuit |
|---|---:|---:|---:|---:|---:|
| Chaud | 248,10 Pa | 275,83 Pa | 2 908 Pa | 3 223 Pa | −9,80 % |
| Froid | 258,53 Pa | 250,84 Pa | 2 538 Pa | 2 465 Pa | +2,96 % |

Le [comparatif à 64³](results/comparison_64.csv) reprend le même protocole
(32 traversées de mise en régime, 64 de mesure) sur la Radeon RX 6400.
La dérive entre demi-fenêtres vaut 2,36 % côté chaud et 4,87 % côté froid,
avec des erreurs de débit moyen de −0,026 % et −0,012 %. Les moyennes par
blocs de 16 traversées vont de 245,0 à 252,9 Pa par cellule côté chaud et
de 251,3 à 271,7 Pa côté froid (un pic sur le troisième bloc tire la moyenne
et la dérive vers le haut). Le [chaud](results/hot_64_32_64.csv) a pris
676,2 s et le [froid](results/cold_64_32_64.csv) 672,6 s, soit **22 min 29 s**
au total (×1,89 plus rapide qu’à 80³ sur la même carte).

## Résultats à 48³

| Circuit | Cellule WaterLily | Cellule LBM | Circuit WaterLily | Circuit LBM | Écart sur le circuit |
|---|---:|---:|---:|---:|---:|
| Chaud | 281,77 Pa | 303,49 Pa | 3 291 Pa | 3 538 Pa | −6,99 % |
| Froid | 276,14 Pa | 273,14 Pa | 2 705 Pa | 2 677 Pa | +1,07 % |

L’écart est rapporté à la LBM. Le [comparatif](results/comparison.csv)
provient des historiques [chaud](results/hot_48_32_64.csv) et
[froid](results/cold_48_32_64.csv). La dérive entre les deux moitiés de
la mesure vaut respectivement 0,09 % et 1,72 %. L’erreur sur le débit
moyen reste inférieure à 0,004 % pour les deux circuits.

Le calcul des 96 traversées a pris 471 s côté chaud et 465 s côté froid
sur un Ryzen 5 5600G avec six threads Julia, hors initialisation des grilles.
Ces temps incluent une partie de la compilation et les tests ont tourné en
parallèle pendant une partie du calcul. Ce comparatif porte uniquement sur
l’hydraulique.

Entre 48³ (CPU), 64³ (GPU) et 80³ (GPU), les pertes WaterLily sur le circuit
évoluent de 3 291 → 2 908 (−11,6 %) → 2 825 Pa (−2,9 %) côté chaud et de
2 705 → 2 538 (−6,2 %) → 2 394 Pa (−5,7 %) côté froid. L’écart avec la LBM
reste faible côté froid (+1,1 %, +3,0 %, −0,5 %) et persiste autour de
−9 à −10 % côté chaud à 64³ et 80³ sur la même carte. Cette comparaison ne
permet pas de l’attribuer aux seules parois ni de départager les deux modèles
sans mesures.

## Reproduction

Depuis la racine du dépôt, avec Julia 1.13 et six threads pour le calcul 3D,

```sh
julia --project=validation/waterlily -e 'using Pkg; Pkg.instantiate()'
julia --project=validation/waterlily -t 1 validation/waterlily/test/runtests.jl
julia --project=validation/waterlily -t 6 validation/waterlily/benchmark.jl
julia --project=validation/waterlily validation/waterlily/compare.jl
```

Le calcul écrit un historique par circuit dans `output/waterlily/`. Pour
reprendre un seul circuit, passer `hot` ou `cold` à `benchmark.jl`. Le script
`compare.jl` attend les deux historiques complets à la grille sélectionnée
par `HX_GRID` (48 par défaut). Il lit les pertes
de charge de référence dans le [CSV de convergence LBM](../lbm/unsteady/convergence.csv).
Les valeurs de référence interviennent uniquement dans la comparaison.
Pour recalculer le comparatif à partir des historiques fournis, exécuter

```sh
julia --project=validation/waterlily validation/waterlily/compare.jl validation/waterlily/results
```

### Exécution sur Radeon

L’environnement `amd/` ajoute AMDGPU et fixe GeometryBasics à la version
0.5.11 du projet principal. L’exécution exige un accès à la carte depuis
Julia. Sur Linux, vérifier les droits sur `/dev/kfd` et le périphérique
de calcul sous `/dev/dri/`. Sous NixOS, les bibliothèques 64 bits
`libstdc++` et `libnuma` doivent être accessibles au chargeur dynamique.

```sh
julia --project=validation/waterlily/amd -e 'using Pkg; Pkg.instantiate()'
HX_GRID=80 julia --project=validation/waterlily/amd -t 6 validation/waterlily/amd/run.jl
HX_GRID=80 julia --project=validation/waterlily validation/waterlily/compare.jl output/waterlily/amd
```

Le calcul GPU enregistre les deux historiques dans `output/waterlily/amd/`.
La colonne `elapsed_s` indique le temps cumulé après synchronisation à chaque
traversée. Le comparatif à 80³ se trouve dans `output/waterlily/comparison_80.csv`.
Pour chronométrer les trois premières traversées sur CPU, lancer

```sh
julia --project=validation/waterlily -t 6 -e 'include("validation/waterlily/benchmark.jl"); benchmark(:hot; n=80, warmup=1, periods=2)'
```

Pour la comparaison de vitesse, soustraire la durée de la première traversée
du temps cumulé à la troisième, sur chaque machine. Les trois traversées
appartiennent au démarrage et ne servent pas à estimer les pertes en régime
établi.

## Protocole

- Le [cas commun](../lbm/unsteady/case.jl) fixe le pas du gyroïde à 8 mm,
  la paroi à 1,2 mm, le rayon à 22,2 mm et la longueur à 91,088 mm.
  Chaque circuit reçoit 0,12 kg/s d’eau avec les propriétés à 80 °C ou
  20 °C. Le débit de la cellule est proportionnel à sa section frontale.
- On simule séparément les deux labyrinthes sur une grille décalée, périodique
  dans les trois directions. Le signe du champ du gyroïde sélectionne le
  labyrinthe. WaterLily différencie ce champ pour normaliser la distance
  près de la paroi. Le test vérifie les signes aux centres de tous les
  voxels de GaSdf et la périodicité sur les trois axes.
- Le solveur utilise WaterLily 1.13.0 en Float32 avec la méthode de frontière
  immergée BDIM, une largeur de noyau de 1 maille et le schéma QUICK par
  défaut. La viscosité est moléculaire. La LBM emploie TRT, une fermeture
  de Smagorinsky à cisaillement corrigé et des parois par rebond.
- Un régulateur proportionnel-intégral ajuste l’accélération axiale uniforme
  pour atteindre le débit imposé. On somme les vitesses sur toutes les faces
  axiales intérieures, y compris dans la bande de transition BDIM. On divise
  par le nombre de plans et on convertit le flux en m³/s.
- La pression calculée est périodique. La perte sur une cellule est donnée
  par la force motrice moyenne, soit Δp = ρ U² n ⟨g⟩, où U est la vitesse
  moyenne de référence dans les pores, n le nombre de mailles par période
  spatiale et g l’accélération en unités de grille. Le pas de temps adaptatif
  pondère les moyennes. Pour le circuit complet on reprend les longueurs de
  trajet et la perte forfaitaire des collecteurs du modèle GaSdf.
- Après 32 traversées de mise en régime, on moyenne 64 traversées. La LBM
  utilise 1,008 traversée par période du fait de l’arrondi de la cadence
  d’échantillonnage. La comparaison exige une erreur de débit moyen inférieure
  à 0,5 %, une pression positive et un écart entre les deux moitiés de la
  mesure inférieur à 5 % de la pression moyenne.

## Contrôle analytique

Entre deux plaques, le gradient attendu en écoulement de Poiseuille est
12 μ U / H², où H désigne l’écartement total. À Reynolds 40 basé sur H,
WaterLily sous-estime la perte de charge de 5,59 % avec 32 cellules dans
l’entrefer et de 3,01 % avec 64 cellules. Ce test contrôle la conversion
entre débit, accélération et pression. Son erreur ne se transpose pas au
gyroïde.
