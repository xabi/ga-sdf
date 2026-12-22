# L’échangeur gyroïde peut-il transférer 5 kW ?

Point d’étape du 22 décembre 2026

**On garde le cœur de 34,5 mm de diamètre et 87,4 mm de longueur comme candidat.**
Le dimensionneur prévoit 5 033 W, soit seulement 33 W de marge. Avec le schéma
convectif **van Leer TVD d’ordre 2** (`scheme=:tvd`, diffusion moléculaire seule),
la puissance estimée évolue de `2 839 → 3 285 → 3 596 W` entre `24³`, `32³` et `40³`
(`+9,5 %` sur le dernier pas). Toutes les variantes thermiques testées (loi de paroi
de Kader, diffusivité turbulente `Pr_t = 0,85`) donnent une **fourchette de 2,8 à
5,0 kW** selon le modèle et la grille, sans convergence en maillage. Ces chiffres
mesurent une sensibilité. Ils ne valident pas les 5 kW du dimensionneur.

**La perte de charge du cœur vaut environ 7,1 kPa (froid) et 9,2 kPa (chaud) à `40³`, encore à ±6 % près en maillage.**
Pour le cœur seul, le dimensionneur 1D prévoit moins de 1 kPa par circuit. Le modèle
sous-maille par défaut est désormais le **Smagorinsky « shear-improved »** (Lévêque
et al., 2007, `sgs=:shear_improved`), qui ne dissipe que les fluctuations et s’annule
en écoulement laminaire stationnaire. Le Smagorinsky classique ajoutait `+17,5 %` de
perte de charge sur un gyroïde laminaire à Re 105. Aux points de fonctionnement
(Re 1 424 et 4 030), l’écoulement est instationnaire et le modèle reste actif. Entre
`32³` et `40³`, les pressions passent de `7,36 → 7,06 kPa` côté froid (`−4,1 %`) et
de `9,83 → 9,23 kPa` côté chaud (`−6,1 %`). L’ancien accord à `±1 %` provenait en partie
de la dissipation parasite du Smagorinsky classique dans le cisaillement moyen. Les
raccords et collecteurs s’ajoutent à cette perte ; la limite de 25 kPa par circuit
laisse une marge confortable mais reste à vérifier sur l’échangeur complet.

## Ce qui a changé dans GaSdf

1. **On mesure la forme réellement générée.** `measure_tpms_cell` calcule le
   volume ouvert à chaque fluide et les surfaces de la paroi sur une période.
   Avec `solve_compact_hx`, ces mesures alimentent une nouvelle recherche de
   dimensions. On vérifie ensuite que les deux chemins sont ouverts et séparés
   dans la géométrie discrétisée. C’est la boucle de rétroaction disponible.
2. **On a confronté les calculs à une expérience publiée.** Le gyroïde de
   [Dutkowski et al.](https://doi.org/10.3390/en18154134) a un pas de 20 mm et
   une paroi minimale de 0,5 mm. On retrouve sa surface CAO à 0,06 % près.
   En revanche, à débit égal, les Reynolds publiés sont environ sept fois ceux
   calculés dans le cœur. La section de référence semble différente. Les
   pressions mesurées entre raccords restent inexpliquées et on ne connaît
   pas le débit chaud de chaque essai. [Données et hypothèses](../validation/dutkowski_2025/README.md).
3. **On a isolé le frottement dans le cœur.** Sur 24 simulations à faible débit,
   une [loi de frottement](../validation/lbm/friction.md) a été ajustée et
   testée sur des formes distinctes. Les quelque 3 % d’écart moyen sur les
   cas réservés mesurent l’accord avec le même simulateur. La loi reste limitée
   à Re 35–105. Le cas de 5 kW se situe très au-delà de cette plage.
4. **On a simulé les deux débits de fonctionnement puis le transport de chaleur.**
   Les résultats ci-dessous permettent d’évaluer la sensibilité du calcul.
   Les lois de pression et de convection du dimensionneur restent inchangées.

## Même pièce, trois grilles

L’eau entre à 80 °C et à 20 °C, à 0,12 kg/s de chaque côté. Le pas du gyroïde
vaut 8 mm, la paroi nominale 1,2 mm et la longueur active 61,2 mm. Les Reynolds
de référence valent 1 424 côté froid et 4 030 côté chaud. Ils caractérisent
l’écoulement à partir de la vitesse dans chaque passage et du diamètre
hydraulique de 3,40 mm.

Chaque grille décrit **une seule période** du gyroïde. Passer de 24³ à 40³
augmente le nombre de points dans cette même cellule. Les pressions du tableau
concernent le cœur seul, y compris pour le modèle de dimensionnement.

| Calcul (`collision=:trt`, `sgs=:shear_improved`, `Cs=0,17`) | Perte froid | Perte chaud | `Q` TVD (paroi mol.) | `Q` TVD + Kader | `Q` TVD + Kader + `Pr_t` | `Q` upwind 1er ordre |
|---|---:|---:|---:|---:|---:|---:|
| Dimensionneur avec géométrie mesurée | 0,87 kPa | 0,89 kPa | 5 033 W | 5 033 W | 5 033 W | 5 033 W |
| Simulation 24³ (dérive 1,6 % / 0,6 %) | 9,20 kPa | 11,81 kPa | 2 839 W | 3 779 W | 4 062 W | 3 130 W |
| Simulation 32³ (dérive 0,3 % / 0,6 %) | 7,36 kPa | 9,83 kPa | 3 285 W | 4 037 W | 4 573 W | 3 930 W |
| Simulation 40³ (dérive 2,5 % / 0,07 %) | 7,06 kPa | 9,23 kPa | 3 596 W | 4 197 W | 5 013 W | 4 676 W |

Le dimensionneur ajoute un forfait pour les collecteurs, portant ses estimations
à 1,09 et 1,12 kPa. Pour les simulations, on répartit uniformément le débit
sur la section frontale. On multiplie la perte par période par le nombre de
périodes sur le trajet du modèle, soit 69,8 mm côté froid et 87,4 mm côté chaud
divisés par 8 mm. Les effets de bord, les raccords et la distribution entre
passages restent hors du calcul.

**Comment lire la dernière ligne ?** Sur le plan hydraulique, les deux circuits
sont stabilisés (`flow_settled = true`, dérive `2,5 %` côté froid et `0,07 %` côté
chaud), mais la variation `32³ → 40³` reste de `−4,1 %` et `−6,1 %`. La viscosité
sous-maille moyenne vaut encore plusieurs fois la viscosité moléculaire à `40³` :
la cellule n’est pas résolue au sens d’une LES. Côté thermique :
- Le schéma **van Leer TVD d’ordre 2** divise par deux la sensibilité au maillage
  par rapport à l’upwind 1er ordre (`+9,5 %` contre `+19,0 %` entre `32³` et `40³`).
- La **loi de paroi thermique de Kader (1981)** (`wall_model=:kader`, identique à la
  conduction moléculaire quand `y⁺ → 0`) réduit la sensibilité (`3 779 → 4 037 →
  4 197 W`, `+4,0 %` sur le dernier pas). Elle reste une loi de couche limite turbulente
  sur paroi plane, appliquée ici à des parois en escalier, dont un circuit à Re 1 424.
- En ajoutant la diffusivité turbulente (`Pr_t = 0,85`), la puissance atteint `5 013 W`
  à `40³`, mais progresse encore de `+9,6 %` sur le dernier pas. La proximité avec la
  prédiction 1D (`5 033 W`) n’est donc pas une validation : seule une CFD résolue en
  paroi (ex. OpenFOAM, WaterLily.jl) ou un essai physique peut trancher.

## Ce que les contrôles établissent

- **Tube droit.** À Re 8 avec 64 points sur le diamètre, la pression calculée
  diffère de 0,20 % de la solution de Poiseuille. Le nombre de Nusselt, qui
  mesure le transfert thermique, vaut 4,3649 pour une valeur attendue de 4,3636.
  Les tests couvrent aussi [deux plaques parallèles](https://ocw.nthu.edu.tw/ocw/upload/77/896/HTchap8.pdf#page=16).
- **Gyroïde à Re 105 (diagnostic TRT vs régularisé résolu).** Sur `32³` à débit
  identique (`τ = 0,50432`), l’ancienne collision régularisée (`collision=:regularized`)
  donnait `8,17 Pa` (`7,19 Pa` sans Smagorinsky) contre `4,79 Pa` en TRT (`+50 %` à `+71 %`).
  Une ablation 2×2 et une convergence `24³ → 64³` ont montré que les trois schémas
  tendent vers la même limite continue (~`5,0 Pa`, `TRT 64³ = 4,95 Pa`), mais que la
  projection d’Hermite + `τ_odd = 1` de la collision régularisée injecte une dissipation
  artificielle en `O(Δx²/Δt) ∝ 1/u_lat` près des parois en escalier (`6,95 → 8,62 Pa` quand
  `u_lat` passe de `0,014` à `0,004`). Avec `collision=:trt` (`Λ = 3/16` exact) :
  - `Cs = 0` retrouve `4,789 Pa` (`+0,0 %` vs `lbm_flow`),
  - `Cs = 0,17` en Smagorinsky classique (`sgs=:smagorinsky`) donne `5,629 Pa` (`+17,5 %`
    purement dû au modèle sous-maille, qui agit sur le cisaillement laminaire), invariant
    à `0,014 %` quand `u_lat` varie de `0,005` à `0,011`,
  - `Cs = 0,17` en Smagorinsky « shear-improved » (`sgs=:shear_improved`, défaut) donne
    `4,789 Pa` (`+0,008 %`) : le modèle s’éteint en laminaire stationnaire.
- **Chaleur.** Les bilans d’énergie numériques se ferment à mieux que 10⁻⁶
  (`10⁻⁹` typiquement) avec le schéma conservatif **van Leer TVD d’ordre 2** par
  correction différée (`scheme=:tvd`, `scheme=:upwind` conservé en option).
  `lbm_mean_flow` enregistre aussi la viscosité sous-maille moyenne `nu_sgs_m2_s`,
  couplable dans `periodic_heat(...; Pr_t=0.85)`. La conduction dans la paroi et
  la puissance à contre-courant restent calculées par le modèle global de l’échangeur.

**Suite recommandée** — Le modèle sous-maille ne perturbe plus les écoulements
laminaires, mais ni l’hydraulique (`±6 %`) ni la thermique (`+4` à `+10 %` par
raffinement) ne convergent à `Re = 1 400–4 000` sur `24³–40³`. Les prochaines étapes :
une grille `48³–64³` sur la cellule, un domaine de `2×2×2` périodes pour vérifier
l’indépendance à la taille du domaine, puis une comparaison à une CFD externe résolue
en paroi et à une mesure expérimentale indépendante sur le cœur seul.

## Dimensionner avec la LBM

Depuis le 22 décembre 2026, `solve_compact_hx(spec; friction=:lbm)` remplace la loi de
frottement 1D par la LBM périodique. À chaque itération, chaque labyrinthe de la cellule
candidate est simulé à `32³` à son propre débit, et le facteur de frottement 1D du
circuit est multiplié par le rapport mesuré `k = Δp_LBM / Δp_1D`. La recherche est
relancée jusqu’à ce que le design, donc le point LBM, ne bouge plus. La chaleur garde la
corrélation de Nusselt 1D, faute de convergence de la thermique LBM.

| Budget par circuit | Mode | Cœur | `k` chaud / froid | Perte chaud / froid | Itérations |
|---|---|---|---:|---:|---:|
| 25 kPa | corrélation | R 17,3 mm, 81,7 cm³ | 1 / 1 | 1,12 / 1,09 kPa | 2 |
| 25 kPa | LBM | R 17,3 mm, 81,7 cm³ | 10,9 / 8,5 | 9,93 / 7,59 kPa | 3 |
| 5 kPa | corrélation | R 17,3 mm, 81,7 cm³ | 1 / 1 | 1,12 / 1,09 kPa | 2 |
| 5 kPa | LBM | R 20,1 mm, 101,2 cm³ | 10,2 / 7,7 | 4,97 / 3,75 kPa | 4 |

Avec 25 kPa, la perte de charge ne contraint pas le design : la géométrie ne change pas,
seules les pertes affichées deviennent réalistes. Avec 5 kPa, la corrélation accepte un
cœur qui fonctionnerait en réalité vers 9,9 kPa ; la LBM l’agrandit de 24 % pour tenir le
budget. Comptez 1 à 3 minutes sur CPU, les simulations étant mises en cache par design.
Les limites restent celles de la LBM périodique : `±6 %` en maillage à ces Reynolds,
une seule période, ni raccords, ni extrémités, ni rugosité d’impression.

## Reproduire les résultats

Depuis la racine du dépôt, ces commandes lancent respectivement la boucle
géométrique, la comparaison expérimentale, l’ajustement sur les simulations
archivées et le calcul des deux circuits à 5 kW.

```sh
julia -t 6 --project=. examples/demo_compact_hx_feedback.jl
julia --project=. validation/dutkowski_2025/benchmark.jl
julia --project=. validation/lbm/friction.jl
julia -t 6 --project=. validation/lbm/hx5kw.jl
```

Le [dernier script](../validation/lbm/hx5kw.jl) utilise un réseau D3Q19 à deux temps
de relaxation (`collision=:trt`, paramètre magique `Λ = 3/16` exact) avec une
relaxation locale de [Smagorinsky](https://discovery.ucl.ac.uk/id/eprint/10172543/1/065115_1_5.0153526.pdf#page=4)
dans sa variante « shear-improved » de Lévêque et al. (J. Fluid Mech. 570, 2007), qui
retranche la moyenne glissante locale du cisaillement sur une traversée (`sgs_window = 1`)
(la variante [régularisée](https://arxiv.org/abs/physics/0506157) reste accessible via
`collision=:regularized`). Il écarte 12 temps de traversée et moyenne sur les 16
suivants en `24³`, puis passe à 32 et 32 sur `32³` et `40³`. Un calcul en volumes
finis en déduit les coefficients de convection avec une température de paroi
croissant de 1 K/m. Les champs et historiques vont dans `output/lbm/hx5kw/`.

Les tableaux archivés donnent les [pressions](../validation/lbm/hx5kw_results/hydraulics.csv),
la [convection](../validation/lbm/hx5kw_results/heat.csv) et la
[puissance](../validation/lbm/hx5kw_results/duty.csv). Le drapeau
`flow_settled` concerne uniquement les contrôles temporels et le débit.
Pour refaire les contrôles supplémentaires à Re 105 dans Julia, exécuter

```julia
include("validation/lbm/hx5kw.jl")
HX5kW.overlap_check(; collision=:trt, smagorinsky=0.0)
HX5kW.overlap_check(; collision=:trt, sgs=:smagorinsky)      # +17,5 %
HX5kW.overlap_check(; collision=:trt, sgs=:shear_improved)   # défaut, +0,008 %
HX5kW.overlap_check(; collision=:regularized, lattice_speed=0.011, smagorinsky=0.0)
```
