# Ramollissement du CuCrZr à chaud et données manquantes (CuCrZr / GRCop-42)

Complément à [`docs/materials_hot_copper.md`](materials_hot_copper.md) (qui couvre déjà `YS(T)` SAA `UKAEA-CCFE-PR(19)27`, `E(T)` dynamique par résonance du CuCrZr, la dilatation thermique de Minneci et al. 2020, `YS(T)` L-PBF du GRCop-42 et le point de brasage). Les tableaux ci-dessous ne répètent pas ces entrées.

Convention : les données **corroyées** et **imprimées** (L-PBF, LP-DED) ne sont jamais mélangées ; le **GRCop-84** est toujours isolé du **GRCop-42**. Aucune extrapolation n’est faite. Les valeurs issues d’une lecture de graphe sont marquées comme telles avec leur incertitude ou leur limite d’extraction.

## Réponse courte

**Oui, le CuCrZr se survieillit et ramollit nettement dans la plage 450–570 °C (723–843 K) dès la dizaine de minutes à quelques heures**, aussi bien en corroyé qu’en L-PBF (en vieillissement direct, le pic passe de 120 min à 450 °C à 30 min à 500–550 °C et 10 min à 600 °C, puis la dureté chute).

- **Temps courts (60–300 s)** : sur du CuCr1Zr corroyé écroui-revenu chauffé par effet Joule (Gleeble), une zone vers **~540 °C** garde **161 HV0,3 (60 s)** et **168 HV0,3 (300 s)** contre **85 / 81 HV0,3** à **800 °C**. La dureté de départ n’est pas donnée en texte : ces valeurs ne prouvent pas l’absence de ramollissement à 540 °C. Aucune cinétique publiée ouverte ne couvre toutefois des tirs de quelques secondes à plusieurs dizaines de secondes en **maintien isotherme** à 450–570 °C (avec ou sans cyclage thermique).
- **1 h à 4 h** : en corroyé (Risø-R-1436), un maintien de 1 h à 4 h à **600 °C** après revenu initial fait tomber la densité de précipités de `2,6×10²³` à `1,5×10²¹ m⁻³` et `σ₀,₂` (à 50 °C) de **290–295 MPa** à **200 MPa (1 h)** puis **165–175 MPa (4 h)**. En L-PBF vieilli directement à **550 °C** (Candela et al. 2024), la limite élastique à l’ambiante passe par un pic à **1 h** (`377 ± 7` / `341 ± 8 MPa` H/V) puis décline à **3 h** (`353 ± 12` / `336 ± 6 MPa`) et **6 h** (`313 ± 8` / `291 ± 11 MPa`).
- **Lecture, pas une mesure** : pour le col, c’est la durée cumulée à chaud sur tous les allumages qui compte. Aucune des sources ne teste ce cyclage.
- **Données critiques toujours absentes** : pas de données ouvertes de **fluage du CuCrZr à 450–600 °C**, pas de **module `E(T)` du GRCop-42 au-dessus de l’ambiante**, et pas de **courbe contrainte–déformation vraie du CuCrZr**. Une thèse Polimi (juillet 2026) annonce des essais de traction et Voce–Chaboche + Norton sur GRCop-42 L-PBF à 527 et 627 °C, mais ses PDF ne sont pas accessibles.

---

## (a) Limite élastique ou dureté du CuCrZr après maintien à 450–600 °C

Toutes les mesures mécaniques ci-dessous sont faites **après retour à l’ambiante** (ou à 50 °C / 300 °C pour Risø-R-1436), pas à la température de maintien, sauf mention explicite.

### A1. CuCrZr corroyé

| Température | Durée | Valeur (mesure après maintien) | État du métal | Source (lien, emplacement) |
|---|---|---|---|---|
| ~540 °C (TC4, gradient thermique) | 60 s | **161 HV0,3** (structure déformée conservée) | Corroyé CuCr1Zr, SA 950–1000 °C/30–60 min, filé à chaud, tréfilé −70 %, revenu 450–500 °C/2–4 h (barre Ø 15,4 mm) | Karlík et al. 2021, *Metals* 11(7):1074 ([DOI](https://doi.org/10.3390/met11071074)), §3.1 et fig. 1e (p. 3) |
| ~540 °C (TC4, gradient thermique) | 300 s | **168 HV0,3** | Même lot | Karlík et al. 2021 ([DOI](https://doi.org/10.3390/met11071074)), §3.1 et fig. 1e |
| 800 °C (TC1, hors plage 450–600 °C, point de référence) | 10 s / 30 s / 60 s / 300 s | **85 HV0,3** (60 s, ~50 % recristallisé) ; **81 HV0,3** (300 s). Diamètre moyen des précipités Cr : 2 nm (0 s) → 8 nm (10 s) → 40 nm (300 s) ; germes de recristallisation dès 10 s | Même lot | Karlík et al. 2021 ([DOI](https://doi.org/10.3390/met11071074)), §3.1–3.2, tableau 1 et fig. 2 |
| 450 °C | 15 min | UTS (25 °C) = **314 ± 3 MPa** ; 80,1 ± 0,5 % IACS (état SA de départ : 256 ± 4 MPa, 34,5 ± 0,3 % IACS) | Corroyé, tôle 5 mm Cu-1,0Cr-0,1Zr, SA 950 °C/2 h | Ma et al. 2022, *Materials* 15(21):7605 ([PMC9659221](https://pmc.ncbi.nlm.nih.gov/articles/PMC9659221/)), §4 (Discussion) et fig. 5 |
| 450 °C | 30 min | UTS (25 °C) = **338 ± 4 MPa** ; 88,3 ± 0,9 % IACS | Même lot (depuis SA) | Ma et al. 2022 ([PMC9659221](https://pmc.ncbi.nlm.nih.gov/articles/PMC9659221/)), §4 et fig. 5 |
| 450 °C | 60 min (pic) | UTS (25 °C) = **359 ± 2 MPa** ; 91,9 ± 0,7 % IACS | Même lot (depuis SA) | Ma et al. 2022 ([PMC9659221](https://pmc.ncbi.nlm.nih.gov/articles/PMC9659221/)), Résumé, §3 et §4 |
| 450 °C | 90 min | UTS (25 °C) = **338 ± 9 MPa** ; 92,1 ± 0,1 % IACS | Même lot (depuis SA) | Ma et al. 2022 ([PMC9659221](https://pmc.ncbi.nlm.nih.gov/articles/PMC9659221/)), §4 et fig. 5 |
| 450 °C | 120 min | UTS (25 °C) = **324 ± 4 MPa** ; 92,9 ± 0,6 % IACS (survieillissement amorcé après 60 min) | Même lot (depuis SA) | Ma et al. 2022 ([PMC9659221](https://pmc.ncbi.nlm.nih.gov/articles/PMC9659221/)), §4 et fig. 5 |
| 500 °C | 30 min | UTS (25 °C) = **360 ± 7 MPa** ; 91,8 ± 0,2 % IACS | Même lot (depuis SA) | Ma et al. 2022 ([PMC9659221](https://pmc.ncbi.nlm.nih.gov/articles/PMC9659221/)), §3, §4 et fig. 3 |
| Revenu seul (PA : 460 °C) | 3 h | Précipités : **2,2 nm**, `2,6×10²³ m⁻³`. À **50 °C** : `σ₀,₂` = **290,0 / 295,0 MPa**, `σ_max` = **398,0 / 416,0 MPa**. À **300 °C** : `σ₀,₂` = **240,0 / 244,0 / 250,0 MPa**, `σ_max` = **304,0 / 308,0 / 328,0 MPa** | Corroyé Outokumpu Cu-0,73Cr-0,14Zr, SA 960 °C/3 h + trempe eau + PA 460 °C/3 h (essai sous vide, `1,2×10⁻³ s⁻¹`) | Singh, Edwards & Tähtinen 2004, Risø-R-1436(EN) ([PDF](https://backend.orbit.dtu.dk/ws/portalfiles/portal/7711231/ris_r_1436.pdf)), §2 (p. 5), tableaux 1 et 2 (p. 6–8) |
| 600 °C (après PA, HT1) | 1 h | Précipités : **8,7 nm**, `1,7×10²² m⁻³`. À **50 °C** : `σ₀,₂` = **200,0 MPa**, `σ_max` = **318,0 MPa**. À **300 °C** : `σ₀,₂` = **150,0 / 180,0 MPa**, `σ_max` = **227,0 / 255,0 MPa** | Même lot (PA + recuit vide 600 °C/1 h + trempe eau) | Singh et al. 2004, Risø-R-1436(EN) ([PDF](https://backend.orbit.dtu.dk/ws/portalfiles/portal/7711231/ris_r_1436.pdf)), tableaux 1 et 2 |
| 600 °C (après PA) | 2 h | Précipités : **9,4 nm**, `1,8×10²² m⁻³` (pas d’essai de traction rapporté) | Même lot (PA + 600 °C/2 h) | Singh et al. 2004, Risø-R-1436(EN) ([PDF](https://backend.orbit.dtu.dk/ws/portalfiles/portal/7711231/ris_r_1436.pdf)), tableau 1 |
| 600 °C (après PA, HT2) | 4 h | Précipités : **21,3 nm**, `1,5×10²¹ m⁻³`. À **50 °C** : `σ₀,₂` = **165,0 / 175,0 MPa**, `σ_max` = **289,0 / 307,0 MPa**. À **300 °C** : `σ₀,₂` = **120,0 / 135,0 MPa**, `σ_max` = **201,0 / 218,0 MPa** | Même lot (PA + recuit vide 600 °C/4 h + trempe eau) | Singh et al. 2004, Risø-R-1436(EN) ([PDF](https://backend.orbit.dtu.dk/ws/portalfiles/portal/7711231/ris_r_1436.pdf)), tableaux 1 et 2 |
| 700 °C (après PA, hors plage) | 4 h | Précipités : **46,4 nm**, `7,0×10²⁰ m⁻³` (courbes en fig. 5, non tabulées en tableau 2) | Même lot | Singh et al. 2004, Risø-R-1436(EN) ([PDF](https://backend.orbit.dtu.dk/ws/portalfiles/portal/7711231/ris_r_1436.pdf)), tableau 1 et fig. 5 |

*Note sur la valeur initiale de Karlík et al. 2021* : la dureté HV0,3 exacte à 0 s n’est pas citée en texte dans la section extraite (elle figure sur la figure 1e non lue numériquement).

### A2. CuCrZr imprimé (L-PBF)

| Température | Durée | Valeur (mesure à l’ambiante) | État du métal | Source (lien, emplacement) |
|---|---|---|---|---|
| Brut d’impression (référence) | — | **80 HV1** ; 22 % IACS ; `YS ≈ 150 MPa`, `UTS = 207 MPa`, `El = 17,0 %` | L-PBF (400 W). **Attention : densité faible (97,3–98,5 %) dans les éprouvettes de traction/fatigue** (contre 99,4–99,5 % dans les cubes d’optimisation) | Wegener et al. 2021, *FFEMS* 44(9):2570–2590 ([DOI](https://doi.org/10.1111/ffe.13527)), §3 (p. 2576–2582), fig. 4, tableau 4 |
| 450 °C (SA+A) | 120 min | Pic **125 HV1** ; baisse ensuite par survieillissement (valeurs post-pic sur fig. 4, non tabulées) | L-PBF + SA 950 °C/15 min + trempe eau + revenu | Wegener et al. 2021 ([DOI](https://doi.org/10.1111/ffe.13527)), fig. 4 |
| 500 °C (SA+A) | 10–480 min | Moyenne **~100 HV1** | L-PBF + SA+A (même lot) | Wegener et al. 2021 ([DOI](https://doi.org/10.1111/ffe.13527)), texte sous fig. 4 |
| 550 °C et 600 °C (SA+A) | ≥ 30 min (grille jusqu’à 480 min) | Saturation **85–90 HV1** dès 30 min. Condition « MC » (SA + 600 °C/480 min) : **84 HV10**, 85 % IACS, `YS ≈ 100 MPa`, `UTS = 241 MPa`, `El = 18,4 %` | L-PBF + SA+A (même lot, densité éprouvettes 97,3–98,5 %) | Wegener et al. 2021 ([DOI](https://doi.org/10.1111/ffe.13527)), fig. 4, tableaux 3 et 4 |
| 450 °C (DA) | 120 min (pic « MH ») | **184 HV1** (**184 HV10** tableau 3) ; 67,5 % IACS ; `YS ≈ 325 MPa`, `UTS = 370 MPa`, `El = 5,0 %` ; baisse après 120 min | L-PBF vieilli directement (DA), même lot | Wegener et al. 2021 ([DOI](https://doi.org/10.1111/ffe.13527)), fig. 4, tableaux 3 et 4 |
| 500 °C (DA) | 30 min (pic) / 120 min (« H&C ») | Pic **170 HV1** à 30 min ; **151 HV10** à 120 min (77 % IACS, `YS ≈ 275 MPa`, `UTS = 355 MPa`, `El = 7,4 %`) | L-PBF DA, même lot | Wegener et al. 2021 ([DOI](https://doi.org/10.1111/ffe.13527)), fig. 4, tableaux 3 et 4 |
| 550 °C (DA) | 30 min (pic) | Pic **150 HV1** à 30 min, puis baisse | L-PBF DA, même lot | Wegener et al. 2021 ([DOI](https://doi.org/10.1111/ffe.13527)), texte sous fig. 4 |
| 600 °C (DA) | 10 min (pic) → durée longue | Pic **125 HV1** dès 10 min, puis chute jusqu’à **95 HV1** (durée exacte du point 95 HV1 non précisée dans le texte, lue sur fig. 4) | L-PBF DA, même lot | Wegener et al. 2021 ([DOI](https://doi.org/10.1111/ffe.13527)), texte sous fig. 4 |
| Brut d’impression (référence) | — | **84 HV** ; `YS = 189,61 ± 3 MPa` (H) / `155 ± 5 MPa` (V) ; `UTS = 258,36 ± 2,5` (H) / `212 ± 6 MPa` (V) ; `E = 104,44 ± 6,3` (H) / `85,6 ± 4,6 GPa` (V) ; `λ = 101 ± 5 W/(m·K)` | L-PBF (EOSINT M280, laser IR 370 W) | Candela et al. 2024, *J. Nucl. Mater.* 155135 ([DOI](https://doi.org/10.1016/j.jnucmat.2024.155135), [PDF ouvert](https://iris.unibs.it/retrieve/149bf76b-83ae-4733-8186-9f53bac9a858/2024-Candela%20INFN-Heat%20treatments%20of%20CuCrZr%20alloy.pdf)), §3.5–3.7, tableaux 2 et 3 |
| 550 °C (DAH) | 1 h | **165 HV** (maintien 15 s) ; `YS = 377 ± 7` (H) / `341 ± 8 MPa` (V) ; `UTS = 462 ± 11` (H) / `382 ± 8 MPa` (V) ; `El = 15,8 ± 0,3` (H) / `12,8 ± 0,8 %` (V) ; `E = 127,41 ± 10,9` (H) / `119,9 ± 3,2 GPa` (V) ; `λ = 316 ± 5` (H) / `313 ± 5 W/(m·K)` (V) | L-PBF DAH sous N₂ (rampe 150 °C/h) | Candela et al. 2024 ([PDF](https://iris.unibs.it/retrieve/149bf76b-83ae-4733-8186-9f53bac9a858/2024-Candela%20INFN-Heat%20treatments%20of%20CuCrZr%20alloy.pdf)), §3.5–3.7, tableaux 2 et 3 |
| 550 °C (DAH) | 3 h | **144 HV** ; `YS = 353 ± 12` (H) / `336 ± 6 MPa` (V) ; `UTS = 439 ± 10` (H) / `379 ± 5 MPa` (V) ; `El = 17,5 ± 4,4` (H) / `12,9 ± 0,2 %` (V) ; `E = 117,33 ± 8,4` (H) / `121,3 ± 0,1 GPa` (V) ; `λ = 309 ± 5` (H) / `320 ± 5 W/(m·K)` (V) | L-PBF DAH sous N₂ (même lot) | Candela et al. 2024 ([PDF](https://iris.unibs.it/retrieve/149bf76b-83ae-4733-8186-9f53bac9a858/2024-Candela%20INFN-Heat%20treatments%20of%20CuCrZr%20alloy.pdf)), §3.5–3.7, tableaux 2 et 3 |
| 550 °C (DAH) | 6 h | Baisse supplémentaire de dureté (valeur numérique absente du texte, sur fig. 18, reste > 84 HV) ; `YS = 313 ± 8` (H) / `291 ± 11 MPa` (V) ; `UTS = 400 ± 10` (H) / `338 ± 11 MPa` (V) ; `El = 17,4 ± 0,8` (H) / `13,0 ± 1,6 %` (V) ; `E = 115 ± 10,5` (H) / `117,02 ± 6,9 GPa` (V) ; `λ = 319 ± 5` (H) / `313 ± 5 W/(m·K)` (V) | L-PBF DAH sous N₂ (même lot) | Candela et al. 2024 ([PDF](https://iris.unibs.it/retrieve/149bf76b-83ae-4733-8186-9f53bac9a858/2024-Candela%20INFN-Heat%20treatments%20of%20CuCrZr%20alloy.pdf)), §3.5–3.7, tableaux 2 et 3 |
| 450 °C et 580 °C (DA) | 30 min (pic à 580 °C) | **Qualitatif** : pic atteint dès 30 min à 580 °C suivi d’une chute rapide ; 450 °C atteint une dureté supérieure même après le pic (fig. 5 et 7, sans valeurs chiffrées dans le texte) | L-PBF (N₂). **Avertissement chimie** : l’EDS mesure ~40 % de perte en Cr (`0,97–1,18` → `0,58–0,71 %`) et Zr sous la limite de détection (`nd`) | Cortis et al. 2023, *Procedia Struct. Integr.* 47:908–914 ([PDF](https://iris.uniroma1.it/bitstream/11573/1691222/1/Cortis_Additively-manufactured-CuCrZr_2023.pdf)), tableaux 2–3, fig. 5 et 7 (p. 912–913) |

---

## (b) Courbes contrainte–déformation à chaud au-delà de la limite élastique

### B1. CuCrZr corroyé — loi cyclique calibrée (directement utilisable pour les cycles)

**J.-H. You & M. Miskiewicz** (Max-Planck-Institut für Plasmaphysik, [PDF MPG Pure](https://pure.mpg.de/rest/items/item_2142098_1/component/file_2142097/content), prépublication non datée dans l’en-tête PDF ; réf. [6] datée 2007 *in press*), **corroyé** Elmedur-X (Cu-0,8Cr-0,08Zr). Essais cycliques en déformation imposée `±0,5 %` (`Δε = 1,0 %`), `10⁻⁴ s⁻¹`, jusqu’à 50 cycles, calibrés sur les boucles stabilisées (atteintes en ~15 cycles). **Attention : viscoplasticité / fluage non inclus.**

Loi d’écrouissage isotrope non linéaire de Chaboche (`σ_e = σ_0 + Q·[1 − exp(−b·ε_eq^pl)]`, eq. 3) et cinématique non linéaire d’Armstrong–Frederick sous forme Ziegler/ABAQUS (`α̇ = (C/σ_e)·(σ − α)·ε̇_eq^pl − γ·α·ε̇_eq^pl`, eq. 2 ; notation reconstruite car l’extraction texte du PDF mélange les exposants, à revérifier sur la p. 2 du PDF). Tableaux 2 et 3 :

| Température | Durée / régime | `σ₀` (MPa) | `Q` (MPa) | `b` | `C` (MPa) | `γ` | État du métal | Source |
|---|---|---|---|---|---|---|---|---|
| 20 °C | 50 cycles, ±0,5 %, `10⁻⁴ s⁻¹` | 273 | −43 | 6 | 148 575 | 930 | Corroyé **PH** (revenu 460 °C) | You & Miskiewicz, tableau 2 |
| 200 °C | idem | 275 | −60 | 8 | 140 000 | 975 | Corroyé **PH** | You & Miskiewicz, tableau 2 |
| 400 °C | idem | 238 | −68 | 10 | 117 500 | 1 023 | Corroyé **PH** | You & Miskiewicz, tableau 2 |
| **550 °C** | idem | **170** | **−80** | **12** | **110 000** | **1 040** | Corroyé **PH** (moyenne `γ = 992`) | You & Miskiewicz, tableau 2 |
| 20 °C | idem | 25 | +81 | 15 | 55 074 | 729 | Corroyé **AS** (adouci 700 °C/1 h) | You & Miskiewicz, tableau 3 |
| 200 °C | idem | 20 | +69 | 25 | 51 206 | 858 | Corroyé **AS** | You & Miskiewicz, tableau 3 |
| 400 °C | idem | 17 | +45 | 50 | 43 335 | 1 054 | Corroyé **AS** | You & Miskiewicz, tableau 3 |
| **550 °C** | idem | **18** | **+35** | **75** | **36 913** | **1 321** | Corroyé **AS** (moyenne `γ = 991`) | You & Miskiewicz, tableau 3 |

*Remarque* : les deux bornes **PH** (`Q < 0`, adoucissement cyclique) et **AS** (`Q > 0`, écrouissage cyclique comme le cuivre doux, `σ₀` tombant de 170 à 18 MPa à 550 °C) encadrent un CuCrZr corroyé exposé au survieillissement, sans décrire la vitesse de transition entre les deux.

### B2. CuCrZr corroyé — traction monotone (recueil UKAEA)

- Le recueil [`UKAEA-CCFE-PR(19)27`](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-PR1927.PDF) (Zhang, Gaganidze, Gorley, prépublication *Fusion Eng. Des.*) indique explicitement (§2, lignes extraites) qu’**aucune courbe contrainte–déformation vraie n’est disponible** dans la littérature compilée : seules des courbes **d’ingénierie** existent à l’ambiante, 150, 200, 250, 300, 400, **500** et **600 °C**.
- L’ajustement linéaire de la résistance ultime `UTS(T)` (eq. 5 et 6, `T` en °C, **corroyé** 20–700 °C) complète la limite élastique déjà reportée dans `docs/materials_hot_copper.md` :
  - **SAA** : `UTS_avg(T) = −0,42631·T + 413,45 MPa` (`SD = 25,415 MPa`), eq. 5.
  - **SAcwA** : `YS_avg(T) = −4,5936×10⁻⁴·T² − 0,089841·T + 392,46 MPa` (`SD = 37,84 MPa`), eq. 4 ; `UTS_avg(T) = −0,4219·T + 495,4 MPa` (`SD = 29,85 MPa`), eq. 6.

### B3. GRCop-42 — traction et comportement cyclique

| Température | Durée / vitesse | Valeur | État du métal | Source (lien, emplacement) |
|---|---|---|---|---|
| 25 °C (ambiante uniquement) | Traction quasi-statique | `YS = 200 ± 6 MPa`, `UTS = 348 ± 11 MPa`, exposant de Hollomon **`n = 0,198 ± 0,012`**, `E = 99,6 ± 10,5 GPa`, `El = 37,4 ± 7,9 %` | **L-PBF** GRCop-42 | Mahtabi et al. 2025, *JOM* 77(12):9973–9989 ([PMC12647194](https://pmc.ncbi.nlm.nih.gov/articles/PMC12647194/)), tableau II |
| 25 °C (ambiante uniquement) | Traction quasi-statique | `YS = 167 ± 1 MPa`, `UTS = 298 ± 1 MPa`, exposant de Hollomon **`n = 0,294 ± 0,002`**, `E = 123,5 ± 9,2 GPa`, `El = 41,3 ± 3,6 %` | **LP-DED** GRCop-42 | Mahtabi et al. 2025 ([PMC12647194](https://pmc.ncbi.nlm.nih.gov/articles/PMC12647194/)), tableau II |
| 21 °C (70 °F, ambiante uniquement) | Traction ASTM E8 | `UTS = 51,3 ksi`, `YS = 29 ksi`, `El = 30 %` (extrudé) ; `UTS = 52 ksi`, `YS = 25,1 ksi`, `El = 32,2 %` (SLM Concept M2 + HIP) ; `UTS = 51,5 ksi`, `YS = 25 ksi`, `El = 33,6 %` (SLM EOS M400 + HIP) | **Extrudé** vs **SLM + HIP** GRCop-42 (courbes RT uniquement en fig. 17–18) | Gradl et al. 2019, AIAA-2019-4228 ([PDF NTRS](https://ntrs.nasa.gov/api/citations/20190030433/downloads/20190030433.pdf)), tableau 3 et fig. 17–18 (p. 14) |
| −100, −50, **+25 °C** | Traction quasi-statique + loi Voce–Chaboche | À +25 °C (HT 700 °C/30 min air) : `YS = 283,5 ± 2,5 MPa`, `UTS = 435,5 ± 3,07 MPa`, `A = 8,2 ± 0,3 %` ; coefficients V–C (`c₁ = 233,8`, `c₂ = 157,7`, `c₃ = 62,8`, `c₄ = 1034,9`, `c₅ = 5,1`, `e = 5,1 MPa`). **Pas de données > 25 °C.** | **PBF-LB** GRCop-42 (porosité ~0,30 %) | Cortis et al. 2025, *Metals* 15(6):604 ([DOI](https://doi.org/10.3390/met15060604)), tableaux 5 et 6 |
| **RT, 400 °C, 600 °C** | LCF (étendue de contrainte) | **Non tabulé / lecture de graphe ambiguë** : le texte établit que la plage de contrainte LCF du GRCop-42 corroyé est nettement inférieure à celle du GRCop-84 corroyé, tandis que les durées de vie LCF sont proches (fig. 2 et 4) | **Corroyé** GRCop-42 vs GRCop-84 | Gradl et al. 2019 ([PDF NTRS](https://ntrs.nasa.gov/api/citations/20190030433/downloads/20190030433.pdf)), fig. 2, 3 et 4 (p. 4–5) |

---

## (c) Fluage à 450–570 °C

### C1. CuCrZr — aucune donnée ouverte dans la plage 450–570 °C

- Le recueil [`UKAEA-CCFE-PR(19)27`](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-PR1927.PDF) (fig. 6, compilant Marmy 2005 et Marmy & Gillia 2010) **s’arrête à 350–400 °C** et conclut qu’il faut davantage d’essais de fluage pour le dimensionnement.
- Points de référence **hors plage** (350–400 °C uniquement, **lecture de graphe extraite automatiquement — forte incertitude** : les points 350–400 °C SAcwA de la fig. 6 se dispersent largement ; ne pas utiliser pour extrapoler à 450–570 °C) :

| Température | Durée à rupture | Contrainte appliquée (lecture de graphe) | État du métal | Source |
|---|---|---|---|---|
| 350–400 °C *(hors plage)* | ~0,15 h | ~400 MPa *(lecture de graphe)* | Corroyé **SAcwA** | UKAEA-CCFE-PR(19)27, fig. 6 (d’après Marmy et al.) |
| 350–400 °C *(hors plage)* | ~2 h | ~300 MPa *(lecture de graphe)* | Corroyé **SAcwA** | UKAEA-CCFE-PR(19)27, fig. 6 |
| 350–400 °C *(hors plage)* | ~1 000 h | ~90 à ~260 MPa *(forte dispersion, lecture de graphe)* | Corroyé **SAcwA** | UKAEA-CCFE-PR(19)27, fig. 6 |

### C2. GRCop-42 corroyé (500 / 650 / 800 °C)

| Température | Durée / grandeur | Valeur | État du métal | Source (lien, emplacement) |
|---|---|---|---|---|
| **500, 650, 800 °C** | Vitesse de fluage et durée de vie | **Données graphiques non extractibles de façon fiable ici** : l’extraction texte automatique des fig. 10 et 11 mélange les isothermes 500, 650 et 800 °C. **Fait écrit dans le texte** : les vitesses et durées de vie en fluage du GRCop-42 corroyé et du GRCop-84 (tôle laminée à tiède) sont très proches — écart statistique de seulement **0,1 à 0,3 ordre de grandeur** (p. 8–9). | **Corroyé** GRCop-42 (comparé à GRCop-84 laminé à tiède) | Gradl et al. 2019, AIAA-2019-4228 ([PDF NTRS](https://ntrs.nasa.gov/api/citations/20190030433/downloads/20190030433.pdf)), fig. 10 et 11 (p. 8–9) |

### C3. Repère quantitatif **GRCop-84 extrudé uniquement** (ne pas confondre avec GRCop-42)

À titre d’ordre de grandeur uniquement (alliage **GRCop-84**, plus riche en `Cr₂Nb` que GRCop-42), Lerch, Arnold & Ellis (2017, NASA/TM—2017-219119, [PDF NTRS](https://ntrs.nasa.gov/api/citations/20170004516/downloads/20170004516.pdf?attachment=true), tableau IV) publient des points tabulés de fluage **sur extrudé** :

| Température | Contrainte | Vitesse min. de fluage (`s⁻¹`) | Temps à déformation de fluage (s) | État du métal | Source |
|---|---|---|---|---|---|
| **500 °C** | 108,5 MPa | `3,8×10⁻⁷` | 0,01 % : 4 s ; 0,10 % : 195 s ; 0,20 % : 820 s ; 0,50 % : 5 280 s ; 1,00 % : 17 350 s ; tertiaire : 39 720 s | **GRCop-84 extrudé** (éch. C199-8) | Lerch et al. 2017, tableau IV |
| **600 °C** *(au-dessus de 570 °C)* | 34,3 / 51,4 / 68,6 MPa | `2,5×10⁻⁸` / `4,5×10⁻⁷` / `1,4×10⁻⁶` | 0,10 % : 2 040 s / 130 s / 65 s ; 0,50 % : — / 5 020 s / 1 520 s ; 1,00 % : — / 15 840 s / 4 930 s | **GRCop-84 extrudé** (C199-16, C199-11, C200-19) | Lerch et al. 2017, tableau IV |

---

## (d) Module `E(T)` du GRCop-42 (et repère GRCop-84 séparé)

### D1. GRCop-42 — uniquement à froid et à l’ambiante

| Température | Durée / méthode | Valeur | État du métal | Source (lien, emplacement) |
|---|---|---|---|---|
| −150 / −100 / −50 / **+25 °C** | Traction + extensomètre biaxial | **AB** : `122,1 ± 0,5` / `118,4 ± 0,2` / `115,3 ± 0,4` / **`112,5 ± 0,2 GPa`** (`ν = 0,328 ± 0,004` à 25 °C). **HT (700 °C/30 min air)** : `117,4 ± 0,2` / `115,2 ± 0,1` / `113,5 ± 0,3` / **`112,4 ± 0,6 GPa`** (`ν = 0,328 ± 0,001` à 25 °C) | **PBF-LB** GRCop-42 | Cortis et al. 2025, *Metals* 15(6):604 ([DOI](https://doi.org/10.3390/met15060604)), tableau 4 |
| +25 °C | Traction | **`99,6 ± 10,5 GPa`** (L-PBF) ; **`123,5 ± 9,2 GPa`** (LP-DED) | **L-PBF** et **LP-DED** GRCop-42 | Mahtabi et al. 2025 ([PMC12647194](https://pmc.ncbi.nlm.nih.gov/articles/PMC12647194/)), tableau II |
| **> 25 °C (450–600 °C)** | — | **Introuvable en accès ouvert** | — | — |

### D2. Repère **GRCop-84 extrudé uniquement** (sensibilité à la vitesse de chargement)

Ne pas substituer directement au GRCop-42, mais illustre un point critique pour le calcul thermo-mécanique à chaud : le module apparent chute fortement aux faibles vitesses de déformation.

| Température | `E` traction (GPa) | `E_s` viscoélastique « infiniment lent » (GPa) | Seuil viscoélastique `Y` (MPa) | État du métal | Source |
|---|---|---|---|---|---|
| 20 °C | 105,0 | 105,0 | 102,6 | **GRCop-84 extrudé** (C200-18) | Lerch et al. 2017 ([PDF NTRS](https://ntrs.nasa.gov/api/citations/20170004516/downloads/20170004516.pdf?attachment=true)), tableau III |
| 200 °C | 93,2 / 97,2 | 90,6 | 59,5 / 84,5 | **GRCop-84 extrudé** (C200-15, C200-12) | Lerch et al. 2017, tableau III |
| 400 °C | 73,9 / 75,7 | 58,3 | 52,1 / 15,9 | **GRCop-84 extrudé** (C201-9b, C201-18) | Lerch et al. 2017, tableau III |
| **500 °C** | **74,5** | **39,3** | **20,7** | **GRCop-84 extrudé** (C199-8) | Lerch et al. 2017, tableau III |
| **600 °C** | **63,2** | **6,7** *(−92 % vs module dynamique ASTM E1876, §texte p. 5)* | **7,7** | **GRCop-84 extrudé** (C199-16) | Lerch et al. 2017, tableau III et fig. 8–9 |

---

## Ce qui reste introuvable (ou non vérifié en source ouverte)

1. **Module `E(T)` du GRCop-42 au-dessus de 25 °C** (ni en extrudé, ni en L-PBF). Seuls des essais à chaud sur GRCop-84 extrudé (Lerch et al. 2017) et à froid sur GRCop-42 L-PBF (Cortis et al. 2025) sont ouverts.
2. **Fluage du CuCrZr à 450–600 °C** : aucune donnée de rupture ni de vitesse minimale trouvée dans le recueil UKAEA (qui s’arrête à 350–400 °C).
3. **Courbes contrainte–déformation vraies du CuCrZr** (corroyé ou imprimé) : le recueil UKAEA confirme que seules des courbes d’ingénierie existent ; les seuls paramètres exploitables en cycles à chaud sont ceux d’Armstrong–Frederick–Chaboche sur **corroyé** (You & Miskiewicz, sans fluage).
4. **Courbes contrainte–déformation à chaud du GRCop-42 (500–650 °C) et loi de fluage / cyclique calibrée** :
   - La thèse de **Andrea Bassi** (Politecnico di Milano, 22 juillet 2026, [handle 10589/261180](https://www.politesi.polimi.it/handle/10589/261180)) décrit exactement des essais de traction sur GRCop-42 L-PBF à **RT, 527 °C et 627 °C**, une calibration **Voce–Chaboche à 627 °C** et une **loi de Norton** calibrée sur relaxation et LCF à temps de maintien. **Les deux PDF attachés sont marqués « non accessibile »** (non récupérés).
   - Les fig. 4, 10 et 11 de Gradl et al. (2019) doivent être lues **visuellement sur le PDF original** (et non via l’extraction texte automatique qui mélange les températures) si des points chiffrés à 400–600 °C (LCF) ou 500–650 °C (fluage) sont nécessaires.
5. **Cinétique de ramollissement isotherme du CuCrZr entre ~1 s et ~10 min à 450–570 °C** (en corroyé comme en L-PBF, et a fortiori en cyclage thermique répété). Le seul essai court ouvert (Karlík et al. 2021) chauffe le centre à 800 °C avec un gradient thermique qui place TC4 vers ~540 °C (60 et 300 s).
6. **Valeurs chiffrées des pistes non ouvertes / paywallées** : non retenues ici (aucune citation sans lecture directe du document).

---

## Limites méthodologiques

- Une seconde lecture des PDF a confirmé les chiffres clés de Ma 2022, Risø-R-1436, You & Miskiewicz (550 °C), Lerch 2017 (500 et 600 °C) et Karlík 2021. Candela 2024 n’a pas pu être retéléchargé : **non revérifié**. Les autres sources n’ont eu qu’une lecture.
- Aucun outil PDF local (`pdftotext`, `pdfinfo`, `mutool`, `gs`) n’était installé : les tableaux et textes des PDF proviennent d’extractions textuelles automatiques et ont été recoupés ligne à ligne ; lorsque l’extraction mêlait des courbes de graphes (ex. fig. 10–11 de Gradl 2019), les chiffres ambigus ont été **écartés** plutôt que recopiés.
- Ne pas mélanger `YS`/`UTS` mesurés **après refroidissement** (section (a)) avec des valeurs **à chaud** (section (b)).
