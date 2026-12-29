# Étape 9 · Cycles du col sous le bridage du cœur

La [simulation locale](restrained_cycles.jl) applique à la paroi du col les
déformations calculées sur un quart de pointe. Elle reprend la tranche,
les températures, la pression du CH₄ et le CuCrZr de [l’étape 8](HOT_CYCLES.md).
Les déplacements des plans de la tranche remplacent les deux conditions
extrêmes étudiées précédemment.

## Du cœur à la tranche

Le calcul global est élastique. On utilise les moyennes pondérées par
la raideur, dans les directions circonférentielle et méridienne. La
quantité transférée dans chaque direction est la déformation totale
moins la dilatation thermique du même métal. Les deux valeurs sont
des fractions sans dimension. La fenêtre couvre z = 3,875 ± 1,7 mm
sur 4,5 mm de profondeur depuis la face chaude.

Les cinq lignes sont relues directement depuis
[`throat_restraint.csv`](throat_restraint.csv) (cas de référence : blocs de 2 mm,
raideur proportionnelle à la fraction de métal, bride libre, pression des gaz de
2 MPa dans le calcul global). La conduction 3D utilise des voxels de 0,4 mm. La
moyenne couvre un quart de pointe. Elle inclut les secteurs locaux et ne se calcule
pas en moyennant les quatre lignes suivantes.

| Secteur | Fenêtre | h mécanique | m mécanique | Température moyenne |
|---|---:|---:|---:|---:|
| Quart de pointe | 0 à 90° | −0,1149 % | −0,0086 % | 603 K |
| Baie 0° | 0 à 12° | −0,0932 % | −0,0138 % | 604 K |
| Baie 60° | 50 à 70° | −0,0882 % | −0,0062 % | 602 K |
| Nervure 30° | 26 à 34° | −0,1509 % | −0,0024 % | 605 K |
| Nervure 90° | 86 à 90° | −0,1420 % | −0,0201 % | 604 K |

La section locale utilise x en travers du canal et z le long du canal.
L’angle β est celui du canal par rapport à la méridienne, calculé à la
station du col. Si h et m désignent respectivement les déformations
mécaniques circonférentielle et méridienne, on impose à chaud

- εx = εx libre + h cos²β + m sin²β
- εz = εz libre + h sin²β + m cos²β

Le calcul conserve aussi, à titre de diagnostic, le cisaillement
2(h − m) sinβ cosβ que cette rotation engendrerait. Les symétries de
la tranche ne permettent pas de l’imposer. L’hypothèse est d’autant
plus sensible que h et m diffèrent.
Au droit de la nervure à 30°, le cisaillement omis vaut environ −0,084 %.

Le modèle global et la tranche ont des champs thermiques distincts.
C’est pourquoi la référence ε libre provient de la tranche elle-même.
Un calcul élastique avec les deux plans libres en translation donne cette
référence sous température et pression. Le contrôle sans écart mécanique
doit retrouver le champ de contrainte élastique en imposant les deux
translations mesurées.

Pour chaque cycle, les translations imposées sont εx fois le demi-pas
et εz fois la profondeur de tranche. À froid, elles reviennent à zéro,
avec une pression nulle et une température uniforme de 293,15 K. Le
déplacement prescrit à froid peut laisser subsister des contraintes
résiduelles. Les rampes intermédiaires sont linéaires. CalculiX résout
toute l’histoire plastique dans le même calcul.
Comme à l’étape 8, seule la pression du CH₄ est appliquée directement
sur le demi-canal. La pression des gaz intervient ici par les déformations
transmises depuis le modèle global. L’effet local direct de cette pression
sur la face chaude reste hors de l’étude.

## Résultats des trois cycles (724 K : CuCrZr moyen, CuCrZr bas et GRCop-42)

[Tableau complet des 60 résultats](restrained_cycles.csv) (5 zones × CuCrZr moyen à 5 et 10 sous-pas + CuCrZr bas à 5 sous-pas + GRCop-42 à 5 sous-pas, 1 344 C3D10). Passer de 5 à 10 sous-pas change la PEEQ cumulée de moins de 0,25 % en relatif sur les cinq zones.

| Secteur | Loi (sous-pas) | Pic élastique | Écart normal (c. 3) | PEEQ cumulée (c. 3) | Δ PEEQ cycle 3 (pic / moy. vol.) | Zone `Δ > 0,01 %` (`mm³` / % vol.) | Point max `(x, y, z)` mm / `T` |
|---|---|---:|---:|---:|---:|---:|---:|
| Quart moyen | CuCrZr moyen (10) | 414,8 MPa | 0,383 % | 0,427 % | < 0,00001 % / < 10⁻⁷ % | 0 / 0,00 % | — |
| Quart moyen | CuCrZr bas (5) | 414,8 MPa | 0,383 % | 1,204 % | 0,273 % / 0,0097 % | 0,0499 / 7,64 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |
| Quart moyen | GRCop-42 (5) | 406,1 MPa | 0,406 % | 1,620 % | 0,444 % / 0,0285 % | 0,0927 / 14,21 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |
| Baie 0° | CuCrZr moyen (10) | 403,7 MPa | 0,364 % | 0,410 % | < 0,00001 % / < 10⁻⁷ % | 0 / 0,00 % | — |
| Baie 0° | CuCrZr bas (5) | 403,7 MPa | 0,364 % | 1,096 % | 0,236 % / 0,0069 % | 0,0420 / 6,43 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |
| Baie 0° | GRCop-42 (5) | 395,0 MPa | 0,388 % | 1,513 % | 0,408 % / 0,0233 % | 0,0825 / 12,65 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |
| Baie 60° | CuCrZr moyen (10) | 395,4 MPa | 0,359 % | 0,390 % | < 0,00001 % / < 10⁻⁷ % | 0 / 0,00 % | — |
| Baie 60° | CuCrZr bas (5) | 395,4 MPa | 0,359 % | 0,997 % | 0,204 % / 0,0053 % | 0,0356 / 5,45 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |
| Baie 60° | GRCop-42 (5) | 386,7 MPa | 0,371 % | 1,410 % | 0,374 % / 0,0202 % | 0,0761 / 11,66 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |
| Nervure 30° | CuCrZr moyen (10) | 435,3 MPa | 0,416 % | 0,542 % | 0,033 % / 0,00014 % | 0,0036 / 0,56 % | `(1,29 ; 0,03 ; 0,02)` / 720 K |
| Nervure 30° | CuCrZr bas (5) | 435,3 MPa | 0,416 % | 1,405 % | 0,342 % / 0,0158 % | 0,0651 / 9,97 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |
| Nervure 30° | GRCop-42 (5) | 426,7 MPa | 0,439 % | 1,824 % | 0,514 % / 0,0393 % | 0,1108 / 16,98 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |
| Nervure 90° | CuCrZr moyen (10) | 440,4 MPa | 0,409 % | 0,607 % | 0,051 % / 0,00029 % | 0,0059 / 0,90 % | `(1,29 ; 0,03 ; 0,02)` / 720 K |
| Nervure 90° | CuCrZr bas (5) | 440,4 MPa | 0,409 % | 1,488 % | 0,367 % / 0,0170 % | 0,0674 / 10,33 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |
| Nervure 90° | GRCop-42 (5) | 431,8 MPa | 0,455 % | 1,918 % | 0,543 % / 0,0414 % | 0,1136 / 17,41 % | `(1,29 ; 0,03 ; 0,07)` / 720 K |

*Mise en garde GRCop-42* : le module `E(T)` au-dessus de 25 °C (repris du CuCrZr) et le seuil bas du GRCop-42 sont inconnus, et la plasticité parfaite ignore son écrouissage (exposant de Hollomon `n = 0,198 ± 0,012` à 25 °C en L-PBF, Mahtabi et al. 2025, cité dans [`docs/copper_softening.md`](../../docs/copper_softening.md)), tandis que le CuCrZr se survieillit à chaud. Ce tableau **n’est pas un classement entre alliages**.

## Contrôle de maillage (`n = 16, nr = 14`, 5 376 C3D10) et cas plus chaud (788 K)

Contrôle sur le maillage fin de [`THROAT.md`](THROAT.md) ([tableau maillage fin](restrained_cycles_fine.csv), CuCrZr moyen, 5 sous-pas, 724 K) et sur le pic chaud `hot_scale = 1,15` (`T_max = 787,6 K`, [tableau 786 K](restrained_cycles_hot786.csv), **calculé sur le maillage grossier 1 344 C3D10 uniquement**) :

| Cas | Maillage | `T_max` | Pic élastique | PEEQ (c. 3) | Δ PEEQ cycle 3 (pic / moy. vol.) | Zone `Δ > 0,01 %` (`mm³` / % vol.) | Point max `(x, y, z)` mm / `T` |
|---|---|---:|---:|---:|---:|---:|---:|
| Baie 0° | 5 376 C3D10 | 723,8 K | 407,1 MPa | 0,419 % | < 0,00001 % / < 10⁻⁷ % | 0 / 0,00 % | — |
| Nervure 30° | 5 376 C3D10 | 723,8 K | 438,7 MPa | 0,577 % | 0,043 % / 0,00018 % | 0,0040 / 0,61 % | `(1,32 ; 0,02 ; 0,02)` / 721 K |
| Nervure 90° | 5 376 C3D10 | 723,8 K | 443,9 MPa | 0,643 % | 0,062 % / 0,00031 % | 0,0049 / 0,75 % | `(1,24 ; 0,02 ; 0,02)` / 721 K |
| Nervure 30° (`×1,15`) | 1 344 C3D10 | 787,6 K | 466,4 MPa | 1,230 % | 0,259 % / 0,00760 % | 0,0419 / 6,42 % | `(1,29 ; 0,03 ; 0,07)` / 783 K |

Au raffinement (1 344 → 5 376 C3D10), l’incrément des nervures augmente de 20 à 35 % (+0,032 → +0,043 % à 30° ; +0,050 → +0,062 % à 90°, pour un volume quasi stable de 0,6–0,8 % de la tranche) : **l’existence du cumul local aux nervures est confirmée** (en peau chaude au milieu de la nervure, `x ≈ W`, `y = 0,02 mm`, `T = 721 K`, pas sur un coin d’appui), mais **sa valeur n’est pas convergée en maillage**. En passant de 724 à 788 K (`hot_scale = 1,15` sur `nervure30`, maillage grossier 1 344 C3D10 uniquement), la PEEQ double (`0,54 → 1,23 %`), l’incrément au cycle 3 est multiplié par 8 (`+0,259 %`) et le volume actif par 12 (`6,42 %`).

## Sensibilité à l’incertitude méridienne (±0,05 %, CuCrZr moyen, 724 K)

L’incertitude du calcul global sur `m` est d’environ ±0,05 % ([`THROAT_RESTRAINT.md`](THROAT_RESTRAINT.md)). [Tableau complet](restrained_cycles_sensitivity.csv) (5 sous-pas, 1 344 C3D10, cycle 3) :

| Secteur | `m − 0,05 %` (PEEQ / Δ cycle 3 / % vol. > 0,01 %) | Référence (PEEQ / Δ cycle 3) | `m + 0,05 %` (PEEQ / Δ cycle 3) |
|---|---:|---:|---:|
| Quart moyen | 0,721 % / 0,080 % / 1,38 % | 0,427 % / < 0,00001 % | 0,348 % / < 0,00001 % |
| Baie 0° | 0,720 % / 0,044 % / 0,50 % | 0,411 % / < 0,00001 % | 0,329 % / < 0,00001 % |
| Baie 60° | 0,657 % / 0,010 % / 0,00 % | 0,391 % / < 0,00001 % | 0,312 % / < 0,00001 % |
| Nervure 30° | 0,922 % / 0,149 % / 2,67 % | 0,541 % / 0,032 % | 0,383 % / < 0,00001 % |
| Nervure 90° | 1,012 % / 0,176 % / 3,11 % | 0,607 % / 0,050 % | 0,398 % / < 0,00001 % |

**Lecture.** Le bridage réel du cœur (15–23 % du blocage complet) écarte le régime extrême de la section bloquée (26–28 % de PEEQ), mais la paroi reste **à la frontière de l’adaptation élastique** :
- À 724 K en CuCrZr moyen nominal, les baies et la moyenne s’adaptent après le cycle 1, alors que la peau chaude au droit des nervures (30° et 90°) continue d’accumuler localement (+0,043 à +0,062 % au cycle 3 sur 5 376 C3D10, sur 0,6–0,8 % du volume). Un décalage méridien de −0,05 % ou une hausse thermique à 788 K (`nervure30` : 1,23 % PEEQ, +0,259 % / cycle sur 6,4 % du volume) font basculer la paroi en accumulation cyclique franche.
- En **CuCrZr bas**, aucune zone ne s’adapte dès 724 K : le cumul atteint 1,00–1,49 % après 3 cycles (+0,20 à +0,37 % / cycle sur 5,5–10,3 % du volume).
- **Trois cycles ne démontrent ni une stabilisation à long terme ni une durée de vie.**
- **Ramollissement du CuCrZr** : ces calculs utilisent la plasticité parfaite isotrope sur les courbes SAA (`UKAEA-CCFE-PR(19)27`). Comme documenté dans [`docs/copper_softening.md`](../../docs/copper_softening.md), le CuCrZr se survieillit entre 450 et 570 °C et les lois cycliques mesurées à 550 °C (You & Miskiewicz) séparent nettement l’état durci (`PH`, `σ₀ = 170 MPa`, adoucissement cyclique `Q = −80 MPa`) de l’état adouci (`AS`, `σ₀ = 18 MPa`, `σ₀ + Q = 53 MPa`). Les deux états doivent être **encadrés, jamais moyennés**, et demandent un écrouissage cinématique combiné + fluage pour estimer une durée de vie.

## Lire les sorties

- Les écarts de déformation mécanique et les incréments de plasticité sont
  calculés point par point avant de rechercher le maximum. Les colonnes
  `normal_range`, `peak_peeq`, `increment` et `mean_increment` suivent
  les mêmes conventions qu’à l’étape 8.
- Les colonnes `fx_hot`, `fz_hot`, `fx_cold` et `fz_cold` donnent les efforts
  résultants en N dans les plans de coupe. Le bilan en x déduit la
  contribution de la pression sur le demi-canal. Des efforts non nuls
  sont attendus dès que les déplacements sont imposés.
- L’estimation est à sens unique : le bridage du cœur reste **élastique**,
  la redistribution plastique locale ne modifie pas la réponse globale.
  La rigidité équivalente des blocs, la discrétisation du cœur et la largeur
  des fenêtres de mesure affectent les conditions imposées. Les calculs ne
  représentent ni l’écrouissage cinématique combiné (PH/AS), ni le fluage,
  ni le vieillissement, ni les conduits lisses, ni le transitoire d’allumage.

## Reproduction

Avec le projet Julia instancié et l’exécutable CCX indiqué par `CCX` ou
disponible dans le PATH (fourni par `devenv`), lancer depuis la racine :

```sh
julia --threads=1 --project=. validation/calculix/test_restrained_cycles.jl
julia --threads=1 --project=. validation/calculix/restrained_cycles.jl
```

Le calcul local relit directement `validation/calculix/throat_restraint.csv` sans
relancer la conduction globale. Il écrit les CSV et les VTU dans
`output/calculix/restrained_cycles/` (et `sensitivity/`). Les fichiers `*_hot.vtu`
et `*_cold.vtu` donnent les deux états du dernier cycle à 10 sous-pas.

*(Architecture, code et tests des étapes 8 et 9 conçus par Codex `t43` ; branchement sur `throat_restraint.csv` final `284fd78`, loi CuCrZr bas et synthèse finalisés par `t40`.)*
