# Col de l’aérospike avec les lois cycliques mesurées du CuCrZr

[`copper_throat.jl`](copper_throat.jl) reprend la tranche, les températures, la
pression et le bridage de [l’étape 9](RESTRAINED_CYCLES.md) pour la nervure à
30°, à 724 K en peau puis à 788 K. Seul le matériau change : la plasticité parfaite est
remplacée par les [lois PH et AS](copper_af/README.md) de You et Miskiewicz.
PH décrit le cuivre durci, AS le cuivre entièrement adouci. Les deux états
encadrent la réponse et ne sont pas moyennés.

## Deux mesures distinctes

- **Dérive** : variation de la déformation plastique entre deux états froids
  successifs. C’est le rochet.
- **Aller-retour** : déformation plastique entre l’état chaud et l’état froid
  d’un même cycle, soit l’étendue plastique d’un seul trajet. Sur une boucle
  fermée, elle vaut environ la moitié de la PEEQ ajoutée par cycle. C’est la
  plasticité alternée, qui fatigue le métal. Cette différence seule ne prouve pas
  l’inversion : la PEEQ par cycle le confirme ici (0,703 % pour 0,346 % en AS).

La PEEQ cumulée croît à chaque cycle même quand
la pièce ne dérive pas, et ne suffit pas pour conclure.

## Résultats à 724 K

Maxima sur la tranche, en % par cycle ([tableau complet](copper_throat.csv)).

| État, maillage, pas par rampe | Cycle 1 dérive / aller-retour | Cycle 3 | Cycle 10 | Cycle 30 |
|---|---:|---:|---:|---:|
| PH, 1 344 C3D10, 10 | 0,212 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| PH, 1 344 C3D10, 40 | 0,211 / 0 | 0 / 0 | non calculé | non calculé |
| PH, 5 376 C3D10, 10 | 0,216 / 0,0014 | 0,0041 / 0,0014 | 0,0029 / 0,0012 | non calculé |
| AS, 1 344 C3D10, 10 | 0,240 / 0,475 | 0,034 / 0,422 | 0,022 / 0,369 | 0,017 / 0,346 |
| AS, 1 344 C3D10, 20 | 0,239 / 0,474 | 0,034 / 0,422 | 0,022 / 0,369 | 0,017 / 0,346 |
| AS, 1 344 C3D10, 40 | 0,239 / 0,474 | 0,034 / 0,422 | 0,022 / 0,369 | 0,017 / 0,346 |
| AS, 5 376 C3D10, 20 | 0,234 / 0,481 | 0,034 / 0,428 | 0,023 / 0,375 | non calculé |

**PH.** La paroi plastifie au premier cycle puis répond presque élastiquement.
Le maillage grossier donne un arrêt complet. Le maillage fin garde un reste local
de 0,003 % au cycle 10, en baisse, sous 0,01 % en tout point : l’adaptation
exacte n’est donc pas démontrée. L’étude du pas en PH n’a été faite que sur le
maillage grossier, 3 cycles. La plasticité parfaite donnait +0,033 %
(grossier) et +0,043 % (fin) de PEEQ au cycle 3 pour la même zone.

**AS.** La dérive ralentit mais ne s’annule pas en 30 cycles. Son maximum
longe la paroi du canal, à moins de 0,02 mm, côté nervure, entre 597 et 643 K. L’aller-retour domine : 0,35 % en
peau chaude au cycle 30, et plus de 0,01 % dans 44 % du volume. Le pic se
stabilise, mais ce volume diminue encore (92 % au cycle 20). C’est une situation de fatigue oligocyclique.

Passer de 10 à 40 pas change la dérive AS de moins de 2 % et l’aller-retour de
moins de 0,1 % au cycle 30. Quadrupler le nombre d’éléments change le cycle 10
AS de 5 % et 2 %.

## Résultats à 788 K

Même nervure, film chaud multiplié par 1,15 comme à l’étape 9.

| État, maillage, pas par rampe | Cycle 1 dérive / aller-retour | Cycle 3 | Cycle 10 | Cycle 30 |
|---|---:|---:|---:|---:|
| PH, 1 344 C3D10, 10 | 0,298 / 0,027 | 0,028 / 0,031 | 0,0070 / 0,039 | 0,0022 / 0,049 |
| PH, 1 344 C3D10, 40 | 0,297 / 0,027 | 0,028 / 0,031 | 0,0070 / 0,039 | 0,0022 / 0,049 |
| PH, 5 376 C3D10, 20 | 0,303 / 0,029 | 0,028 / 0,033 | 0,0070 / 0,042 | non calculé |
| AS, 1 344 C3D10, 10 | 0,256 / 0,557 | 0,040 / 0,500 | 0,030 / 0,451 | 0,022 / 0,434 |
| AS, 1 344 C3D10, 40 | 0,255 / 0,556 | 0,040 / 0,500 | 0,030 / 0,451 | 0,022 / 0,434 |
| AS, 5 376 C3D10, 20 | 0,247 / 0,564 | 0,040 / 0,507 | 0,032 / 0,458 | non calculé |

**PH.** La dérive s’éteint presque, mais une plasticité alternée absente à
724 K sur ce maillage apparaît. Elle est locale (4 % du volume au-dessus de
0,01 %, en peau chaude) et **augmente encore au cycle 30** (+15 % entre les
cycles 10 et 20, +11 % entre 20 et 30), car le cuivre durci s’adoucit en
cyclant. Au point le plus sollicité (PEEQ de 2,9 % au cycle 30, 783 K), la loi
n’a parcouru que 28 % de cet adoucissement, et le volume touché croît aussi
(3,5 % au cycle 10, 4,3 % au cycle 30). La valeur finale n’est donc
pas connue. La PEEQ par cycle, 0,099 %,
vaut deux fois l’aller-retour : la déformation s’inverse bien. La plasticité
parfaite donnait +0,259 % de PEEQ au cycle 3 (1 344 C3D10), contre 0,089 % ici.

**AS.** L’aller-retour se stabilise à 0,43 % en peau chaude, un quart de plus
qu’à 724 K. La dérive ralentit sans s’annuler (0,022 % au cycle 30, plus de
0,01 % dans environ 10 % du volume).

Passer de 10 à 40 pas change au cycle 30 la dérive AS de 2,6 % et le reste de
moins de 0,3 %. Au cycle 10, le maillage fin change l’aller-retour de 8 % en PH
et de 2 % en AS, et la dérive de 1 % en PH et de 5 à 7 % en AS. L’étendue de
déformation normale reste sous 0,67 %, donc sous l’étendue de 1 % (±0,5 %) des essais.

## Contrôle du branchement

`audit` refait ce contrôle à la fin de chaque calcul.

Sur les deux premiers et les deux derniers états et tous les points d’intégration, la température
lue par la loi (via C en SDV2) concorde à l’arrondi d’impression. Les contraintes
relues valent D(T)(ε mécanique − ε plastique) à 0,0009 MPa près.

## Limites

- AS suppose toute la tranche adoucie, y compris les zones à 515–640 K (555–640 K dans le cas à 788 K) où
  le vieillissement est peu probable. C’est un cas pessimiste. La cinétique
  réelle de l’adoucissement n’est pas modélisée.
- Le bridage vient d’un cœur élastique et n’est pas recalculé.
- Lois du cuivre corroyé, sans fluage ni viscosité, ajustées à ±0,5 % sur
  50 cycles au plus. Aucune donnée ne qualifie le cuivre imprimé.
- Une seule zone et deux températures de peau. Aucune durée de vie
  n’est calculée, et rien ne classe le CuCrZr face au GRCop-42.

## Reproduction

```sh
nix-build validation/calculix/copper_af --cores 4 --max-jobs 1 -o tmp/ccx-copper-af
CCX=$PWD/tmp/ccx-copper-af/bin/ccx-copper-af julia -t 4 --project=. validation/calculix/copper_throat.jl
```

Durée observée : 27 minutes à 724 K, 31 minutes à 788 K.
