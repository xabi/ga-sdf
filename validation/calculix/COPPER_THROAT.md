# Col de l’aérospike avec les lois cycliques mesurées du CuCrZr

[`copper_throat.jl`](copper_throat.jl) reprend la tranche, les températures, la
pression et le bridage de [l’étape 9](RESTRAINED_CYCLES.md) pour la nervure à
30° (724 K en peau). Seul le matériau change : la plasticité parfaite est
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

## Résultats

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

## Contrôle du branchement

`audit` refait ce contrôle à la fin de chaque calcul.

Sur les états 1, 2, 59 et 60 et tous les points d’intégration, la température
lue par la loi (via C en SDV2) concorde à l’arrondi d’impression. Les contraintes
relues valent D(T)(ε mécanique − ε plastique) à 0,0004 MPa près.

## Limites

- AS suppose toute la tranche adoucie, y compris les zones à 515–640 K où
  le vieillissement est peu probable. C’est un cas pessimiste. La cinétique
  réelle de l’adoucissement n’est pas modélisée.
- Le bridage vient d’un cœur élastique et n’est pas recalculé.
- Lois du cuivre corroyé, sans fluage ni viscosité, ajustées à ±0,5 % sur
  50 cycles au plus. Aucune donnée ne qualifie le cuivre imprimé.
- Une seule zone et une seule température de peau. Aucune durée de vie
  n’est calculée, et rien ne classe le CuCrZr face au GRCop-42.

## Reproduction

```sh
nix-build validation/calculix/copper_af --cores 4 --max-jobs 1 -o tmp/ccx-copper-af
CCX=$PWD/tmp/ccx-copper-af/bin/ccx-copper-af julia -t 4 --project=. validation/calculix/copper_throat.jl
```

Durée observée : 27 minutes.
