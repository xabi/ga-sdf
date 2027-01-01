# Lèvre de l’aérospike : tuile en carbone ou revêtement de zircone

Question : si des gaz chauds passent sous le rebord du collecteur de lèvre, une
protection est-elle utile, et laquelle ? Le moteur et ses réglages par défaut ne
changent pas ; rien n’est dessiné.

## Méthode

- Conduction 3D sur `±30°`, lue sur `|θ| ≤ 22,5°`, pas de `0,25 mm`, conduits rugueux.
  Chaque cas est calculé avec un plan de grille sur l’arête `z = 0`, puis à
  `+0,0625 mm`. On juge la limite de `900 K` sur la phase la plus chaude.
- `rim_plume` est la part du flux du col qui atteint le rebord. **Elle n’est pas
  mesurée** : estimation à la main de `2–5 %` au sol, `~11 %` en cas défavorable.
  Le nez reste à `plume = 0,25`, non mesuré non plus.
- La protection est une résistance `R = e/k + R_contact` posée sur le seul rebord
  plat (`r > R_e + 4 mm`, `~128 cm²`), pas sur le nez ni au col. Zircone yttriée
  (YSZ) : `k = 1,0 W/(m·K)`, sensibilité `0,7` et `1,4`, sans résistance de contact.
  Tuile C/C : `3 mm`, `k = 5 W/(m·K)`, `R_contact = 2e-4 m²·K/W`.
- L’état du LOX vient de cartes couplées à `0,40 mm` pour le cuivre nu, la YSZ à
  `k = 1,0` et la tuile. Pour `k = 0,7` et `1,4`, il est interpolé selon `R`
  (contrôle à `R = 2e-4` : écart `≤ 0,2 kW`).

## Résultats

Températures de lèvre sur l’arête / hors arête, en K
([tableau complet](ysz_comparison.csv)). « Surface » est la face côté gaz et
« cuivre » le métal sous la couche, maxima sur le rebord.

| `rim_plume` | Protection | Lèvre | Gain | Surface | Cuivre | Écart dans la couche | Débit O₂ |
|---:|---|---:|---:|---:|---:|---:|---:|
| `0,11` | aucune | 857 / 826 | — | 566 | 566 | — | 110 % |
| `0,11` | YSZ `0,1 mm` | 853 / 821 | −5 / −5 | 849 | 555 | 331 | 111 % |
| `0,11` | YSZ `0,2 mm` | 849 / 818 | −8 / −8 | 1 068 | 547 | 583 | 112 % |
| `0,11` | C/C `3 mm` | 840 / 808 | −17 / −18 | 1 819 | 526 | 1 432 | 114 % |
| `0,25` | aucune | 894 / 864 | — | 650 | 650 | — | 101 % |
| `0,25` | YSZ `0,1 mm` | 877 / 847 | −17 / −17 | 1 169 | 611 | 615 | 105 % |
| `0,25` | YSZ `0,2 mm` | 867 / 837 | −26 / −27 | 1 501 | 589 | 1 003 | 107 % |
| `0,25` | C/C `3 mm` | 846 / 815 | −47 / −50 | 2 377 | 540 | 2 016 | 112 % |

À `rim_plume = 0,25`, l’incertitude sur `k` (`1,4` à `0,7`) donne un gain sur l’arête
de `13` à `21 K` pour `0,1 mm`, et de `21` à `32 K` pour `0,2 mm`.

Seuil de `900 K` sur l’arête, **extrapolé** linéairement depuis `0,11` et `0,25`,
sans calcul au-delà : `rim_plume ≈ 0,27` sans protection, `≈ 0,38` avec `0,1 mm`
de YSZ, `≈ 0,50` avec `0,2 mm`.

## Conclusion

Aucune protection n’est nécessaire pour les valeurs de `rim_plume` estimées : le
cuivre nu reste sous `900 K` jusqu’à `0,25`. Cette marge dépend de panaches non
mesurés. Si un essai montre davantage de chaleur, `0,1 mm` de YSZ est la première
piste : moins efficace que la tuile, mais surface bien moins chaude et aucune pièce
à fixer. Une couche épaisse n’est pas une meilleure option : sa surface se rapproche
de la température des gaz.

## Ce qui n’est pas calculé

- La tenue de la couche : dilatation différentielle avec le cuivre, fissures,
  décollement après plusieurs allumages. Un essai sur échantillon est nécessaire.
- La couche d’accroche (`~0,05 mm`), son oxydation, le rayonnement et l’échauffement
  par les flancs. Aucune limite de température de la YSZ n’est posée, faute de source.
- Les conduits lisses, pour lesquels la lèvre dépasse `900 K` dans les études
  précédentes.

## Relancer

```bash
julia -t auto --project=. validation/aerospike_lip/run_lip_fine_study.jl   # cuivre nu et tuile
julia -t auto --project=. validation/aerospike_lip/compare_ysz.jl          # zircone, ~80 min
```

Les scripts réécrivent [`lip_fine_results.csv`](lip_fine_results.csv) et
[`ysz_comparison.csv`](ysz_comparison.csv). Pour gagner du temps, ils reprennent en
dur l’état du LOX de cartes déjà calculées (cuivre nu et tuile) : **si le moteur
change, ces valeurs sont à recalculer**. Celles à `rim_plume = 0,11` viennent de la
carte d’avant la correction des coupes ; les chaleurs LOX diffèrent de moins de `0,3 %`.
