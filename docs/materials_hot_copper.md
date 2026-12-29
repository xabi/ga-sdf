# CuCrZr et GRCop-42 à chaud

`copper_alloy(:cucrzr)` et `copper_alloy(:grcop42)` donnent les propriétés utilisées par `validation/calculix/throat_slice.jl`. Températures en K, module et contraintes en MPa.

## Valeurs

| T (K) | E (GPa) | α moyen depuis 293 K (1e-6/K) | σ_y CuCrZr moyen | σ_y CuCrZr bas | ancienne table du code | σ_y GRCop-42 L-PBF |
|---|---|---|---|---|---|---|
| 300 | 101,8 | 15,8 | 288 | 240 | 290 | 178 |
| 500 | 95,5 | 16,8 | 249 | 200 | 250 | 163 |
| 700 | 86,6 | 17,8 | 191 | 143 | 175 | 137 |
| 800 | 81,8 | 18,3 | 155 | 107 | 124 | 118 |
| 850 | 79,4 | 18,5 | 136 | 87 | 96 | 108 |
| 900 | 78,3 | 18,8 | 115 | 67 | 74 | 97 |

La courbe basse vaut la moyenne moins 1,96 écart-type. L’ancienne table de `_hot_wall_thermal_stress` suit la moyenne à froid et se rapproche de la courbe basse à chaud. Elle reste inchangée.

## Sources

- **CuCrZr, limite élastique** : recueil EUROfusion pour l’état mis en solution, trempé et revenu, 20–700 °C ([UKAEA-CCFE-PR(19)27](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-PR1927.PDF)). σ_y = −2,2847e-4 t² − 0,13931 t + 292,19 avec t en °C, écart-type 24,7 MPa.
- **CuCrZr, module et Poisson** : mesures par résonance jusqu’à 600 °C, figures 2.18 et 2.20 ([thèse, Politecnico di Torino](https://webthesis.biblio.polito.it/34196/1/tesi.pdf)). Moyenne de deux essais, lue sur le graphe à environ ±1 GPa. ν = 0,28. Le recueil EUROfusion donne un module de traction bien plus bas à chaud, 60 GPa à 800 K. Au col, ce choix change la contrainte libre de 7 %.
- **CuCrZr, dilatation** : Cu-1Cr-0.1Zr, tableau 8 de la [revue de Minneci et al. (2020)](https://par.nsf.gov/servlets/purl/10234873). Déformation A T² + B T + C, remise à zéro à 293,15 K. L’ajustement vaut au-dessus de l’ambiante. Le cas bloqué l’extrapole jusqu’à 225 K, pour une contraction de 0,105 %.
- **GRCop-42, limite élastique** : courbe L-PBF de la figure 12 de la même revue, lue sur le graphe à environ ±7 MPa. Aucune dispersion publiée, donc `yield_min_MPa` renvoie `NaN`.
- **GRCop-42, dilatation** : ligne GRCop-42 du même tableau 8, état extrudé (pas L-PBF), lue sur un graphe à ±5 %. Ses coefficients redonnent la plage affichée, 0,70 % à 700 K et 1,10 % à 900 K. Le tableau imprime les mêmes pour le cuivre pur, dont la plage affichée ne correspond pas : l’erreur semble être sur la ligne du cuivre.
- **GRCop-42, module** : aucune courbe ouverte trouvée. Le module du CuCrZr est utilisé.

## Limites

- **Le CuCrZr perd sa résistance s’il reste chaud.** Son revenu se fait à 460–500 °C (733–773 K) et l’arête du col est calculée à 786–845 K. Dans la revue, un cycle de brasage fait passer la limite élastique à température ambiante de 551 à 107 MPa. Les courbes ci-dessus décrivent un métal qui n’a pas encore vieilli. Le recueil recommande au plus 350 °C en service long.
- Dans la même comparaison, le GRCop-84 brasé passe de 196 à 187 MPa. Le GRCop-42 devrait se comporter de façon proche, mais la revue demande un essai.
- Les courbes CuCrZr viennent de métal corroyé. L’état imprimé dépend de la machine et du traitement thermique, à mesurer sur éprouvettes.
- Fluage, temps de maintien et tenue à l’oxygène ne sont pas couverts.
