# Échangeur gyroïde eau/eau de Dutkowski et al. (2025)

Le modèle retrouve la surface CAO. Les écarts thermiques et hydrauliques restent importants. Ce cas sert à quantifier ces écarts sans ajuster les corrélations.

Depuis la racine du dépôt, exécuter `julia --project=. validation/dutkowski_2025/benchmark.jl`. Le script fonctionne hors ligne avec les dépendances de GaSdf et produit dans `output/dutkowski_2025/` les fichiers `thermal.csv` (49 points), `flows.csv` (4 débits froids), `hydraulics.csv` (analyse des hypothèses) et `comparison.svg`. Les décimales dans les fichiers de calcul conservent la conversion des pixels et ne représentent pas la précision expérimentale.

## Source et méthode de lecture

K. Dutkowski, M. Kruzel et M. Walczak, [Heat Exchange and Flow Resistance in a Heat Exchanger Based on a Minimal Surface of the Gyroid Type—Results of Experimental Studies](https://doi.org/10.3390/en18154134), Energies 18 (2025), 4134. © 2025 les auteurs, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Adaptation des figures originales par relevé manuel des centres des symboles et changement des unités. Les fichiers de points dérivés conservent cette attribution.

- [Figure 5](https://mdpi-res.com/energies/energies-18-04134/article_deploy/html/images/energies-18-04134-g005.png) et [figure 6](https://mdpi-res.com/energies/energies-18-04134/article_deploy/html/images/energies-18-04134-g006.png). `thermal_pixels.csv` associe les symboles noirs de même série et de même abscisse. Les carrés de deux autres études et les lignes de tendance sont exclus. Les débits froids et Reynolds froids viennent des légendes. Les abscisses sont des Reynolds chauds sans dimension, y compris pour les repères A et B dont les unités dans le texte sont incohérentes avec la section 3.
- [Figure 7](https://mdpi-res.com/energies/energies-18-04134/article_deploy/html/images/energies-18-04134-g007.png). `pressure_pixels.csv` ne retient que les quatre cercles ouverts, identifiables aux débits froids publiés. Le point haut se lit à environ 1,59 kPa, un peu au-dessus du résumé arrondi de l’article.
- [Figure 8](https://mdpi-res.com/energies/energies-18-04134/article_deploy/html/images/energies-18-04134-g008.png). Les deux dernières colonnes de `pressure_pixels.csv` repèrent les quatre cercles ouverts du coefficient de résistance global. Les deux premières lectures, 24,65 et 19,75, concordent avec les valeurs 24,65 et 19,76 du texte.
- Origine des PNG en haut à gauche. Interpolation linéaire entre les bords des axes, avec contrôle du rapprochement des abscisses à deux unités de Re près. À titre d’échelle, deux pixels représentent environ 0,51 W, 0,44 W/(m²·K) ou 2,36 Pa. Ce repère ne constitue pas un intervalle de confiance. La section 2.3 annonce ±0,2 °C, une erreur maximale de débit de ±0,25 L/h et ±22,5 Pa pour la pression. Les barres d’erreur ne sont pas numérisées. Les données brutes par essai ne sont pas fournies dans ces figures.

## Calcul à géométrie fixée

La cellule de 20 mm est répétée 2 × 2 × 10 fois. On suppose tout le volume de 40 × 40 × 200 mm actif, la longueur de chaque trajet axial égale à 200 mm et l’épaisseur nominale égale au minimum publié de 0,5 mm. Le script mesure une cellule périodique, puis applique la même fonction de calcul que le dimensionneur, sans rechercher de nouvelles dimensions ni modéliser les extrémités en 3D. La surface médiane est comparée aux 0,0495 m² de CAO (§3). GaSdf utilise la surface mouillée pour le diamètre hydraulique, l’article emploie la surface d’échange.

Le modèle suppose un contre-courant adiabatique avec des entrées à 49,5 et 8,8 °C. Les auteurs signalent jusqu’à 5 % de pertes thermiques. Les propriétés constantes de l’eau à 40 et 20 °C sont des approximations de GaSdf. La conductivité de 15 W/(m·K) est une hypothèse pour le 316L, d’après la [fiche 1.4404 à 20 °C](https://swisssteel-group.com/content-media/documents/Data-Sheets/Stainless-Steel/1.4404_en.pdf#page=2). Elle ne provient pas d’une mesure sur la pièce imprimée.

## Résultats à 128³ points par cellule

| Débit froid (kg/h) | Re publié / calculé | Δp lue / calculée (Pa) | Q lue (W) | Q calculée à 8 et 25 kg/h chauds (W) |
|---:|---:|---:|---:|---:|
| 7,94 | 245 / 35,7 | 316 / 0,169 | 256–327 | 155 et 211 |
| 10,97 | 342 / 49,3 | 485 / 0,266 | 286–396 | 175 et 253 |
| 18,87 | 589 / 84,7 | 1 126 / 0,590 | 316–473 | 204 et 328 |
| 23,02 | 719 / 103,4 | 1 592 / 0,801 | 328–499 | 214 et 356 |

**À Reynolds imposés**, le modèle utilise les deux Re publiés pour calculer les coefficients convectifs. La conductance UA est divisée par la surface CAO pour comparer le coefficient global U à la figure 6. La moyenne sur les 49 points de 100 × (U calculé / U lu − 1) vaut +66,2 %. Chaque écart est positif. Cette comparaison conditionnelle court-circuite la conversion débit → Re.

**À débit imposé**, le modèle retrouve des Re froids environ sept fois plus faibles. Cela explique pourquoi le sens de l’écart thermique peut changer. Le débit chaud individuel est inconnu. Les calculs aux bornes de la plage de 8 à 25 kg/h donnent une comparaison de plages uniquement. Aucune erreur point par point sur Q n’est déduite.

La surface calculée vaut 0,04947 m² et le diamètre hydraulique 12,13 mm contre 11,3 mm publiés. À 256³ points, le biais de U vaut +66,3 %. Le raffinement de la cellule ne suffit donc pas à expliquer les écarts. Les tests vérifient la lecture des données et la cohérence du calcul, sans imposer un accord artificiel avec les essais.

## Quelle vitesse explique les Reynolds publiés ?

Les équations 5 et 7 donnent `Re = ṁ × d_h / (μ × A_c)`. La masse volumique s’élimine. Avec le diamètre publié de 11,3 mm et la viscosité de GaSdf à 20 °C (1,002 × 10⁻³ Pa·s), les quatre couples débit–Re impliquent une section de 100,3 à 101,5 mm².

- **Cœur périodique.** Sur 128 coupes normales à l’écoulement, la surface ouverte d’un circuit varie de 720 à 758 mm². Sa moyenne de 749 mm² retrouve la section utilisée par GaSdf. Même en repartant uniquement de l’équation 6 de l’article, on obtient `V = d_h × A / 4`, soit 139,8 cm³ par circuit. Réparti sur 200 mm, ce volume donne 699 mm² en moyenne. Cette estimation suppose que tout le volume est dans le cœur.
- **Température.** À partir de la puissance reçue côté froid, on estime la température moyenne par `T_entrée + Q / (2 ṁ c_p)` (équation 1). Entre 14,9 et 26,5 °C, en faisant varier uniquement la viscosité selon [IAPWS, équation 7 et tableau 5](https://iapws.org/public/documents/fKF3T/LiquidWater.pdf#page=8), les Re du cœur restent plus de cinq fois sous les valeurs publiées pour chacun des quatre débits.
- **Section circulaire de référence.** Un disque de diamètre 11,3 mm fait 100,3 mm². À 20 °C, cette convention retrouve les quatre Re à 1,3 % près. Elle est compatible avec les chiffres publiés, sans établir le calcul exact des auteurs. Un diamètre hydraulique ne fixe pas la section ouverte d’un gyroïde. Les auteurs mentionnent une viscosité dépendant de la température moyenne sans chiffrer la section dans l’équation 7.

## La pression reste inexpliquée

Les deux scénarios ci-dessous sont séparés. Ils conservent les corrélations de GaSdf et une longueur de 200 mm. Le premier utilise la référence circulaire de 11,3 mm pour la vitesse et le diamètre dans tout le calcul de pression. Le second conserve le cœur de GaSdf et applique le coefficient local de 2,5 à la vitesse dans un raccord de 6 mm. Ce diamètre intérieur est une hypothèse étayée par [Kruzel et al., §2](https://www.mdpi.com/1996-1073/18/1/134) sur un prototype de dimensions proches. Le §2.2 de Dutkowski qualifie les deux diamètres de 6 et 9 mm d’intérieurs.

| Débit froid (kg/h) | Re publié | Re circulaire | Δp circulaire (Pa) | Δp cœur + raccords (Pa) | Δp lue (Pa) |
|---:|---:|---:|---:|---:|---:|
| 7,94 | 245 | 248,0 | 4,06 | 7,78 | 316 |
| 10,97 | 342 | 342,7 | 7,03 | 14,79 | 485 |
| 18,87 | 589 | 589,4 | 18,07 | 43,57 | 1 126 |
| 23,02 | 719 | 719,1 | 25,70 | 64,76 | 1 592 |

Le rapport des vitesses raccord/cœur vaut 26,5. À coefficient égal, la contribution locale varie donc d’un facteur 702. Malgré cela, la pression mesurée reste 25 à 41 fois supérieure au second scénario. Attribuer tout le résidu après soustraction du cœur aux raccords demanderait un coefficient de 62 à 104 selon le débit. Ces valeurs ne servent pas à calibrer le modèle.

**Contrôle de la longueur.** En combinant les pressions de la figure 7 et les coefficients de la figure 8, on peut inverser l’équation 8 avec la vitesse circulaire, `L = 2 Δp d_h / (f ρ w²)`. On trouve environ 0,60 m aux quatre débits. Le corps mesure 0,20 m. L’article définit L comme la distance parcourue entre les prises de pression et ne la chiffre pas. Comme f dérive de Δp, ce contrôle vérifie la cohérence des conventions sans fournir une mesure indépendante de L. Les chiffres seuls contraignent le produit `L × w²`. Aucune longueur déduite ne remplace la longueur du modèle.

Avant de recalibrer le frottement, il faudrait obtenir la section et la température effectivement utilisées pour les Re, la longueur de l’équation 8 et le détail des passages entre les prises. Une mesure de pression sur le cœur seul permettrait d’isoler la contribution des extrémités. Le biais de +66,2 % sur U à Re imposés ne mesure pas l’erreur à débit égal.

## Comparaison indépendante du modèle périodique

Depuis la racine, `julia -t 3 --project=. validation/dutkowski_2025/periodic.jl`
reproduit [les résultats archivés](periodic.csv) dans `output/dutkowski_2025/periodic.csv`.
La géométrie et les propriétés reprennent les hypothèses ci-dessus. La simulation
utilise une cellule 24³, une vitesse de réseau de 0,014, 12 périodes de mise en
régime et 16 de mesure. Chaque débit donne un champ de vitesse TRT et une résolution
thermique TVD avec diffusivité moléculaire. Les six champs servent aux huit couples
de débits. Aucun coefficient n’est ajusté aux figures de l’article.

| Froid (kg/h) | Q lue (W) | Q périodique à 8 et 25 kg/h chauds (W) | Δp lue (Pa) | Δp cœur seul (Pa) |
|---:|---:|---:|---:|---:|
| 7,94 | 256–327 | 224 et 289 | 316 | 0,58 |
| 10,97 | 286–396 | 254 et 355 | 485 | 0,90 |
| 18,87 | 316–473 | 288 et 460 | 1 126 | 1,88 |
| 23,02 | 328–499 | 297 et 493 | 1 592 | 2,44 |

Les calculs aux bornes du débit chaud se rapprochent des extrêmes observés
par rapport au modèle 1D. Les débits chauds individuels restent inconnus.
Les pressions entre prises et celles du cœur périodique restent très éloignées.
Ce rapprochement thermique ne valide donc ni les pertes de charge ni le cas
de 5 kW, qui fonctionne à des Reynolds beaucoup plus élevés.
