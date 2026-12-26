# Présélection des cœurs gyroïdes de 5 kW

**Le premier candidat de la grille occupe 86,38 cm³** (diamètre 30 mm,
longueur 122,2 mm dont 96,056 mm actifs, pas 8 mm). La pression à chaud
laisse **407 Pa** sur le budget de 25 kPa. Cela représente une marge de
1,68 % par rapport à la perte du cœur chaud seul. Le volume exclut l’enveloppe,
les collecteurs et les raccords.

## Méthode et domaine

- Eau à 80 et 20 °C, 0,12 kg/s de chaque côté, contre-courant, paroi
  nominale de 1,2 mm à 167 W/(m·K). La cible est de 5 000 W après décote.
- Le pas varie de 8 à 20 mm et le rayon de 14 à 60 mm, par incréments de
  0,25 mm. On conserve les contraintes de géométrie du dimensionneur
  (diamètre ≥ 2,5 pas, porosité par fluide ≥ 0,22, diamètre hydraulique
  ≥ 2 mm, longueur active ≥ 1,5 pas). Le rapport longueur/diamètre est
  libre. La valeur de 1,6 du dimensionneur sert de point de départ à sa
  recherche locale. Le candidat ici atteint 4,07.
- Chaque pas est mesuré sur 128³ points. Pour chacune des 8 255 combinaisons
  admissibles, [search.jl](search.jl) trouve par dichotomie la première
  longueur par pas de 0,1 mm qui atteint la cible. Les deux coefficients de
  convection de la corrélation 1D sont multipliés séparément par 0,7 avant
  le calcul de la résistance globale et de l’efficacité–NTU. La conduction
  dans la paroi reste inchangée. Aucun résultat OpenFOAM n’entre dans la recherche.
- À pas et rayon fixés, les débits de cellule, les coefficients de convection
  et les pertes par cellule sont indépendants de la longueur dans ce modèle.
  Allonger la pièce augmente la puissance, les pertes et le volume. Une fois
  les longueurs minimales classées par volume, on peut donc exclure un couple
  entier dès qu’un circuit dépasse son budget. On s’arrête au premier succès.
  Cette énumération évite la dépendance au point de départ. Le minimum vaut
  uniquement sur cette grille et avec ces modèles.
- [flow.jl](flow.jl) recalcule chaque perte nécessaire par LBM périodique
  32³ au débit du candidat (TRT, Smagorinsky à cisaillement amélioré,
  vitesse de réseau 0,008, 16 traversées de mise en régime puis 16 de mesure).
  Le trajet chaud vaut la longueur totale, le trajet froid la longueur active
  augmentée du demi-rayon. À chaque perte du cœur on ajoute une seule fois
  le forfait collecteurs de 1,25 ρ v² avec la vitesse moyenne dans le passage.
  Les deux circuits doivent rester sous 25 kPa chacun.
- Les finalistes sont reconstruits à 0,6 puis 0,4 mm par voxel. On vérifie
  la continuité de chaque circuit et leur séparation aux deux résolutions.
  Un défaut de topologie ou une simulation manquante ou instable arrête le
  calcul pour examen.

## Résultats et sensibilité

Les sept couples qui permettraient un volume plus petit échouent tous à
chaud (26,40 à 33,69 kPa). Leur circuit froid n’a donc pas été simulé.
Les quatre cœurs ci-dessous ont un pas de 8 mm. Les trois derniers servent
à comparer les marges. La dernière colonne augmente de 20 % les pertes du
cœur chaud en gardant le même forfait collecteurs.

| Rayon (mm) | Longueur (mm) | Volume (cm³) | Puissance à 0,7 h (W) | Δp chaud (kPa) | Δp froid (kPa) | Δp chaud si +20 % (kPa) |
|---:|---:|---:|---:|---:|---:|---:|
| 15 | 122,2 | 86,38 | 5 004 | 24,59 | 19,60 | 29,43 |
| 15,5 | 119,7 | 90,35 | 5 002 | 20,95 | 17,17 | 25,07 |
| 16 | 117,4 | 94,42 | 5 003 | 18,15 | 14,64 | 21,71 |
| 17 | 113,1 | 102,69 | 5 002 | 13,63 | 10,87 | 16,31 |

À rayon 15 mm, les pertes du cœur seul valent 24 195 Pa à chaud et
19 217 Pa à froid. Les forfaits ajoutent respectivement 397 et 387 Pa.
Avec 10 % de pertes supplémentaires dans le cœur, le circuit chaud atteint
27,01 kPa, contre 23,01 kPa à 15,5 mm. Le rayon de **16 mm** coûte 8,04 cm³
de plus que le premier candidat et maintient les deux circuits sous 25 kPa
même avec +20 % (21,71 et 17,51 kPa). Ces scénarios testent la sensibilité
sans constituer des bornes d’erreur.

Sur le premier candidat, les facteurs 0,6 / 0,7 / 0,8 / 1 sur les deux
coefficients donnent 4 408 / 5 004 / 5 568 / 6 613 W. Le gain de convection
lié à la vitesse plus élevée explique pourquoi un cœur plus étroit et plus
long peut passer alors que le 141 cm³ échoue avec la même décote 1D.
Cette comparaison dépend du modèle. La grille LBM 32³ ne démontre pas la
convergence des pressions. Les effets de bord, la répartition des débits,
la rugosité et les pertes réelles des raccords restent à vérifier.

### Données pour la vérification indépendante

Pour le rayon de 15 mm, les débits de cellule chaud et froid valent
1,11802608 × 10⁻⁵ et 1,08845697 × 10⁻⁵ m³/s (Re 5 334 et 1 884).
La limite chaude correspond à **1 610,65 Pa par cellule** avec le forfait
actuel, contre 1 583,99 Pa simulés. Pour le rayon de 16 mm, les débits
valent 9,82640110 × 10⁻⁶ et 9,56651631 × 10⁻⁶ m³/s (Re 4 688 et 1 656).
Une vérification thermique instationnaire doit utiliser les coefficients
propres au candidat. Si la même décote est retenue pour cette vérification,
elle s’applique une fois aux nouveaux coefficients avant de recalculer la
puissance. Aucune CFD OpenFOAM sur ces candidats n’est incluse ici.

## Reproduction depuis la racine du dépôt

La première commande relit les [15 simulations archivées](flows.csv).
La seconde lance les tests de cette étude.

```sh
julia -t 4 --project=. validation/hx_volume/search.jl
julia -t 4 --project=. validation/hx_volume/test.jl
```

Pour recalculer les pressions aux mêmes points, puis refaire le classement
avec les nouvelles mesures, utiliser un fichier distinct.

```sh
julia -t 4 --project=. validation/hx_volume/flow.jl \
  8,14,hot 8,14.25,hot 8,14.5,hot 8,14.75,hot \
  8,15,hot 8,15,cold 8,15.5,hot 8,15.5,cold \
  8,16,hot 8,16,cold 8,17,hot 8,17,cold \
  8.25,14,hot 8.25,14.25,hot 8.5,14,hot > /tmp/gyroid-flows.csv
julia -t 4 --project=. validation/hx_volume/search.jl /tmp/gyroid-flows.csv
```
