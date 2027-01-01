# Pièce d’essai du col : paroi, canaux et nervures sont-ils imprimables ?

Deux morceaux du vrai col de l’aérospike, à imprimer côte à côte en CuCrZr :

| Pièce | Repère au dos | Paroi côté gaz | Canal | Métal entre canaux | Volume |
|---|---|---:|---:|---:|---:|
| `A_current` : moteur actuel | 1 rainure | `1,00 mm` | `1,30 mm` | `1,30 mm` | `26 cm³` |
| `B_wall_1mm` : option `:wall_1mm` | 2 rainures | `1,00 mm` | `1,08 mm` | `0,78 mm` | `26 cm³` |

Minima sur la pièce. **La paroi est la même dans les deux cas** : l’option resserre les
canaux et le métal qui les sépare. A sert de témoin. Si A sort bien et B non, l’option
est la première suspecte, sans preuve avec un seul exemplaire de chaque ; si A ne sort pas, le moteur actuel est à revoir aussi. Un atelier
annonce pour le cuivre `1 mm` de paroi et `2 mm` de canal au minimum (source dans
[THROAT_LOOP.md](../calculix/THROAT_LOOP.md#limites)) : les deux pièces sont sous cette
limite pour les canaux.

Chaque pièce est un secteur de `45°` haut de `26 mm` (`72 × 26 × 26 mm`) qui coupe 18 canaux.
Certains n’effleurent qu’une arête (`notch`) : il reste 16 vrais canaux à deux bouches dans A
et 17 dans B, listés dans [`channels.csv`](channels.csv). Trois canaux de A et deux de B
traversent tout le col.

**Les canaux sont presque couchés** : au plus plat, `6°` au-dessus du plateau pour A et `4°` pour
B. Leur voûte n’est pas soutenue ; c’est la première question à poser à l’imprimeur.

## Fabriquer les fichiers

```bash
julia -t auto --project=. examples/demo_aerospike_throat_coupon.jl
```

Le script écrit dans `output/throat_coupon/` un STL par pièce et un 3MF avec les deux, après
contrôle sur les voxels : une seule pièce, canaux séparés, chacun relié à l’extérieur,
aucun percement. Ce contrôle dit que la poudre a une sortie, pas qu’elle sortira. Géométrie lue dans les fonctions du moteur ; comparée au moteur complet à
`0,40 mm`, elle donne le même métal (moins de `0,01 %` des points en désaccord à plus de
`0,15 mm` d’une surface).

## À donner à l’imprimeur

- Matière : CuCrZr, avec la poudre, la machine et les réglages prévus pour le moteur.
- Unité : millimètre. **Garder l’orientation du fichier**, qui est celle du moteur. Ne pas
  changer l’échelle.
- **Ne pas réparer, boucher ni simplifier les canaux.** Aucun support dans les canaux.
- **Poudre** : l’atelier la retire selon sa propre procédure de sécurité pour le CuCrZr, et
  indique laquelle. Ne pas souffler les canaux à l’air libre.
- Le dessous se pose sur le plateau. Certains canaux y débouchent (`bottom`) : ils ne s’ouvrent
  qu’après la découpe, et le dépoudrage est à reprendre ensuite. Contrôler avant livraison
  qu’il ne reste pas de poudre. La découpe doit retirer le moins
  de métal possible, ou l’imprimeur ajoute sa surépaisseur sous la pièce.
- Livrer brut, sans polissage ni usinage des canaux. Indiquer le traitement thermique.

## Contrôler les pièces

Seulement sur des pièces dépoudrées par l’atelier. « Gauche » et « droite » : pièce posée comme
à l’impression, vue du côté gaz (face bombée).

1. **Passage** : ne tester que les canaux `tunnel` de [`channels.csv`](channels.csv). Le tableau
   donne leurs deux bouches : sur le dessus ou le dessous, distance depuis le bord gauche, le
   long de l’arc ; sur un côté, distance sous le dessus. Ce sont des repères à `0,5 mm` près pour
   trouver le canal, pas des cotes. Une bouche `(edge)` est entamée par une arête : la rendre
   étanche sur les deux faces, sinon noter le canal « non testable » en débit et en étanchéité. Faire couler de l’eau avec la même différence de pression entre les deux
   bouches. La comparaison reste qualitative : le diamètre change le long du trajet, donc deux
   canaux de même longueur n’ont pas le même débit prévu. Comparer chaque canal à son propre
   tracé nominal. Un fil souple aide à repérer un bouchon, mais **un fil qui bloque ne prouve rien** : les canaux
   sont courbes et rugueux. En cas de doute, radiographie ou sciage.
2. **Étanchéité** : boucher une bouche, mettre l’autre sous faible pression d’air dans l’eau
   et chercher des bulles sur la face côté gaz ou par un canal voisin.
3. **Cotes** : scier au milieu, dans le plan vertical qui passe entre les rainures (B) ou dans la
   rainure (A), polir, mesurer au microscope et comparer à [`section.csv`](section.csv). C’est
   la face polie qui doit tomber sur ce plan : décaler le trait de scie en conséquence. Ne pas
   polir ni nettoyer l’intérieur des canaux, qui sert à mesurer la rugosité.
4. **Forme et rugosité** : regarder le haut des canaux, où un affaissement est attendu. Sur les
   moitiés sciées, mesurer la rugosité du haut et du bas des canaux ouverts (profilomètre
   optique), séparément. Dire quelle grandeur est mesurée (`Ra`, `Sa`, `Rz`) : elle n’est pas
   directement les `15 µm` du modèle, qui sont une hauteur de grain équivalente.

`section.csv` donne ce que la coupe montre, relevé sur le maillage livré. Les trous sont
numérotés de haut en bas et `depth_mm` part du **dessus**, que la découpe du plateau n’enlève pas.
`hole_min_mm` et `hole_max_mm` sont la plus petite et la plus grande largeur du trou (la coupe est
en biais, il paraît ovale), `wall_mm` le métal jusqu’à la face côté gaz, `gap_mm` le métal
jusqu’au trou le plus proche, `next_hole`. Les trous entamés par une arête n’y sont pas.

La coupe ne passe pas par tous les points les plus minces : sur B, elle montre `0,81 mm` entre deux
canaux, alors que le minimum de la pièce est `0,78 mm`.

## Lire le résultat

Aucun seuil d’acceptation n’est démontré. À reporter dans le modèle : paroi, diamètre et métal
réels, rugosité des canaux (`15 µm` supposés). Une paroi plus épaisse ou un canal plus étroit
change la température et le débit de CH₄ : recalculer avec les cotes mesurées avant d’adopter
l’option.

L’essai ne dit rien de la tenue à chaud, de la fatigue ni de l’impression du moteur entier,
plus massif.
