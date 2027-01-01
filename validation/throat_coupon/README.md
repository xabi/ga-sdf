# Pièce d’essai du col : paroi, canaux et nervures sont-ils imprimables ?

Deux morceaux du vrai col de l’aérospike, à imprimer côte à côte en CuCrZr :

| Pièce | Repère au dos | Paroi côté gaz | Canal | Métal entre canaux | Volume |
|---|---|---:|---:|---:|---:|
| `A_current` : moteur actuel | 1 rainure | `1,00 mm` | `1,30 mm` | `1,30 mm` | `26 cm³` |
| `B_wall_1mm` : option `:wall_1mm` | 2 rainures | `1,00 mm` | `1,08 mm` | `0,78 mm` | `26 cm³` |

Minima sur la pièce. **La paroi est la même dans les deux cas** : l’option resserre les
canaux et le métal qui les sépare. A sert de témoin. Si A sort bien et B non, seule
l’option est en cause ; si A ne sort pas, le moteur actuel est à revoir aussi. Un atelier
annonce pour le cuivre `1 mm` de paroi et `2 mm` de canal au minimum (source dans
[THROAT_LOOP.md](../calculix/THROAT_LOOP.md#limites)) : les deux pièces sont sous cette
limite pour les canaux.

Chaque pièce est un secteur de `45°` haut de `26 mm` (`72 × 26 × 26 mm`) avec 18 canaux
ouverts sur les faces coupées. Trois canaux de A et deux de B traversent tout le col.

## Fabriquer les fichiers

```bash
julia -t auto --project=. examples/demo_aerospike_throat_coupon.jl
```

Le script écrit dans `output/throat_coupon/` un STL par pièce et un 3MF avec les deux, après
contrôle sur les voxels : une seule pièce, canaux séparés et ouverts, aucune poudre enfermée,
aucun percement. Géométrie lue dans les fonctions du moteur ; comparée au moteur complet à
`0,40 mm`, elle donne le même métal (moins de `0,01 %` des points en désaccord à plus de
`0,15 mm` d’une surface).

## À donner à l’imprimeur

- Matière : CuCrZr, avec la poudre, la machine et les réglages prévus pour le moteur.
- Unité : millimètre. **Garder l’orientation du fichier**, qui est celle du moteur. Ne pas
  changer l’échelle.
- **Ne pas réparer, boucher ni simplifier les canaux.** Aucun support dans les canaux.
- Le dessous se pose sur le plateau. Certains canaux y débouchent : ils ne s’ouvrent qu’après
  la découpe, et la poudre est à souffler de nouveau ensuite. La découpe doit retirer le moins
  de métal possible, ou l’imprimeur ajoute sa surépaisseur sous la pièce.
- Livrer brut, sans polissage ni usinage des canaux. Indiquer le traitement thermique.

## Contrôler les pièces

1. **Passage** : souffler de l’air, puis passer un fil fin dans chaque canal. Noter les canaux
   bouchés. Comparer le débit d’eau des canaux de même longueur sous la même pression.
2. **Étanchéité** : boucher une extrémité, mettre l’autre sous faible pression d’air dans l’eau
   et chercher des bulles sur la face côté gaz ou par un canal voisin.
3. **Cotes** : scier au milieu, dans le plan vertical qui passe entre les rainures (B) ou dans la
   rainure (A), polir, mesurer au microscope et comparer à [`section.csv`](section.csv).
   `height_mm` est la hauteur de l’axe du canal au-dessus du plateau.
4. **Forme** : regarder le haut des canaux. Au col ils sont presque horizontaux (`13` à `17°`) et leur
   voûte n’est pas soutenue : c’est là qu’un affaissement est attendu.

La paroi se lit directement sur la coupe. `bore_mm` est le diamètre mesuré vers la paroi, et
`rib_mm` le métal mesuré perpendiculairement au canal, vers le voisin le plus proche : la coupe étant
légèrement en biais, canal et métal y paraissent plus larges dans le sens de la paroi
(`/ sin(helix_deg)`, soit `3` à `5 %` au col).

## Lire le résultat

Aucun seuil d’acceptation n’est démontré. À reporter dans le modèle : paroi, diamètre et métal
réels, rugosité des canaux (`15 µm` supposés). Une paroi plus épaisse ou un canal plus étroit
change la température et le débit de CH₄ : recalculer avec les cotes mesurées avant d’adopter
l’option.

L’essai ne dit rien de la tenue à chaud, de la fatigue ni de l’impression du moteur entier,
plus massif.
