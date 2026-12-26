# Contrôle indépendant du cœur de 141 cm³

## Faces coïncidentes et raffinement local

Le calcul courant emploie une grille de fond 32³ avec trois niveaux de
raffinement, soit 31,25 µm près de la paroi et 402 344 cellules. Les
2 682 faces de chaque bord périodique ont chacune un vis-à-vis exact.
Après translation de 8 mm, le plus grand écart entre sommets homologues
est inférieur à 10⁻¹⁸ m. Le décalage local commun des deux faces par
rapport aux plans nominaux atteint 2,15 µm.

Les [contrôles sur ce maillage](checks_c32_L3.csv) distinguent le bilan
fondé sur la vitesse volumique et celui fondé sur le débit aux faces.
Les colonnes d’écart du tableau donnent les valeurs absolues.

| Cas | Δp cellule (Pa) | h paroi (W/m²/K) | Bilan volumique | Bilan aux faces | Variation de Δp | Variation de h |
|---|---:|---:|---:|---:|---:|---:|
| Laminaire | 0,4065 | 2 261 | 0,652 % | < 0,000001 % | 0,0005 % | 0,0046 % |
| SST froid | 221,62 | 13 725 | 0,477 % | 0,0021 % | 6,59 % | 0,74 % |
| SST chaud | 252,83 | 18 516 | 0,445 % | 0,00053 % | 19,94 % | 10,73 % |

Le bilan aux faces se ferme sur les trois essais. En laminaire, le débit
aux faces reste inférieur de 0,652 % à la cible, au-delà du seuil de 0,5 %,
alors que le débit calculé avec U est à la cible. Les deux SST dépassent
la limite de variation de pression et les maxima de y⁺ atteignent 2,61 au
froid et 5,46 au chaud. La variation de h à chaud dépasse aussi le seuil.
Aucune puissance de dimensionnement n’est retenue sur cette base.

## Comparaison avec les anciens essais à 64³

Sur le maillage à 130 142 cellules et faces `cyclicAMI`, seul le cas
laminaire passe les seuils exploratoires. Les [mesures relues](checks_n64.csv)
portent sur les deux dernières sauvegardes de chaque cas. Les Δp et h sont
ceux de la dernière sauvegarde, sans extrapolation au circuit.

| Cas | Δp cellule (Pa) | h paroi (W/m²/K) | Écart du bilan volumique | Variation de Δp | Variation de h |
|---|---:|---:|---:|---:|---:|
| Laminaire, Re 81 | 0,410 | 2 302 | 0,63 % | 0,025 % | 0,036 % |
| SST froid, Re 860 | 213,48 | 11 191 | 6,62 % | 1,96 % | 4,00 % |
| SST chaud, Re 2 435 | 166,45 | 15 575 | 4,92 % | 34,61 % | 0,32 % |

Les maxima de y⁺ atteignent 3,59 au froid et 7,47 au chaud. On ne retient
aucune puissance de dimensionnement à partir de ces deux essais. La
variation entre itérations SIMPLE ne mesure pas une oscillation physique.

Sur l’essai séparé `test_48_L1_sst_cold` avec faces `cyclic` coïncidentes,
les flux reconstruits sur les deux faces z sont opposés à la précision des
fichiers. Le flux de paroi vaut 0,165348 W, contre 0,165862 W pour la source
volumique et 0,165359 W d’après le débit de sortie. Les écarts respectifs
sont de 0,31 % et 0,0061 %. Cet essai exploratoire change aussi le maillage.
Il reste une seule sauvegarde, avec y⁺ maximal de 5,94. On ne peut pas
attribuer au seul raccord la différence avec le calcul précédent.

## Utilisation

Depuis la racine du dépôt, ces commandes relisent les sorties ASCII
reconstruites par le calcul OpenFOAM. Elles ne lancent ni Docker ni le solveur.

```sh
scripts=validation/openfoam/gyroid
cases=output/openfoam/gyroid_141cm3
python3 -B "$scripts/test_check_141cm3.py"
python3 -B "$scripts/check_141cm3.py" mesh "$cases/mesh_c32_L3"
python3 -B "$scripts/check_141cm3.py" --flow-only laminar "$cases/c32_L3_lam_re81"
python3 -B "$scripts/check_141cm3.py" laminar "$cases/c32_L3_lam_re81"
python3 -B "$scripts/check_141cm3.py" cold "$cases/c32_L3_sst_cold"
python3 -B "$scripts/check_141cm3.py" hot "$cases/c32_L3_sst_hot"
```

Le contrôle renvoie une ligne CSV. Un code de sortie 1 signale un critère
dépassé et la colonne `failed` énumère les écarts. Un code 2 signale des
données manquantes ou invalides. Ces critères servent au tri des essais.
Ils ne mesurent pas l’erreur de modèle ou de discrétisation.
L’option `--flow-only` lit uniquement l’hydraulique et ne donne aucun
verdict sur la thermique. La colonne `drift` distingue le contrôle de deux
sauvegardes d’un calcul où une seule est disponible.

## Conventions

Les [cibles](targets_141cm3.csv) viennent de `operating_point`, avec un pas
de 8 mm et un diamètre hydraulique de 3,3974 mm. Le cas laminaire reprend
l’eau à 80 °C et un trentième du débit chaud. À gradient de paroi de 1 K/m,
la puissance imposée vaut 5,552 mW par cellule en laminaire, 166,55 mW au
chaud et 165,95 mW au froid aux débits nominaux. Ces valeurs servent à
vérifier le transport périodique. La puissance en kW du cœur résulte du
modèle d’échangeur.

Pour chaque cellule de volume V, le déficit est θ = z − T lorsque T possède
un saut périodique de +0,008 K. Le contrôle utilise les sommes signées
D = Σ u_z V et B = Σ u_z θ V, y compris les reflux. Il calcule le débit
D/L, le déficit moyen B/D et le terme source ρ cp D pour le gradient
unitaire. Le flux de paroi provient indépendamment de l’intégrale du
gradient normal de T sur `gyroidWall`, multipliée par la conductivité
moléculaire pour une viscosité turbulente nulle à la paroi. Le contrôle
utilise ce flux mesuré pour h. La perte de charge positive par cellule
vaut ρ L fois l’accélération de forçage.

On somme directement les valeurs de `phi` des faces z reconstruites. Cela
inclut les faces périodiques réparties entre processus. Pour le second
bilan, `source_phi_W` vaut ρ cp L Σφ sur zMax. Les deux erreurs de bilan
sont signées, positives si la paroi fournit moins que la source.

Au dernier état, on reconstruit aussi Dᵢ, somme des débits sortants de
chaque cellule à partir de `owner`, `neighbour` et des six faces périodiques.
La paroi est imperméable. La colonne `T_defect_l1` donne Σ|Tᵢ Dᵢ| divisé
par L Σφ sur zMax. Elle vaut 0,356 % au froid et 0,166 % au chaud à 64³.
Cette mesure porte uniquement sur le défaut de continuité pondéré localement.
Elle ne couvre ni l’interpolation du scalaire entre faces ni le flux
diffusif discret.

## Seuils exploratoires

- Le maillage doit passer `checkMesh`. Pour les raccords `cyclic`, on vérifie
  les sommets homologues après translation et inversion du sens de parcours
  de chaque face. Pour les anciens raccords `cyclicAMI` non coïncidents, on
  contrôle la distance au plan. La tolérance géométrique vaut 10⁻⁶ L.
  Les écarts relatifs d’aire mouillée et de porosité doivent rester sous 1 %.
- Les débits volumiques calculés par intégration de la vitesse et sur
  chacune des faces z doivent être à moins de 0,5 % de la cible. La somme
  algébrique des flux sortants aux deux faces doit rester sous 0,1 % du débit.
- L’écart entre source et paroi, après retrait du stockage éventuel, doit
  rester sous 1 % de la source. Sur les champs stationnaires, on applique
  ce critère aux deux bilans. Pour le SST, on vise un maximum de y⁺ ≤ 1.
- Sur les deux dernières sauvegardes SIMPLE, on vise moins de 2 % de
  variation de Δp et h. Ce contrôle compare deux états et ne prouve pas
  la stationnarité. Une seule sauvegarde laisse la dérive indéterminée.

Pour comparer deux fenêtres de même durée, remplacer le chemin du cas par
un CSV de deux lignes de moyennes temporelles en SI, dans l’ordre
chronologique. Les colonnes sont `volume,area,int_uz,int_uz_theta,wall_W,acceleration,storage_W,z_min,z_max,y_plus_max`.
Le stockage est la variation de l’intégrale de ρ cp θ divisée par la durée
de la fenêtre. Il vaut zéro en stationnaire. La colonne y⁺ contient le
maximum de la fenêtre et peut rester vide en laminaire.

## Raccord au modèle global

La première commande régénère les cibles pour comparaison. La seconde
utilise les deux Δp par cellule en Pa et les deux h en W/(m² K) validés,
dans l’ordre chaud puis froid. Elle réutilise la même fonction
`performance` que les comparaisons LBM et WaterLily, collecteurs compris.

```sh
julia --project=. "$scripts/performance_141cm3.jl" --targets | diff -u "$scripts/targets_141cm3.csv" -
julia --project=. "$scripts/performance_141cm3.jl" "$dp_hot" "$dp_cold" "$h_hot" "$h_cold"
```
