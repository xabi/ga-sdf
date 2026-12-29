# Bridage de la paroi du col par le reste de la pointe

La [tranche du col](THROAT.md) donne deux bornes, paroi libre ou bloquée. `throat_restraint.jl` calcule où se place la vraie pointe.

1. Conduction 3D sur un quart de la pointe voxelisée à 0,4 mm, conduits rugueux. Le CH₄ reçoit 999 kW, contre 997 kW dans le calcul 1D. Les six montants de retour portent le CH₄ réchauffé (470 K).
2. Modèle élastique C3D8I du même quart, symétrique en x = 0 et y = 0. Chaque bloc porte la part de métal et la température des voxels fins.
3. Déformation totale moyenne de la paroi au col, moins sa dilatation libre prise sur les voxels fins. L’écart est ce que le reste de la pointe impose. On l’ajoute à la déformation libre de la tranche C3D10.

```bash
CCX=/chemin/vers/ccx julia -t 8 --project=. validation/calculix/throat_restraint.jl       # ~15 min, écrit le CSV
CCX=/chemin/vers/ccx julia -t 1 --project=. validation/calculix/test_throat_restraint.jl
```

## Déformation imposée

`z = 3,875 ± 1,7 mm`, 4,5 mm de profondeur, blocs de 2 mm, 2 MPa de gaz au-dessus du col. [Tous les cas](throat_restraint.csv), en fractions.

| Zone | Circonférence | Méridien |
|---|---|---|
| Moyenne | −0,115 % | −0,009 % |
| Devant une baie | −0,09 % | −0,01 % |
| Devant une nervure | −0,14 à −0,15 % | 0 à −0,02 % |

Sur trois tailles de bloc et deux lois de raideur, la circonférence varie de ±0,01 % et le méridien de ±0,05 %. Bloquer la bride change moins de 0,002 %.

La déformation totale vient des blocs, la dilatation libre des voxels fins. Entre 2,4 et 1,6 mm, la circonférence imposée passe de −0,113 à −0,108 % : la taille des blocs surestime plutôt le bridage. À blocs infiniment fins, une prolongation linéaire donnerait environ −0,10 %. Le miroir du quart ignore le sens de l’hélice, mais les deux baies et les deux nervures, à des distances différentes des coupes, concordent à 0,01 %. La pression des gaz ajoute moins de 0,005 % en circonférence.

## Contrainte élastique dans la tranche, CuCrZr

[Résultats complets, avec le GRCop-42](throat_restraint_slice.csv). Le pic à 786 K est obtenu avec un film chaud ×1,15.

| Cas | Pic 724 K | Pic 786 K |
|---|---|---|
| Libre | 337 MPa, 0,39 % | 373 MPa, 0,45 % |
| Moyenne | 418 MPa, 0,49 % | 451 MPa, 0,55 % |
| Devant une nervure | 439 MPa, 0,51 % | 470 MPa, 0,57 % |
| Bloquée | 1 639 MPa, 1,84 % | 1 829 MPa, 2,11 % |

Avec −0,05 % de plus sur le méridien, la contrainte monte d’environ 30 MPa.

**La paroi est à 15–23 % du blocage complet le long des canaux et à environ 3 % en travers.** Elle est adossée à six baies vides, pas à un cœur massif. Elle plastifie quand même au premier allumage : la limite moyenne vaut 184 MPa à 721 K et 161 MPa à 785 K.

La courbe de fatigue moyenne du recueil EUROfusion donne environ 15 000 à 27 000 cycles, 17 000 à 724 K avec l’incertitude du méridien. Cet ordre de grandeur suppose des conduits rugueux et un métal qui n’a ni vieilli ni flué. La courbe est surtout établie sous 350 °C, alors que la peau est à 450–510 °C. Le CuCrZr ramollit à ces températures quand la durée cumulée se compte en heures : ne pas retenir ces cycles comme une durée de vie.

## Limites

Élastique : la peau plastifiée se déchargerait en partie. Canaux homogénéisés, raideur isotrope par bloc. Cisaillement entre circonférence et méridien négligé. Flexion locale de la paroi non transmise à la tranche. État établi, sans transitoire d’allumage. Conduits lisses non calculés.

## Contrôles

Tube chauffé uniformément : dilatation exacte à 0,3 %. Tube à peau chaude et cœur froid : allongement égal à la moyenne sur la section à 3 %. Le choix des lois de paroi, la soustraction et la projection sur la tranche ne sont pas couverts par ce test.
