# Flux de chaleur côté gaz : Bartz face à des mesures CH₄/O₂

**Bilan : sur un essai CH₄/O₂ à col rond, notre formule de Bartz donne `1,3` à `1,7` fois le flux
mesuré avec les constantes actuelles de l'aérospike, et `1,8` à `2,2` fois avec les propriétés
Cantera.** Cet écart ne se transpose pas directement à l'aérospike, dont le col est annulaire.
Le dimensionnement garde donc le flux nominal (`hot_gas_factor = 1`).

## Essai de référence

Chambre TUM à 7 injecteurs, GOX/GCH₄, refroidie à l'eau ([Perakis et al., 2017, tableau 1](https://www.epc.ed.tum.de/fileadmin/w00cgc/aer/Forschung/SFB_SS2017/15-Perakis.pdf)) :
`18,3 bar`, `O/F ≈ 2,65`, `0,291 kg/s`, chambre `Ø 30 mm`, col `Ø 19 mm`. Gaz injectés à
`259,4 K` (O₂) et `237,6 K` (CH₄) ([Zhang et al., 2017](https://www.epc.ed.tum.de/fileadmin/w00cgc/aer/Forschung/SFB_SS2017/04-Silong-Zhang.pdf)).

Le segment D cède de la chaleur à la tuyère par conduction dans le cuivre (Perakis, pages 10–11).
On compare donc le segment C seul, puis la puissance totale de D et de la tuyère.

| Propriétés des gaz dans Bartz | Segment C, calcul / mesure | D + tuyère, calcul / mesure |
|---|---:|---:|
| Constantes d'`AerospikeSpec` | `1,48–1,71` | `1,34–1,62` |
| `:bartz_empirical` | `1,44–1,66` | `1,32–1,59` |
| `:cantera` | `1,94–2,24` | `1,76–2,13` |

Pour les trois jeux, la température de chambre est celle de l'équilibre Cantera à l'état de
l'essai. `:cantera` et `:bartz_empirical` partagent aussi `cp` et `γ` ; les constantes de
l'aérospike changent en plus ces deux valeurs. L'écart ne vient donc pas de `μ` et `Pr` seuls.

## Hypothèses

- Paroi à `430 K` partout : approximation tirée de thermocouples placés `0,7` à `1 mm` sous la surface.
- Combustion idéale, ou `T₀ = η² T_c` avec `η = 0,945`. Cette efficacité sur `c*` est donnée par
  [Concio, 2019](https://www.pegasus-europe.org/wp-content/uploads/Student_Conference/papers/2019/Paper_Concio.pdf) ;
  on la retrouve avec `p_c A_t / ṁ = 1 783 m/s` et `c* = 1 888 m/s` à l'équilibre Cantera.
  L'appliquer à `T₀` est une hypothèse.
- Profil de tuyère approché par deux arcs en cosinus ; rayon de sortie supposé de `11,5` ou
  `14 mm`, donc surface de tuyère incertaine. Longueur `341 + 42 = 383 mm` (Perakis donne `382 mm`).
- Les plages du tableau couvrent les quatre combinaisons de ces deux températures et de ces deux
  rayons. Ce ne sont pas des bornes d'incertitude.
- Mélange parfait dans le calcul. Dans l'essai, le gaz proche de la paroi est sans doute plus froid.

## Effet sur l'aérospike

`AerospikeSpec(hot_gas_factor = f)` multiplie `h_g`, sans toucher à `T_aw` ni à `σ`, dans la marche
1D, les audits 2D, la carte 3D et la boucle de conception. Un facteur différent de `1` est affiché
comme cas de sensibilité ; un facteur inférieur à `1` donne toujours `feasible = false`.
Un facteur supérieur à `1` est plus sévère : il peut donner `feasible = true`.
Limite : la chaleur prise par le LOX dans la lèvre (`Q_ox_feed_W`, `Q_ox_torus_W`) n'est pas
recalculée par le dimensionnement 1D.

| Température maximale (2D, 20 bar) | Nominal | `f = 1/1,34` | `f = 1/1,62` |
|---|---:|---:|---:|
| Canaux, paroi rugueuse | `888 K` | `708 K` | `608 K` |
| Arête du col, rugueuse | `786 K` | `616 K` | `558 K` |
| Lèvre, rugueuse | `814 K` | `655 K` | `564 K` |
| Arête du col, lisse | `1 200 K` | `1 029 K` | `931 K` |
| Lèvre, lisse | `1 350 K` | `1 148 K` | `1 013 K` |

Ces valeurs corrigées sont une sensibilité, pas une marge démontrée. Il faudrait des mesures sur un
col annulaire. La carte 3D n'a pas été refaite.

Test : `test/test_hot_gas_reference.jl` (hors ligne).
