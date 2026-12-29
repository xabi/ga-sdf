# UMAT élastique témoin pour CalculiX 2.23

La recette reprend le paquet `calculix-ccx` de la révision de nixpkgs
verrouillée dans `devenv.lock`. Elle ajoute [un patch](witness.patch) à
`umat.f` et installe `ccx-elastic-witness` dans une dérivation distincte.
Le matériau `ABAQUSWITNESS` emploie la matrice isotrope de l’UMAT exemple
livrée avec CCX, y compris le module de cisaillement G avec une déformation
de cisaillement d’ingénieur. Le patch instrumente uniquement ce matériau.
Les routines de plasticité proviennent du paquet amont.

## Construire et vérifier

Dans le shell de développement, depuis la racine du worktree, exécuter

```sh
mkdir -p tmp
nix-build validation/calculix/umat --max-jobs 1 --cores 4 -o tmp/ccx-elastic-witness
python3 validation/calculix/umat/check.py "$(command -v ccx)" \
  tmp/ccx-elastic-witness/bin/ccx-elastic-witness tmp/umat-validation
```

Conserver le lien `tmp/ccx-elastic-witness` dans ce worktree. Nix enregistre
ce lien comme racine indirecte pour le ramasse-miettes. Le test écrit les
entrées, journaux, fichiers DAT et historiques STA dans le dossier indiqué.

## Grandeurs contrôlées

Sur un C3D8 puis un C3D10, quatre étapes imposent des températures de 20,
70, 120 et 20 °C. Le module passe de 100 à 80 GPa entre les deux températures
extrêmes. Le point intermédiaire vérifie l’interpolation à 90 GPa. Les
valeurs constituent un jeu synthétique. Le module de Poisson vaut 0,25.

- La traction et le cisaillement sont pilotés en force. Les tests comparent
  tous les déplacements nodaux, les contraintes et les déformations aux
  points d’intégration avec le binaire standard et la carte `*ELASTIC`.
  La dilatation est désactivée sur le cas de cisaillement pur.
- Pour la dilatation, le déplacement axial est bloqué et les deux directions
  transversales sont libres. Avec α = 10⁻⁵ K⁻¹, les prédictions axiales
  sont σ = −E(T) α ΔT et ε mécanique = −α ΔT. La troisième variable d’état
  enregistre exactement la somme `STRAN(1)+DSTRAN(1)` reçue par l’UMAT.
  La quatrième enregistre le cisaillement d’ingénieur.
- Le calcul compte les incréments et cumule le temps depuis l’état précédent
  sur quatre étapes. Le troisième paramètre matériau active un essai de
  rejet contrôlé. Au-delà de 0,6 unité de temps, l’UMAT incrémente un
  marqueur de 12 345 dans l’état d’essai et demande `PNEWDT=0.5`. Le test
  exige un rejet et une reprise dans le STA, vérifie le compteur et le temps
  cumulé à chaque incrément accepté, et exige un marqueur nul à tous les
  points. Les mêmes cas passent aussi sans demande de réduction de pas.

## Résultat avec CCX 2.23

Les douze combinaisons passent. Chaque histoire ordinaire accepte quatre
incréments. Chacune des six histoires avec reprise refuse quatre essais
sur demande de l’UMAT et accepte huit demi-pas, avec deux itérations de
Newton au maximum par incrément accepté. Le compteur, le temps et le
marqueur restent corrects à chaque point d’intégration.

À 70 °C puis 120 °C, la dilatation axialement bloquée donne −45 puis
−80 MPa. La valeur de déformation axiale reçue par l’UMAT est −0,0005
puis −0,001, alors que le déplacement axial imposé reste nul. La
passerelle `ABAQUS` de CCX transmet donc la déformation mécanique dans
ce calcul en petites déformations. Cette étape vérifie la passerelle,
la tangente élastique et la gestion d’état.
