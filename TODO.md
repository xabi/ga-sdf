# TODO — ga-sdf

## SDF manquants

- [ ] `sdf_voronoi` — cellules de Voronoï 3D
- [ ] `sdf_octet_truss` — treillis octet (structure lattice mécanique standard)
- [ ] Remplissage adaptatif — densité variable pilotée par un champ scalaire (gradient thermique, SDF du bord, etc.)

## CEM framework

- [ ] Étude paramétrique sur chaque problem du CEM framework — objectif : minimiser le nombre de paramètres exposés en déduisant le maximum depuis des données physiques précalculées (e.g. dimensions caractéristiques, débits, températures nominales → rayons, espacements, épaisseurs calculés automatiquement)
- [ ] Détection automatique des zones éligibles dans une pièce en cours de conception — analyser le volume SDF de la pièce pour identifier les sous-volumes suffisamment grands pour accueillir une solution CEM (lattice, canaux, remplissage) ; critères : volume local, épaisseur de paroi minimale, accessibilité entrée/sortie

## Démos

- [ ] Porter `bicone_full` vers un vrai spike — géométrie réaliste (profil aérodynamique, paroi d'épaisseur variable, entrée/sortie refroidissement correctes)

## Manifold

- [ ] Étudier une meilleure approximation du collecteur (manifold) — la sphère actuelle est trop grossière ; explorer des formes plus adaptées (e.g. dôme aplati, tore partiel, superellipsoïde)
