# pwr-hot-channel-thermal-hydraulics-0d1d

Code thermohydraulique 0D/1D en C++ pour le canal chaud d'un REP, couplé à la cinétique ponctuelle. Projet réalisé dans le cadre de la 3A à l'ENSEIRB-MATMECA, pour appliquer la méthode des volumes finis à un problème de thermohydraulique.

Objectif final : conduction dans le crayon combustible, propriétés de l'eau IAPWS-IF97, cinétique à 6 groupes de précurseurs, DNBR (corrélation W-3) et transitoires de réactivité, avec des volumes finis sur maillage décalé. Le code est en cours de développement : la partie suivante décrit ce qui fonctionne déjà, et la liste en bas de page ce qui reste à faire.

## Ce qui est modélisé

Le code suit un crayon combustible et le canal d'eau qui l'entoure, sur toute la hauteur du cœur (3,66 m découpés en 10 mailles). Le crayon dégage 65 kW avec un profil axial en cosinus.

Côté eau, un bilan d'énergie est écrit sur chaque maille (volumes finis, upwind, Euler implicite). L'eau entre à 290 °C et ressort vers 329 °C.

Côté crayon, l'échange eau-gaine est calculé avec Dittus-Boelter, la gaine et le jeu de façon analytique, et la pastille en volumes finis sur des anneaux. Le système obtenu est tridiagonal et résolu par l'algorithme de Thomas. Au point chaud, le centre de la pastille atteint environ 1310 °C.

La puissance est donnée par la cinétique ponctuelle à un groupe de précurseurs, en Euler implicite (le schéma explicite diverge dès que le pas de temps augmente). La réactivité tient compte de l'effet Doppler et de la température du modérateur.

## Organisation

```
src/constantes.hpp     constantes physiques
src/canal.*            paramètres et canal d'eau
src/crayon.*           conduction dans la pastille
src/cinetique.*        cinétique ponctuelle et contre-réactions
src/thomas.*           solveur tridiagonal
src/couplage.*         liaison puissance / thermique
tests.cpp              tests de chaque fonction avec les valeurs attendues
trace.py               tracé des transitoires
```

## Lancer le code

```bash
make
./run
make test
python3 trace.py     # nécessite pandas et matplotlib
```
