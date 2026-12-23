# pwr-hot-channel-thermal-hydraulics-0d1d

Code thermohydraulique 0D/1D en C++17 pour le canal chaud d'un REP, couplé à la cinétique ponctuelle. Projet réalisé dans le cadre de la 3A à l'ENSEIRB-MATMECA, pour appliquer la méthode des volumes finis à un problème de thermohydraulique.

## Ce qui est modélisé

Le code suit un crayon combustible et le canal d'eau qui l'entoure, sur toute la hauteur du cœur (3,66 m découpés en 10 mailles). Le crayon dégage 65 kW avec un profil axial en cosinus.

Côté eau, un bilan d'énergie est écrit sur chaque maille (volumes finis, upwind, Euler implicite). L'eau entre à 290 °C et ressort vers 329 °C.

Côté crayon, l'échange eau-gaine est calculé avec Dittus-Boelter, la gaine et le jeu de façon analytique, et la pastille en volumes finis sur des anneaux. Le système obtenu est tridiagonal et résolu par l'algorithme de Thomas. Au point chaud, le centre de la pastille atteint environ 1310 °C.

La puissance est donnée par la cinétique ponctuelle à un groupe de précurseurs, en Euler implicite. La réactivité tient compte de l'effet Doppler et de la température du modérateur, calculées à partir des températures réelles du crayon et de l'eau à chaque pas de temps.

La marge à la crise d'ébullition est évaluée par le DNBR, avec la corrélation W-3. À puissance nominale, le DNBR minimum vaut 4,3.

## Scénarios

### Insertion de 0,1 β

La puissance fait un saut prompt d'environ +10 %, puis se stabilise autour de +4 % une fois que le combustible et l'eau ont chauffé.

![Insertion](insertion.png)

### Éjection de grappe (0,8 β)

La puissance est multipliée par 3 en 20 ms. L'effet Doppler la ramène aussitôt vers 1,3 fois la puissance nominale. Le DNBR descend à 1,31, au niveau de la limite de sûreté.

![Ejection](ejection.png)

### Perte de débit avec arrêt d'urgence

Le débit diminue selon l'inertie des pompes (divisé par 2 en 5 s) et l'arrêt d'urgence intervient à 1 s. Le DNBR minimum (4,06) est atteint juste avant la chute des barres, puis la marge remonte fortement.

![Perte de débit](perte_debit.png)

## Organisation

```
src/constantes.hpp     constantes physiques
src/canal.*            paramètres et canal d'eau
src/crayon.*           conduction dans la pastille
src/cinetique.*        cinétique ponctuelle et contre-réactions
src/thomas.*           solveur tridiagonal
src/couplage.*         couplage puissance / thermique et scénarios
src/dnbr.*             flux critique W-3 et DNBR
src/main.cpp           lance les trois scénarios
tests.cpp              tests de chaque fonction avec les valeurs attendues
plot/trace.py          tracé des scénarios
```

## Lancer le code

```bash
make
./run                   # écrit insertion.csv, ejection.csv, perte_debit.csv
python3 plot/trace.py   # trace les PNG (nécessite pandas et matplotlib)
make test
```

