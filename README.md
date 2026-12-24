# pwr-hot-channel-thermal-hydraulics-0d1d

Code thermohydraulique 0D/1D en C++17 pour le canal chaud d'un REP, couplé à la cinétique ponctuelle. Projet réalisé dans le cadre de la 3A à l'ENSEIRB-MATMECA, pour appliquer la méthode des volumes finis à un problème de thermohydraulique.

## Ce qui est modélisé

Le code suit un crayon combustible et le canal d'eau qui l'entoure, sur toute la hauteur du cœur (3,66 m découpés en 10 mailles). Le crayon dégage 65 kW avec un profil axial en cosinus.

Côté eau, un bilan d'énergie est écrit sur chaque maille (volumes finis, upwind, Euler implicite). La masse volumique, la capacité thermique et l'enthalpie de l'eau sont calculées avec la formulation IAPWS-IF97 (région 1), à 155 bar. L'eau entre à 290 °C et ressort vers 327 °C.

Côté crayon, l'échange eau-gaine est calculé avec Dittus-Boelter, la gaine et le jeu de façon analytique, et la pastille en volumes finis sur des anneaux. Le système obtenu est tridiagonal et résolu par l'algorithme de Thomas. Au point chaud, le centre de la pastille atteint environ 1310 °C.

La puissance est donnée par la cinétique ponctuelle à 6 groupes de précurseurs (données de l'U-235), en Euler implicite. La réactivité tient compte de l'effet Doppler et de la température du modérateur, calculées à partir des températures réelles du crayon et de l'eau à chaque pas de temps.

La marge à la crise d'ébullition est évaluée par le DNBR, avec la corrélation W-3. À puissance nominale, le DNBR minimum vaut 4,9.

## Scénarios

Le code simule trois situations classiques des études de sûreté. Pour chacune, il calcule l'évolution de la puissance, des températures et du DNBR.

Le DNBR mesure la marge avant la crise d'ébullition : si le crayon chauffe trop l'eau qui le touche, une couche de vapeur se forme sur la gaine, la chaleur ne passe plus et la gaine peut être endommagée. Le DNBR est le rapport entre le flux de chaleur qui provoquerait cette crise et le flux réel. Plus il est grand, plus on est loin du danger ; la limite de sûreté est d'environ 1,3.

Les trois scénarios partent du même point : le cœur à puissance nominale, en régime permanent (fonction `etat_initial`). À chaque pas de temps, la fonction `pas_couple` enchaîne les calculs dans cet ordre : réactivité totale (réactivité imposée + contre-réactions), nouvelle puissance par la cinétique, température dans la pastille de chaque maille, puis température de l'eau dans le canal. Les contre-réactions sont calculées par rapport à l'état initial, pour que la réactivité soit nulle au départ.

### Insertion de 0,1 β

**La situation.** La réactivité mesure à quel point la réaction en chaîne a tendance à s'emballer (positive) ou à s'éteindre (négative). On l'exprime souvent en β, la fraction de neutrons « retardés » qui rend un réacteur pilotable. Ici, on ajoute une petite réactivité positive (0,1 β), comme lorsqu'on retire légèrement une barre de contrôle.

**La modélisation.** La réactivité imposée est un échelon : elle passe de 0 à 0,1 β à t = 0 et reste constante. Le transitoire est simulé sur 100 s avec un pas de temps de 0,01 s, par `transitoire_couple_csv`, qui écrit les résultats dans `insertion.csv`.

**Ce qu'on observe.** La puissance augmente d'abord d'environ 10 % presque instantanément (le « saut prompt »). Ensuite le combustible et l'eau chauffent, ce qui réduit naturellement la réactivité (effet Doppler et effet modérateur) : la puissance se stabilise autour de +4 %. C'est le comportement autorégulé attendu d'un REP.

![Insertion](insertion.png)

### Éjection de grappe (0,8 β)

**La situation.** Une grappe est un ensemble de barres de contrôle qui absorbent les neutrons. Si son mécanisme casse, la pression du circuit peut l'éjecter brutalement hors du cœur : une forte réactivité est ajoutée en une fraction de seconde. C'est l'accident de réactivité de référence des études de sûreté.

**La modélisation.** On utilise la même fonction que pour l'insertion, avec un échelon de 0,8 β à t = 0. L'éjection est donc supposée instantanée, ce qui est conservatif (une vraie éjection dure environ 0,1 s). Le pic de puissance ne dure que quelques millisecondes : le pas de temps est réduit à 0,001 s pour bien le capter, sur 10 s de simulation.

**Ce qu'on observe.** La puissance est multipliée par 3,2 en environ 20 ms. Le combustible chauffe aussitôt et l'effet Doppler casse le pic, puis la puissance se stabilise vers 1,3 fois la valeur nominale. Le DNBR descend à 1,48 au moment du pic, ce qui reste au-dessus de la limite de sûreté : c'est le moment le plus critique de l'accident.

![Ejection](ejection.png)

### Perte de débit avec arrêt d'urgence

**La situation.** Les pompes primaires font circuler l'eau qui refroidit le cœur. Si elles perdent leur alimentation électrique, elles ralentissent progressivement grâce à leur inertie (le débit est divisé par 2 en 5 s). Le refroidissement se dégrade alors que le crayon produit toujours autant de chaleur. La perte de débit déclenche l'arrêt d'urgence : les barres de contrôle tombent dans le cœur (ici à 1 s) et étouffent la réaction en chaîne.

**La modélisation.** La fonction `transitoire_perte_debit_csv` fait varier le débit à chaque pas de temps selon la loi de ralentissement des pompes : débit(t) = débit initial / (1 + t / τ), avec τ = 5 s. Pour cela, elle crée à chaque pas une copie des paramètres avec le nouveau débit, ce qui met aussi à jour le coefficient d'échange eau-gaine et le flux critique. L'arrêt d'urgence est modélisé par une réactivité de −5000 pcm (−0,05) appliquée d'un coup à t = 1 s. Simulation sur 10 s avec un pas de 0,01 s.

**Ce qu'on observe.** Pendant la première seconde, le débit baisse alors que la puissance est encore élevée : le DNBR diminue jusqu'à 4,6. Dès la chute des barres, la puissance s'effondre à environ 14 % puis continue de baisser, et la marge remonte fortement. Sans arrêt d'urgence, l'eau finirait par bouillir.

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
src/eau.*              propriétés de l'eau IAPWS-IF97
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

