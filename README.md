# Projet Programmation Parallèle M1 24-25

Projet scoloaire, consignes ci-dessous, note obtenue : 18/20

## Description générale

Il s'agira de paralléliser un code de simulation de la propagation d'une
épidémie, très simple : une ensemble de cellules est placé sur une grille 2D
de taille * taille, et chaque cellule peut avoir trois états. L'état SAIN
peut devenir INFECTE (par une cellule voisine), puis elle peut passer de
l'état INFECTE à l'état GUERI après un certain temps.

Le code de départ que vous devrez paralléliser vous est donné sur ce git.
Commencez par lire et comprendre le fonctionnement de ce code.

Utilisez le serveur discord (le lien d'inscription est sur la page moodle)
pour poser vos questions éventuelles.


## Parallélisation en OpenMP

Faites une parallélisation de ce code en OpenMP, en partageant simplement la
grille en blocs de taille fixe.

Vérifiez que vous obtenez les mêmes résultats.

Faites des mesures de performance pour vérifier que votre parallélisation est
efficace.


## Parallélisation en MPI

Il s'agira ensuite de paralléliser ce code en MPI *et OpenMP*
afin de pouvoir l'exécuter
sur un cluster, comme par exemple le cluster de VMs mis à votre disposition
(vmCalculParallelegrpx-y).

Vous écrirez un code MPI qui respecte les dépendances. Attention, à chaque pas
de temps (boucle sur jour dans le code), il est nécessaire de connaître l'état
des lignes voisines (au-dessus et en-dessous) de la ligne courante. Il faudra
donc effectuer des transmissions de lignes entre processus voisins s'ils
traitent des lignes différentes.

Attention également à la taille de la grille, si elle n'est pas un multiple du
nombre de processus, il faudra gérer les lignes supplémentaires de manière
intelligente.
Souvent, la manière la plus simple de l'écrire est la plus efficace !

Vérifiez la validité de votre code parallèle en comparant les fichiers de
sortie avec ceux obtenus par la version séquentielle. Vous pouvez faire cela
sur votre machine personnelle ou sur un ordinateur de l'université.

Puis faites des mesures de performance sur le cluster de VMs et commentez.

**Note 1.**
Pour lancer votre programme utilisant MPI *et* OpenMP sur le cluster de VMs,
vous utiliserez l'option suivante, qui lance un
processus MPI par noeud *et* OpenMP utilisera les différents coeurs
disponibles sur le noeud : `mpirun --map-by ppr:1:node`.
Si vous n'utilisez pas cette otion, MPI prendra tous les coeurs en lançant
plusieurs processus par noeud, et OpenMP sera inutilisé.

**Note 2.**
Évitez d'utiliser le cluster pour *développer* votre code parallèle. Il est
réservé aux mesures de performances. Vérifiez qu'il n'est pas utilisé par
quelqu'un d'autre avant de lancer vos mesures.

**Note 3.**
Temps de référence que j'ai obtenu pour le test [5000 10 2000]
(test (4), voir le code source) :

- séquentiel : 248s
- OpenMP sur 4 coeurs : 65s
- MPI+OpenMP sur 30*4 coeurs : 5.1s

## Rapport et instructions de dépôt

Vous écrirez un rapport de quelques pages (5 max) présentant votre méthode de
parallélisation de ce code, les éventuelles difficultés que vous avez
rencontrées, et vos mesures de performances.

Vous déposerez les deux fichiers : code source (`prop_ep_par.c`) et rapport
(`rapport.pdf`) sur moodle, **sans faire d'archive**.

Ne faites qu'un seul dépôt par binôme.
N'oubliez pas d'indiquer les noms des deux participants au projet dans le
rapport et dans le code source.


## Barême

* 5/20 : bon fonctionnement de votre solution parallèle (OpenMP+MPI).
* 5/20 : performance de votre solution, si elle fonctionne bien sûr !
* 5/20 : élégance et simplicité de votre solution.
Pour référence, le diff entre mon corrigé MPI+OpenMP et la version d'origine
est d'environ 100 lignes (y compris le main(), et je ne suis pas avare en
sauts de lignes et indentation).
* 5/20 : rapport et mesures de performance.
