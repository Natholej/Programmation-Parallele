// Simulateur de propagation d'une épidémie dans une population (grille 2D)
// (c) 2024 Vincent Loechner et ChatGPT
// Voir les #define au début du programme pour contrôler les paramètres de
// propagation

// Exemples d'utilisation :
// ./prop_ep
// utilise les paramètres par défaut [taille=12, nb_infectes_initial=3, nb_jours=10]
// affiche l'état de la propagation de l'épidémie au bout de 10 jours dans une
// grille de 12*12, avec 3 malades au début.
// [test de fonctionnement, temps d'exécution très petit]
//
// ./prop_ep 200 5 2000 >out1
// [taille=200, nb_infectes_initial=5, nb_jours=2000]
// affiche l'état de la propagation de l'épidémie au bout de 2000 jours dans une
// grille de 200*200, avec 5 malades au début.
// [temps d'exécution de référence (1), moins d'une seconde]
//
// ./prop_ep 743 5 2000 >out2
// [temps d'exécution de réf * 15 (2)]
//
// ./prop_ep 1999 5 2000 >out3
// [temps d'exécution de réf * 110 (3)]
//
// ./prop_ep 5000 10 2000 >out4
// [temps d'exécution de réf * ~800 (4)]
//
// ./prop_ep 5000 10 5000 >out5
// [temps d'exécution de réf * ~2000 (5)]


#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>
#include <time.h>
#include <mpi.h>
#include <omp.h>

// chances de tranmettre l'infection à la cellule voisine (5%)
#define PROBABILITE_INFECTION 0.05
// temps avant d'avoir une chance de guérison : 7 jours
#define DUREE_INFECTION 7
// chances de guérir une fois que DUREE_INFECTION jours sont passés (10%)
#define PROBABILITE_GUERISON 0.1
// et après guérison, on ne peut plus être infecté

// États possibles des cellules
#define SAIN 0
#define INFECTE 1
#define GUERI 2

// --------------------------------------------------------------------------
// générateur de nombres aléatoire basé sur rand_r

// rand() et random() sont nuls en parallèle (pas thread-safe et/ou bloquants)
// pour éviter les problèmes de parallélisation, j'utilise un tableau de
// seeds : une graine différente pour chaque cellule de la grille (x,y)
// (il est possible d'en utiliser moins, mais c'est plus simple comme ça :))
// Vous pouvez laisser ce code tel quel, quel que soit le nombre de threads
// OpenMP et le nombre de processus MPI (tous doivent appeler init_rand())
// ça fonctionnera bien si vous faites attention à transmettre les bons (x,y)

// variable globale pour ne pas s'embêter
unsigned *rand_seeds;

// initialisation du générateur de nombres aléatoires
void init_rand(int taille)
{
  // utiliser un nombre fixe ici pour générer la même séquence à chaque
  // exécution :
  unsigned seed_base = 42;
  // sinon, utiliser un truc comme ça :
  // int seed_base = time(NULL) + getpid();

  rand_seeds = malloc(taille * taille * sizeof(unsigned));
  for(int i=0; i<taille; i++)
    for (int j = 0; j < taille; j++)
      rand_seeds[i*taille+j] = seed_base + i*taille + j;
}

// tire un nombre aléatoire avec une probabilité passée en paramètre
// la fonction prend les coordonnées (x,y) en paramètre pour utiliser le
// seed spécifique de chaque cellule.
// renvoie True si tirage([0,1]) < proba.
int tire_alea(double proba, int x, int y, int taille)
{
  return (((double)rand_r(&(rand_seeds[x*taille+y])) / RAND_MAX) < proba);
}

// libère la mémoire
void free_rand()
{
  free(rand_seeds);
}

// --------------------------------------------------------------------------
// Fonctions utilitaires
// Inutile de les modifier.

// Afficher la grille (format texte simple)
void afficher_grille(int taille, int (*grille)[taille], int jour)
{
  printf("--------Jour %d-------\n", jour);
  for (int i = 0; i < taille; i++) {
    for (int j = 0; j < taille; j++) {
      printf("%d", grille[i][j]);
    }
    printf("\n");
  }
  printf("\n");
}

// Initialisation de la grille
void initialiser_grille(int taille, int (*grille)[taille], int nb_infectes)
{
  // Cellules saines
  for (int i = 0; i < taille; i++)
    for (int j = 0; j < taille; j++)
      grille[i][j] = SAIN;

  // Infecter quelques cellules au hasard
  for (int i = 0; i < nb_infectes; i++)
  {
    // un seul processus (celui qui calcule grille[0][0]) est supposé faire ça
    // car j'utilise le seed de (0,0).
    int x = rand_r(&(rand_seeds[0])) % taille;
    int y = rand_r(&(rand_seeds[0])) % taille;
    grille[x][y] = INFECTE;
  }
  #ifdef DEBUG
  // affiche la grille de départ
  afficher_grille(taille, grille, 0);
  #endif
}

// --------------------------------------------------------------------------
// Simulation de la propagation

// Calcul de la nouvelle valeur en x,y
int update_xy(int taille, int (*grille)[taille], int (*temps_infection)[taille],
              int x, int y)
{
  if (grille[x][y] == INFECTE)
  {
    // Gestion de la guérison
    temps_infection[x][y]++;
    if (temps_infection[x][y] >= DUREE_INFECTION &&
        tire_alea(PROBABILITE_GUERISON, x, y, taille))
    {
      return GUERI;
    }
  }
  else if (grille[x][y] == SAIN)
  {
    // Gestion de la propagation de l'épidémie

    // compte le nombre de voisins infectés
    int directions[4][2] = {{-1, 0}, {1, 0}, {0, -1}, {0, 1}};
    int voisins_infectes = 0;
    for (int d = 0; d < 4; d++)
    {
      int nx = x + directions[d][0];
      int ny = y + directions[d][1];
      // Vérifie que le voisin est dans la grille et est infecté
      if (nx >= 0 && nx < taille && ny >= 0 && ny < taille) {
        if (grille[nx][ny] == INFECTE) {
          voisins_infectes++;
        }
      }
    }
    // tente d'infecter la cellule (0 chance si voisins_infectes==0)
    if (tire_alea(PROBABILITE_INFECTION * voisins_infectes, x, y, taille)) {
      return INFECTE;
    }
  }
  // sinon, ne change pas l'état de cette cellule
  return grille[x][y];
}


// Fonction de simulation principale
// C'est cette fonction qui doit être parallélisée !
void *simuler_propagation(int taille, int (*grille)[taille], int nb_jours)
{
  // faire une copie pour calculer une nouvelle grille à chaque étape
  // équivalent à : int grille_copie[taille][taille], mais alloué dynamiquement,
  // et grille_copie est un pointeur :
  int (*grille_copie)[taille] = malloc(sizeof(int) * taille * taille);

  // pour gérer la guérison éventuelle
  // allocation idem. Calloc pour initialiser à 0.
  int (*temps_infection)[taille] = calloc(taille * taille, sizeof(int));

  // boucle de temps
  //#pragma omp parallel for
  for (int jour = 1; jour <= nb_jours; jour++)
  {
    // met à jour la copie de la grille   
    //#pragma omp parallel num_threads(4)
    //{
      /*
      int nbThreads = omp_get_num_threads();
      int threadnum = omp_get_thread_num(); // Identifiant du thread (0 à 3)
      int bloc_debut = (taille / nbThreads) * threadnum;    // Début du bloc
      int bloc_fin = (threadnum == nbThreads - 1) ? taille : bloc_debut + (taille / nbThreads);
      //*/
      //int y;
      #pragma omp parallel for
      for (int x = 0; x < taille; x++) {
          for (int y = 0; y < taille; y++) {
              grille_copie[x][y] = update_xy(taille, grille, temps_infection, x, y);
          }
      }
    //}
    

    // échange de grille et grille_copie pour le calcul du prochain jour :
    int (*tmp)[taille] = grille;
    grille = grille_copie;
    grille_copie = tmp;

    // Affichage de la grille pour le jour actuel si DEBUG est défini,
    // Compiler avec l'option -DDEBUG pour l'activer.
    // On peut aussi en afficher quelques-uns en décommentant la ligne if()
    #ifdef DEBUG
    // if(!(jour&0xF))
      afficher_grille(taille, grille, jour);
    #endif
  }
  free(grille_copie);
  free(temps_infection);

  return grille;
}


// --------------------------------------------------------------------------
// MAIN
int main(int argc, char **argv)
{
  // valeurs par défaut (si pas de paramètres)
  int taille = 12;
  int nb_infectes_initial = 3;
  int nb_jours = 10;

  if(argc == 4)
  {
    taille = atoi(argv[1]);
    nb_infectes_initial = atoi(argv[2]);
    nb_jours = atoi(argv[3]);
  }
  if((argc != 1 && argc != 4) || taille <= 0)
  {
    fprintf(stderr, "%s [taille_grille nb_infectes_initial nb_jours]\n",
            argv[0]);
    exit(1);
  }
  fprintf(stderr, "Calcul de la propagation\n[");
  fprintf(stderr, "taille=%d, ", taille);
  fprintf(stderr, "nb_infectes_initial=%d, ", nb_infectes_initial);
  fprintf(stderr, "nb_jours=%d", nb_jours);
  fprintf(stderr, "]\n");


  // équivalent à : int grille[taille][taille], mais alloué dynamiquement,
  // et grille est un pointeur.
  int (*grille)[taille] = malloc(taille * taille * sizeof(int));

  // Initialisation nombres aléatoires
  // attention, j'utilise rand_r pour être thread-safe, et un tableau de
  // seeds global alloué ici. Chaque cellule a son RNG privé.
  init_rand(taille);

  // initialise la grille
  initialiser_grille(taille, grille, nb_infectes_initial);

  // effectue la simulation
  double t0 = MPI_Wtime();
  grille = simuler_propagation(taille, grille, nb_jours);
  double t1 = MPI_Wtime();



  afficher_grille(taille, grille, nb_jours);
  free_rand();
  fprintf(stderr, "temps simulation : %lfs\n", t1 - t0);
  free(grille);
  return(0);
}
