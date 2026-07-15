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

//AUTEUR : OLEJNICZAK Nathan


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
      // printf("%5d", grille[i][j]);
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
              int x, int y, int val_tire_alea)
{
  if (grille[x][y] == INFECTE)
  {
    // Gestion de la guérison
    temps_infection[x][y]++;
    if (temps_infection[x][y] >= DUREE_INFECTION &&
        tire_alea(PROBABILITE_GUERISON, val_tire_alea, y, taille))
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
      int bordure = val_tire_alea+directions[d][0];
      // Vérifie que le voisin est dans la grille et est infecté
      if (nx >= 0 && bordure < taille && ny >= 0 && ny < taille) {
        if (grille[nx][ny] == INFECTE) {
          voisins_infectes++;
        }
      }
    }
    // tente d'infecter la cellule (0 chance si voisins_infectes==0)
    if (tire_alea(PROBABILITE_INFECTION * voisins_infectes, val_tire_alea, y, taille)) {
      return INFECTE;
    }
  }

  // sinon, ne change pas l'état de cette cellule
  return grille[x][y];
}


// Fonction de simulation principale
// C'est cette fonction qui doit être parallélisée !
void *simuler_propagation(int taille, int (*grille)[taille], int nb_jours, int rank, int size)
{
  //////PREPARATION DES VARIABLES

  //Nombre de lignes par proc
  int ligne_par_proc = taille / size;
  int reste = taille % size;

  // Début et fin du domaine local pour ce rang
  int ligne_debut = rank * ligne_par_proc;

  int ligne_fin;
  //Si on est au dernier proc, on ajoute le reste
  if (rank==size-1){
    ligne_fin = ligne_debut + ligne_par_proc + reste;
  } else{
    ligne_fin = ligne_debut + ligne_par_proc;
  }
  int nb_lignes_locales = ligne_fin - ligne_debut;

  //On précise le nombre de bordures
  //2 bordures normalement, 1 si proc 0 ou size-1
  int nb_bordures = 2;
  if (rank == 0 || rank == size - 1) {
    nb_bordures = 1;
  }
  int taille_grille_locale = nb_lignes_locales + nb_bordures;

  // Indices locaux (indexation dans la grille locale)
  int debut_ligne_local = (rank > 0) ? 1 : 0;
  int fin_ligne_local = debut_ligne_local + nb_lignes_locales - 1;

  // Allocation des tableaux locaux
  int (*temps_infection_local)[taille] = calloc(taille_grille_locale * taille, sizeof(int));
  int (*local_grille_copie)[taille] = malloc(taille_grille_locale * taille * sizeof(int));
  int (*local_grille)[taille] = malloc(taille_grille_locale * taille * sizeof(int));

  // Préparation des Scatterv/Gatherv sur le rang 0
  int *sendcounts = NULL;
  int *displs = NULL;
  if (rank == 0) {
    sendcounts = malloc(size * sizeof(int));
    displs = malloc(size * sizeof(int));

    int offset = 0;
    for (int i = 0; i < size; i++) {
      int lignes_proc_i = ligne_par_proc;
      if (i == size - 1) {
          lignes_proc_i += reste;
      }
      sendcounts[i] = lignes_proc_i * taille;
      displs[i] = offset * taille;
      offset += lignes_proc_i;
    }
  }

  // Distribution initiale des données
  MPI_Scatterv(&grille[0][0], sendcounts, displs, MPI_INT,
               &local_grille[debut_ligne_local][0], nb_lignes_locales * taille, MPI_INT,
               0, MPI_COMM_WORLD);

  ////////////////


  ////////CALCUL DE LA GRILLE
  // Boucle de simulation dans le temps
  for (int jour = 1; jour <= nb_jours; jour++) {
    MPI_Request send_requests[2], recv_requests[2];
    int compteur = 0;

    //On envoie au rang du dessus le halo (si ce n'est pas le dernier)
    if (rank < size - 1) {
      MPI_Isend(&local_grille[fin_ligne_local][0], taille, MPI_INT, rank + 1, 0, MPI_COMM_WORLD, &send_requests[compteur]);
      MPI_Irecv(&local_grille[fin_ligne_local + 1][0], taille, MPI_INT, rank + 1, 1, MPI_COMM_WORLD, &recv_requests[compteur]);
      compteur++;
    }

    //On envoei au rang du dessous le halo (si ce n'est pas le premier)
    if (rank > 0) {
      MPI_Isend(&local_grille[debut_ligne_local][0], taille, MPI_INT, rank - 1, 1, MPI_COMM_WORLD, &send_requests[compteur]);
      MPI_Irecv(&local_grille[debut_ligne_local - 1][0], taille, MPI_INT, rank - 1, 0, MPI_COMM_WORLD, &recv_requests[compteur]);
      compteur++;
    }

    //On met à jour les lignes qui ne touchent pas le halo d'abord
    #pragma omp parallel for
    for (int x = debut_ligne_local + 1; x < fin_ligne_local; x++) {
      for (int y = 0; y < taille; y++) {
        local_grille_copie[x][y] = update_xy(taille, local_grille, temps_infection_local,
                                             x, y, ligne_debut + (x - debut_ligne_local));
      }
    }

    //On attend la fin des échanges entre les lignes qui ne poseront aucun problème
    if (compteur > 0) {
      MPI_Waitall(compteur, send_requests, MPI_STATUSES_IGNORE);
      MPI_Waitall(compteur, recv_requests, MPI_STATUSES_IGNORE);
    }

    //Puis on MàJ les lignes aux bords
    #pragma omp parallel for
    for (int y = 0; y < taille; y++) {
      local_grille_copie[debut_ligne_local][y] = update_xy(taille, local_grille, temps_infection_local,
                                                           debut_ligne_local, y, ligne_debut);
      local_grille_copie[fin_ligne_local][y] = update_xy(taille, local_grille, temps_infection_local,
                                                         fin_ligne_local, y, ligne_debut + (fin_ligne_local - debut_ligne_local));
    }

    // Échange des pointeurs (préparation pour le prochain jour)
    int (*tmp)[taille] = local_grille;
    local_grille = local_grille_copie;
    local_grille_copie = tmp;
  }
  /////////////////

  // Rassemblement final des données sur le rang 0
  MPI_Gatherv(&local_grille[debut_ligne_local][0], nb_lignes_locales * taille, MPI_INT,
              (rank == 0) ? &grille[0][0] : NULL, sendcounts, displs, MPI_INT,
              0, MPI_COMM_WORLD);

  // Libération des ressources allouées sur le rang 0
  if (rank == 0) {
    free(sendcounts);
    free(displs);
  }

  free(local_grille);
  free(local_grille_copie);
  free(temps_infection_local);

  return grille;
}




// --------------------------------------------------------------------------
// MAIN
int main(int argc, char **argv)
{
  MPI_Init(&argc, &argv);
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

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
    MPI_Finalize();
    exit(1);
  }
  if (rank==0){
    fprintf(stderr, "Calcul de la propagation\n[");
    fprintf(stderr, "taille=%d, ", taille);
    fprintf(stderr, "nb_infectes_initial=%d, ", nb_infectes_initial);
    fprintf(stderr, "nb_jours=%d", nb_jours);
    fprintf(stderr, "]\n");
  }


  // équivalent à : int grille[taille][taille], mais alloué dynamiquement,
  // et grille est un pointeur.
  int (*grille)[taille] = malloc(taille * taille * sizeof(int));

  // Initialisation nombres aléatoires
  // attention, j'utilise rand_r pour être thread-safe, et un tableau de
  // seeds global alloué ici. Chaque cellule a son RNG privé.
  init_rand(taille);

  if (rank == 0){
    // initialise la grille
    initialiser_grille(taille, grille, nb_infectes_initial);
  }
  MPI_Bcast(&(grille[0][0]), taille * taille, MPI_INT, 0, MPI_COMM_WORLD);

  // effectue la simulation
  double t0 = MPI_Wtime();
  grille = simuler_propagation(taille, grille, nb_jours, rank, size);
  double t1 = MPI_Wtime();

  // affichage de l'état final de la grille (à l'instant nb_jours)
  if (rank==0){
    afficher_grille(taille, grille, nb_jours);
    fprintf(stderr, "temps simulation : %lfs\n", t1-t0);
  }
  free(grille);
  free_rand();
  MPI_Finalize();
  return(0);
}