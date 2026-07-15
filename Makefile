CC=mpicc
CFLAGS=-O3 -march=native -Wall -fopenmp
LDFLAGS=$(CFLAGS)

all: prop_ep_omp prop_ep_og prop_ep_omp_mpi

