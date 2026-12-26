#ifndef QS_LEVELS_H
#define QS_LEVELS_H

#include "occupation.h"

typedef struct {
    int M, Emax;
    int *E;
    int *gE;
    int *sorted;
    int *nb;
} LevelSet;

LevelSet levels_create(int nmax);
void levels_destroy(LevelSet *ls);

double levels_gc_count(Stat s, const LevelSet *ls, double mu, double T);
double levels_gc_energy(Stat s, const LevelSet *ls, double mu, double T);

double levels_gc_mu(Stat s, const LevelSet *ls, int N, double T);

void levels_exact_bose(const LevelSet *ls, int N, double T, double *n0, double *U);

#endif
