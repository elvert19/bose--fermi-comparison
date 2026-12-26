#ifndef QS_POISSON_H
#define QS_POISSON_H

#include "pn_junction.h"

typedef struct {
    int n, iters;
    double *x, *phi, *E, *nn, *pp, *Ec, *Ev;
    double Emax;
    double Emax_dep;
    double resid;
    double neutrality;
    double Vbi;
} PoissonSol;

int poisson_fd(const JunctionCfg *c, const JunctionEq *q, PoissonSol *out);
void poisson_free(PoissonSol *s);

double poisson_phi_at_junction(const PoissonSol *ps, double *E0);

#endif
