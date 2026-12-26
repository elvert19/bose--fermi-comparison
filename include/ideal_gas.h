#ifndef QS_IDEAL_GAS_H
#define QS_IDEAL_GAS_H

#include "occupation.h"

double tc_gas(void);

double gas_moment(Stat s, double mu, double t, int p);

double solve_mu_gas(Stat s, double t);

double mu_mb(double t);

double u_gas(Stat s, double t);
double cv_gas(Stat s, double t);

double degeneracy(double t, int gs);

#endif
