#ifndef QS_METROPOLIS_H
#define QS_METROPOLIS_H

#include "levels.h"
#include "occupation.h"
#include "rng.h"

typedef struct { double n0, U; } McOut;

McOut mc_run(Stat s, const LevelSet *ls, int N, double T, int neq, int nmeas, Rng *rng, double *occE);

#endif
