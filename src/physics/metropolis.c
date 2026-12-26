#include "metropolis.h"
#include <math.h>
#include <stdlib.h>

McOut mc_run(Stat s, const LevelSet *ss, int N, double T, int neq, int nmeas, Rng *rng, double *occE)
{
    int M = ss->M;
    int *st = malloc(N * sizeof(int));
    int *occ = calloc(M, sizeof(int));
    double *acc = calloc(ss->Emax + 1, sizeof(double));
    double Etot = 0.0, n0sum = 0.0, Usum = 0.0;

    for (int p = 0; p < N; p++) {

        st[p] = ss->sorted[p];
        occ[st[p]]++;
        Etot += ss->E[st[p]];
    }
    for (int sweep = 0; sweep < neq + nmeas; sweep++) {
        for (int k = 0; k < N; k++) {
            int p = rng_below(rng, N), a = st[p], b;

            if (rng_u01(rng) < 0.5) b = rng_below(rng, M);
            else { b = ss->nb[6 * a + rng_below(rng, 6)]; if (b < 0) continue; }
            if (b == a) continue;
            if (s == FD && occ[b]) continue;
            double dE = ss->E[b] - ss->E[a];

            double w = exp(-dE / T);
            if (s == BE) w *= (double)(occ[b] + 1) / occ[a];
            if (w >= 1.0 || rng_u01(rng) < w) {
                occ[a]--; occ[b]++; st[p] = b; Etot += dE;
            }
        }
        if (sweep >= neq) {
            for (int p = 0; p < N; p++) acc[ss->E[st[p]]] += 1.0;
            n0sum += occ[ss->sorted[0]];
            Usum += Etot;
        }
    }
    for (int e = 0; e <= ss->Emax; e++) occE[e] = ss->gE[e] ? acc[e] / ((double)nmeas * ss->gE[e]) : 0.0;
    McOut out = { n0sum / nmeas, Usum / nmeas };
    free(st); free(occ); free(acc);
    return out;
}
