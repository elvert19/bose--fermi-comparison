#include "harness.h"
#include "suites.h"
#include "levels.h"
#include "metropolis.h"
#include "occupation.h"
#include "rng.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

void test_metropolis(void)
{
    {
        const int N = 100;
        const double T = 30.0;
        LevelSet ss = levels_create(14);
        double *occE = malloc((ss.Emax + 1) * sizeof(double));
        Rng rng; rng_seed(&rng, 2024);
        for (int k = 0; k < 3; k++) {
            double muk = levels_gc_mu((Stat)k, &ss, N, T);
            McOut r = mc_run((Stat)k, &ss, N, T, 3000, 60000, &rng, occE);
            double ugc = levels_gc_energy((Stat)k, &ss, muk, T) / N;
            char label[96];
            if (k == BE) {
                double n0x, Ux;
                levels_exact_bose(&ss, N, T, &n0x, &Ux);
                snprintf(label, sizeof label, "MC vs EXACT canonical U/N, BE, N=100, T=30");
                check(label, fabs(r.U / Ux - 1.0) < 0.015, r.U / N, Ux / N);
                snprintf(label, sizeof label, "MC vs EXACT canonical n0, BE, N=100, T=30");
                check(label, fabs(r.n0 / n0x - 1.0) < 0.10, r.n0, n0x);
                levels_exact_bose(&ss, N, 20.0, &n0x, &Ux);
                McOut r2 = mc_run(BE, &ss, N, 20.0, 3000, 100000, &rng, occE);
                snprintf(label, sizeof label, "MC vs EXACT canonical U/N, BE, N=100, T=20");
                check(label, fabs(r2.U / Ux - 1.0) < 0.015, r2.U / N, Ux / N);
                snprintf(label, sizeof label, "MC vs EXACT canonical n0, BE, N=100, T=20");
                check(label, fabs(r2.n0 / n0x - 1.0) < 0.10, r2.n0, n0x);
            } else {
                snprintf(label, sizeof label, "MC vs grand-canonical U/N, %s, N=100, T=30", stat_name[k]);
                check(label, fabs(r.U / N / ugc - 1.0) < 0.04, r.U / N, ugc);
            }
        }
        double fdmu = levels_gc_mu(FD, &ss, N, 5.0);
        McOut r = mc_run(FD, &ss, N, 5.0, 2000, 10000, &rng, occE);
        double n0gc = occ_x(FD, (ss.E[ss.sorted[0]] - fdmu) / 5.0);
        check("FD ground state filled at T=5 (n0 -> 1, MC vs GC)", r.n0 > 0.97 && fabs(r.n0 - n0gc) < 0.03, r.n0, n0gc);
        r = mc_run(BE, &ss, N, 4.0, 2000, 10000, &rng, occE);
        check("BE at T=4: ground state holds most particles (BEC)", r.n0 > 0.8 * N, r.n0, (double)N);
        free(occE);
        levels_destroy(&ss);
    }
}
