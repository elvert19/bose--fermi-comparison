#include "report.h"
#include "levels.h"
#include "metropolis.h"
#include "occupation.h"
#include <math.h>
#include <stdlib.h>

void report_mc(const ReportCtx *ctx, int N, double T, int nmax)
{
    printf("\n[6] Monte Carlo: N=%d indistinguishable particles, T=%.3g E1, %d^3 box states\n", N, T, nmax);
    LevelSet ss = levels_create(nmax);
    double *occE[3], mu[3];
    McOut res[3];
    for (int s = 0; s < 3; s++) {
        occE[s] = malloc((ss.Emax + 1) * sizeof(double));
        mu[s] = levels_gc_mu((Stat)s, &ss, N, T);
        res[s] = mc_run((Stat)s, &ss, N, T, 5000, 100000, ctx->rng, occE[s]);
    }
    FILE *f = report_open(ctx, "mc_occupation.csv");
    fprintf(f, "E,g,MC_FD,GC_FD,MC_BE,GC_BE,MC_MB,GC_MB\n");
    for (int e = 0; e <= ss.Emax; e++) {
        if (!ss.gE[e]) continue;
        fprintf(f, "%d,%d", e, ss.gE[e]);
        for (int s = 0; s < 3; s++)
            fprintf(f, ",%.6g,%.6g", occE[s][e], occ_x((Stat)s, (e - mu[s]) / T));
        fprintf(f, "\n");
    }
    fclose(f);
    printf("   stat    mu_GC     n0_MC   n0_GC     U/N_MC   U/N_GC\n");
    for (int s = 0; s < 3; s++) {
        double n0gc = occ_x((Stat)s, (ss.E[ss.sorted[0]] - mu[s]) / T);
        printf("   %s   %9.3f  %7.3f  %7.3f  %8.3f  %8.3f\n", stat_name[s], mu[s], res[s].n0, n0gc,
               res[s].U / N, levels_gc_energy((Stat)s, &ss, mu[s], T) / N);
    }
    {
        double n0x, Ux;
        levels_exact_bose(&ss, N, T, &n0x, &Ux);
        printf("   BE exact canonical (recursion, no sampling): n0 = %.3f, U/N = %.3f\n", n0x, Ux / N);
    }
    printf("   MC is canonical (fixed N). The grand-canonical formula is exact only as N -> infinity;\n"
           "   for bosons near/below Tc the two ensembles differ visibly at N=100 (compare MC to the exact line).\n");
    for (int s = 0; s < 3; s++) free(occE[s]);
    levels_destroy(&ss);
}

void report_mcscan(const ReportCtx *ctx, int N, int nmax)
{
    printf("\n[7] Monte Carlo temperature scan: N=%d, %d^3 states\n", N, nmax);
    LevelSet ss = levels_create(nmax);
    double *occE = malloc((ss.Emax + 1) * sizeof(double));
    FILE *f = report_open(ctx, "mc_scan.csv");
    fprintf(f, "T,mu_FD,mu_BE,mu_MB,n0_FD_MC,n0_FD_GC,n0_BE_MC,n0_BE_GC,n0_MB_MC,n0_MB_GC,"
               "U_FD_MC,U_FD_GC,U_BE_MC,U_BE_GC,U_MB_MC,U_MB_GC,n0_BE_exact,U_BE_exact\n");
    printf("      T     n0_BE(MC)  n0_BE(exact) n0_BE(GC)  n0_FD(MC)  n0_MB(MC)   U/N: FD     BE      MB\n");
    const int nT = 40;
    for (int i = 0; i < nT; i++) {
        double T = 2.0 * pow(75.0, i / (double)(nT - 1));
        double mu[3], n0gc[3], ugc[3];
        McOut r[3];
        for (int s = 0; s < 3; s++) {
            mu[s] = levels_gc_mu((Stat)s, &ss, N, T);
            n0gc[s] = occ_x((Stat)s, (ss.E[ss.sorted[0]] - mu[s]) / T);
            ugc[s] = levels_gc_energy((Stat)s, &ss, mu[s], T);
            r[s] = mc_run((Stat)s, &ss, N, T, 3000, 20000, ctx->rng, occE);
        }
        fprintf(f, "%.5g,%.6g,%.6g,%.6g", T, mu[0], mu[1], mu[2]);
        for (int s = 0; s < 3; s++) fprintf(f, ",%.6g,%.6g", r[s].n0, n0gc[s]);
        for (int s = 0; s < 3; s++) fprintf(f, ",%.6g,%.6g", r[s].U / N, ugc[s] / N);
        double n0x, Ux;
        levels_exact_bose(&ss, N, T, &n0x, &Ux);
        fprintf(f, ",%.6g,%.6g\n", n0x, Ux / N);
        if (i % 5 == 0 || i == nT - 1)
            printf("   %7.2f   %8.2f   %8.2f   %8.2f   %8.3f   %8.3f   %7.2f %7.2f %7.2f\n", T, r[1].n0, n0x, n0gc[1],
                   r[0].n0, r[2].n0, r[0].U / N, r[1].U / N, r[2].U / N);
    }
    fclose(f);
    printf("   Bosons pile into the ground state as T falls (finite-size BEC); fermions never exceed 1 per state\n");
    printf("   and keep a large zero-point energy (Fermi pressure); distinguishable particles just freeze out.\n");
    free(occE);
    levels_destroy(&ss);
}
