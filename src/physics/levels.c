#include "levels.h"
#include <math.h>
#include <stdlib.h>

typedef struct { int E, idx; } EnergyIdx;

static int cmp_energy_idx(const void *a, const void *b)
{
    const EnergyIdx *x = a, *y = b;
    if (x->E != y->E) return (x->E > y->E) - (x->E < y->E);
    return (x->idx > y->idx) - (x->idx < y->idx);
}

LevelSet levels_create(int nmax)
{
    LevelSet ss;
    ss.M = nmax * nmax * nmax;
    ss.E = malloc(ss.M * sizeof(int));
    ss.sorted = malloc(ss.M * sizeof(int));
    ss.nb = malloc(6 * (size_t)ss.M * sizeof(int));
    int k = 0, emax = 0;
    for (int x = 1; x <= nmax; x++)
        for (int y = 1; y <= nmax; y++)
            for (int z = 1; z <= nmax; z++) {
                int e = x * x + y * y + z * z;
                ss.E[k] = e;
                if (e > emax) emax = e;
                const int dx[6] = { 1, -1, 0, 0, 0, 0 }, dy[6] = { 0, 0, 1, -1, 0, 0 }, dz[6] = { 0, 0, 0, 0, 1, -1 };
                for (int d = 0; d < 6; d++) {
                    int X = x + dx[d], Y = y + dy[d], Z = z + dz[d];
                    ss.nb[6 * k + d] = (X < 1 || X > nmax || Y < 1 || Y > nmax || Z < 1 || Z > nmax)
                                           ? -1 : ((X - 1) * nmax + (Y - 1)) * nmax + (Z - 1);
                }
                k++;
            }
    ss.Emax = emax;
    ss.gE = calloc(emax + 1, sizeof(int));
    EnergyIdx *tmp = malloc(ss.M * sizeof(EnergyIdx));
    for (k = 0; k < ss.M; k++) { ss.gE[ss.E[k]]++; tmp[k].E = ss.E[k]; tmp[k].idx = k; }
    qsort(tmp, ss.M, sizeof(EnergyIdx), cmp_energy_idx);
    for (k = 0; k < ss.M; k++) ss.sorted[k] = tmp[k].idx;
    free(tmp);
    return ss;
}

void levels_destroy(LevelSet *ls) { free(ls->E); free(ls->gE); free(ls->sorted); free(ls->nb); }

double levels_gc_count(Stat s, const LevelSet *ss, double mu, double T)
{
    double sum = 0.0;
    for (int e = 0; e <= ss->Emax; e++)
        if (ss->gE[e]) sum += ss->gE[e] * occ_x(s, (e - mu) / T);
    return sum;
}
double levels_gc_mu(Stat s, const LevelSet *ss, int N, double T)
{
    double Emin = ss->E[ss->sorted[0]];
    double lo = Emin - 1.0, hi = (s == BE) ? Emin - 1e-12 : Emin + 1.0;
    while (levels_gc_count(s, ss, lo, T) > N) lo -= 2.0 * (Emin - lo);
    if (s != BE) while (levels_gc_count(s, ss, hi, T) < N) hi += 2.0 * (hi - Emin);
    for (int i = 0; i < 200; i++) {
        double mid = 0.5 * (lo + hi);
        if (levels_gc_count(s, ss, mid, T) > N) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}
double levels_gc_energy(Stat s, const LevelSet *ss, double mu, double T)
{
    double sum = 0.0;
    for (int e = 0; e <= ss->Emax; e++)
        if (ss->gE[e]) sum += (double)e * ss->gE[e] * occ_x(s, (e - mu) / T);
    return sum;
}

void levels_exact_bose(const LevelSet *ss, int N, double T, double *n0, double *U)
{
    double beta = 1.0 / T;
    int E0 = ss->E[ss->sorted[0]];
    long double *z1 = malloc((N + 1) * sizeof(long double));
    long double *Z = malloc((N + 1) * sizeof(long double));
    for (int k = 1; k <= N; k++) {
        long double s = 0.0L;
        for (int e = 0; e <= ss->Emax; e++)
            if (ss->gE[e]) s += ss->gE[e] * expl(-(long double)k * beta * (e - E0));
        z1[k] = s;
    }
    Z[0] = 1.0L;
    for (int n = 1; n <= N; n++) {
        long double s = 0.0L;
        for (int k = 1; k <= n; k++) s += z1[k] * Z[n - k];
        Z[n] = s / n;
    }
    long double n0s = 0.0L, Us = 0.0L;
    for (int k = 1; k <= N; k++) n0s += Z[N - k] / Z[N];
    for (int e = 0; e <= ss->Emax; e++) {
        if (!ss->gE[e]) continue;
        long double occ = 0.0L;
        for (int k = 1; k <= N; k++) occ += expl(-(long double)k * beta * (e - E0)) * Z[N - k] / Z[N];
        Us += (long double)e * ss->gE[e] * occ;
    }
    *n0 = (double)n0s;
    *U = (double)Us;
    free(z1); free(Z);
}
