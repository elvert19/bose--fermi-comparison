#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <sys/stat.h>

#define PI      3.14159265358979323846
#define ZETA32  2.6123753486854883

static const double HBAR = 1.054571817e-34;
static const double KB = 1.380649e-23;
static const double QE = 1.602176634e-19;
static const double M_E0 = 9.1093837015e-31;
static const double H_PLANCK = 6.62607015e-34;
static const double AMU = 1.66053906660e-27;
static const double KB_EV = 8.617333262e-5;

static const char *outdir = "out";
static int failures = 0;

typedef enum { FD = 0, BE = 1, MB = 2 } Stat;
static const char *stat_name[3] = { "FD", "BE", "MB" };

static FILE *open_out(const char *name)
{
    char path[512];
    snprintf(path, sizeof path, "%s/%s", outdir, name);
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); exit(1); }
    printf("  wrote %s\n", path);
    return f;
}

static uint64_t rng_s = 88172645463325252ULL;
static void rng_seed(uint64_t seed)
{
    uint64_t z = seed + 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    rng_s = z ? z : 88172645463325252ULL;
}
static inline uint64_t rng_u64(void)
{
    rng_s ^= rng_s >> 12; rng_s ^= rng_s << 25; rng_s ^= rng_s >> 27;
    return rng_s * 2685821657736338717ULL;
}
static inline double rng_u01(void) { return (rng_u64() >> 11) * (1.0 / 9007199254740992.0); }
static inline int rng_below(int n) { return (int)(rng_u01() * n); }

static double occ_x(Stat s, double x)
{
    switch (s) {
    case FD:
        if (x > 0) { double e = exp(-x); return e / (1.0 + e); }
        return 1.0 / (1.0 + exp(x));
    case BE:
        return (x > 0) ? 1.0 / expm1(x) : INFINITY;
    default:
        return exp(-x);
    }
}

static double tc_gas(void)
{
    return pow(4.0 / (3.0 * sqrt(PI) * ZETA32), 2.0 / 3.0);
}

static double gas_moment(Stat s, double mu, double t, int p)
{
    const int n = 3000;
    double emax = ((s == BE) ? 0.0 : fmax(mu, 0.0)) + 45.0 * t;
    double umax = sqrt(emax), h = umax / n, sum = 0.0;
    for (int i = 0; i <= n; i++) {
        double u = i * h, e = u * u, f;
        if (i == 0) {
            f = (s == BE && p == 0 && mu == 0.0) ? 3.0 * t : 0.0;
        } else {
            f = 3.0 * e * (p ? e : 1.0) * occ_x(s, (e - mu) / t);
        }
        double w = (i == 0 || i == n) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
        sum += w * f;
    }
    return sum * h / 3.0;
}

static double solve_mu_gas(Stat s, double t)
{
    double lo = -1.0, hi = (s == BE) ? 0.0 : 1.5;
    if (s == BE && gas_moment(BE, 0.0, t, 0) < 1.0) return 0.0;
    while (gas_moment(s, lo, t, 0) > 1.0) lo *= 2.0;
    for (int i = 0; i < 55; i++) {
        double mid = 0.5 * (lo + hi);
        if (gas_moment(s, mid, t, 0) > 1.0) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}

static double mu_mb(double t) { return t * log(4.0 / (3.0 * sqrt(PI) * pow(t, 1.5))); }

static double u_gas(Stat s, double t)
{
    if (s == MB) return 1.5 * t;
    return gas_moment(s, solve_mu_gas(s, t), t, 1);
}
static double cv_gas(Stat s, double t)
{
    if (s == MB) return 1.5;
    double h = 0.01 * t;
    return (u_gas(s, t + h) - u_gas(s, t - h)) / (2.0 * h);
}

static double degeneracy(double t, int gs) { return gs * 4.0 / (3.0 * sqrt(PI)) * pow(t, -1.5); }

static void cmd_occupation(void)
{
    printf("\n[1] occupation of a single state vs x = (E-mu)/kT\n");
    FILE *f = open_out("occupation_vs_x.csv");
    fprintf(f, "x,FD,BE,MB,BE_over_MB,FD_over_MB\n");
    for (int i = 0; i <= 280; i++) {
        double x = -6.0 + 0.05 * i;
        double fd = occ_x(FD, x), mb = occ_x(MB, x);
        if (x > 1e-3) {
            double be = occ_x(BE, x);
            fprintf(f, "%.3f,%.8g,%.8g,%.8g,%.8g,%.8g\n", x, fd, be, mb, be / mb, fd / mb);
        } else {
            fprintf(f, "%.3f,%.8g,nan,%.8g,nan,%.8g\n", x, fd, mb, fd / mb);
        }
    }
    fclose(f);
    printf("      x      FD        BE        MB\n");
    const double xs[] = { 0.0, 0.5, 1.0, 2.0, 5.0 };
    for (int i = 0; i < 5; i++) {
        if (xs[i] == 0.0) printf("   %5.1f  %.5f   diverges  %.5f\n", xs[i], occ_x(FD, 0), 1.0);
        else printf("   %5.1f  %.5f   %.5f   %.5f\n", xs[i], occ_x(FD, xs[i]), occ_x(BE, xs[i]), occ_x(MB, xs[i]));
    }
    printf("   FD <= 1 (Pauli), BE > MB > FD for every x>0; all three agree when x >> 1.\n");
}

static void cmd_temperature(void)
{
    printf("\n[2] temperature dependence of f(E) at fixed density\n");
    const double tcr = tc_gas();
    const double tF[] = { 0.0, 0.02, 0.1, 0.25, 0.5, 1.0, 2.0 };
    const double tB[] = { 0.2, tcr, 0.8, 1.5, 3.0 };
    const int nF = 7, nB = 5;
    double muF[7], muB[5];

    FILE *f = open_out("fd_temperature.csv");
    fprintf(f, "e_over_EF");
    for (int i = 0; i < nF; i++) fprintf(f, ",t%.4g", tF[i]);
    fprintf(f, "\n");
    for (int i = 0; i < nF; i++) muF[i] = (tF[i] == 0.0) ? 1.0 : solve_mu_gas(FD, tF[i]);
    for (int k = 0; k <= 300; k++) {
        double e = 0.01 * k;
        fprintf(f, "%.4f", e);
        for (int i = 0; i < nF; i++) {
            double v;
            if (tF[i] == 0.0) v = (e < 1 - 1e-9) ? 1.0 : (e > 1 + 1e-9 ? 0.0 : 0.5);
            else v = occ_x(FD, (e - muF[i]) / tF[i]);
            fprintf(f, ",%.8g", v);
        }
        fprintf(f, "\n");
    }
    fclose(f);

    f = open_out("be_temperature.csv");
    fprintf(f, "e_over_eps0");
    for (int i = 0; i < nB; i++) fprintf(f, ",t%.4g", tB[i]);
    fprintf(f, "\n");
    for (int i = 0; i < nB; i++) muB[i] = solve_mu_gas(BE, tB[i]);
    for (int k = 0; k < 300; k++) {
        double e = 0.005 + 0.01 * k;
        fprintf(f, "%.4f", e);
        for (int i = 0; i < nB; i++) fprintf(f, ",%.8g", occ_x(BE, (e - muB[i]) / tB[i]));
        fprintf(f, "\n");
    }
    fclose(f);

    printf("   FD:   t=kT/E_F :");
    for (int i = 1; i < nF; i++) printf(" %7.3f", tF[i]);
    printf("\n         mu/E_F   :");
    for (int i = 1; i < nF; i++) printf(" %7.4f", muF[i]);
    printf("\n   BE:   t=kT/eps0:");
    for (int i = 0; i < nB; i++) printf(" %7.4f", tB[i]);
    printf("\n         mu/eps0  :");
    for (int i = 0; i < nB; i++) printf(" %7.4f", muB[i]);
    printf("\n   FD: the Fermi step at E_F smears over ~kT; BE: below Tc=%.4f eps0 mu is pinned at 0\n", tcr);
}

static void cmd_mu(void)
{
    printf("\n[3] chemical potential mu(T), U(T), Cv(T), condensate fraction\n");
    const double tcr = tc_gas();
    FILE *f = open_out("chemical_potential.csv");
    fprintf(f, "t,mu_FD,mu_FD_sommerfeld,mu_BE,mu_MB,U_FD,U_BE,U_MB,Cv_FD,Cv_BE,Cv_MB,"
               "cond_frac,cond_frac_analytic\n");
    for (int i = 0; i < 200; i++) {
        double t = 0.01 + 0.015 * i;
        double mFD = solve_mu_gas(FD, t), mBE = solve_mu_gas(BE, t);
        double uFD = gas_moment(FD, mFD, t, 1), uBE = gas_moment(BE, mBE, t, 1);
        double cond = (t < tcr) ? 1.0 - gas_moment(BE, 0.0, t, 0) : 0.0;
        double cond_a = (t < tcr) ? 1.0 - pow(t / tcr, 1.5) : 0.0;
        fprintf(f, "%.5f,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n",
                t, mFD, 1.0 - PI * PI / 12.0 * t * t, mBE, mu_mb(t), uFD, uBE, 1.5 * t,
                cv_gas(FD, t), cv_gas(BE, t), 1.5, cond, cond_a);
    }
    fclose(f);
    printf("   Tc (ideal Bose gas) = %.4f eps0 ;  Cv_BE(Tc) = %.4f Nk (analytic 1.9257)\n",
           tcr, cv_gas(BE, tcr));
    printf("      t      mu_FD     mu_BE     mu_MB   Cv_FD   Cv_BE   cond.frac\n");
    const double ts[] = { 0.05, 0.2, 0.4, 0.6, 1.0, 2.0 };
    for (int i = 0; i < 6; i++) {
        double t = ts[i], mF = solve_mu_gas(FD, t), mB = solve_mu_gas(BE, t);
        double cond = (t < tcr) ? 1.0 - pow(t / tcr, 1.5) : 0.0;
        printf("   %6.3f  %8.4f  %8.4f  %8.4f  %6.3f  %6.3f   %6.3f\n",
               t, mF, mB, mu_mb(t), cv_gas(FD, t), cv_gas(BE, t), cond);
    }
    printf("   FD: mu = E_F[1 - (pi^2/12)t^2 ...], Cv -> (pi^2/2) t (linear, electrons in metals).\n");
    printf("   BE: mu < 0 above Tc, mu = 0 and macroscopic ground-state occupation below Tc.\n");
}

static void cmd_classical(void)
{
    printf("\n[4] classical limit (high T / low density)\n");
    FILE *f = open_out("classical_limit.csv");
    fprintf(f, "t,nlambda3_boson,nlambda3_fermion,mu_over_kT_FD,mu_over_kT_BE,mu_over_kT_MB,"
               "fugacity_FD,fugacity_BE,PV_over_NkT_FD,PV_over_NkT_BE,"
               "fE_FD_over_MB_at_E_kT,fE_BE_over_MB_at_E_kT\n");
    printf("      t     n*lam^3(f)  z_FD       z_BE       PV/NkT FD  PV/NkT BE  f_FD/f_MB  f_BE/f_MB (E=kT)\n");
    for (int i = 0; i < 90; i++) {
        double t = 0.5 * pow(600.0, i / 89.0);
        double mF = solve_mu_gas(FD, t), mB = solve_mu_gas(BE, t), mM = mu_mb(t);
        double pF = (2.0 / 3.0) * gas_moment(FD, mF, t, 1) / t;
        double pB = (2.0 / 3.0) * gas_moment(BE, mB, t, 1) / t;
        double rF = occ_x(FD, (t - mF) / t) / occ_x(MB, (t - mM) / t);
        double rB = occ_x(BE, (t - mB) / t) / occ_x(MB, (t - mM) / t);
        fprintf(f, "%.6g,%.6g,%.6g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g,%.8g\n",
                t, degeneracy(t, 1), degeneracy(t, 2), mF / t, mB / t, mM / t,
                exp(mF / t), exp(mB / t), pF, pB, rF, rB);
        if (i % 15 == 0 || i == 89)
            printf("   %7.3f  %9.3g  %9.3g  %9.3g  %9.5f  %9.5f  %9.5f  %9.5f\n", t,
                   degeneracy(t, 2), exp(mF / t), exp(mB / t), pF, pB, rF, rB);
    }
    fclose(f);
    printf("   Classical when n*lambda^3 << 1 (fugacity z << 1): then FD, BE -> MB, PV = NkT.\n");
    printf("   FD pressure > NkT (Pauli degeneracy pressure), BE pressure < NkT (bunching).\n");
}

typedef struct { const char *name; double n, mass; int gs; int boson; int metal; } Sys;

static void cmd_scales(void)
{
    printf("\n[5] Fermi energy and Bose-Einstein condensation temperature (ideal-gas formulas)\n");
    const Sys sys[] = {
        { "Na metal, conduction e-",     2.65e28, M_E0,          2, 0, 1 },
        { "Cu, conduction e-",           8.49e28, M_E0,          2, 0, 1 },
        { "Al, conduction e-",          18.1e28,  M_E0,          2, 0, 1 },
        { "liquid He-3 (ideal gas)",     1.63e28, 3.016 * AMU,   2, 0, 0 },
        { "liquid He-4 (ideal gas)",     2.18e28, 4.0026 * AMU,  1, 1, 0 },
        { "Rb-87 gas, n=1e20 m^-3",      1.0e20,  86.909 * AMU,  1, 1, 0 },
        { "Na-23 gas, n=1e20 m^-3",      1.0e20,  22.990 * AMU,  1, 1, 0 },
    };
    FILE *f = open_out("scales.csv");
    fprintf(f, "system,species,n_m3,E0_eV,T0_K,T_BEC_K\n");
    printf("   %-27s %-4s %-10s %-11s %-11s %s\n", "system", "type", "n [m^-3]", "E0 [eV]", "T_F or T_c [K]", "300K/T_F");
    for (unsigned i = 0; i < sizeof sys / sizeof sys[0]; i++) {
        const Sys *s = &sys[i];
        double E0 = HBAR * HBAR / (2.0 * s->mass) * pow(6.0 * PI * PI * s->n / s->gs, 2.0 / 3.0);
        double Tc = 2.0 * PI * HBAR * HBAR / (s->mass * KB) * pow(s->n / (s->gs * ZETA32), 2.0 / 3.0);
        if (s->boson) {
            printf("   %-27s BE   %-10.3g %-11.3e %-11.4g (T_c)\n", s->name, s->n, E0 / QE, Tc);
            fprintf(f, "%s,boson,%.4g,%.5g,%.5g,%.5g\n", s->name, s->n, E0 / QE, E0 / KB, Tc);
        } else {
            printf("   %-27s FD   %-10.3g %-11.4g %-11.5g %s", s->name, s->n, E0 / QE, E0 / KB, "");
            if (s->metal) printf("%.4f", 300.0 / (E0 / KB));
            printf("\n");
            fprintf(f, "%s,fermion,%.4g,%.5g,%.5g,\n", s->name, s->n, E0 / QE, E0 / KB);
        }
    }
    fclose(f);
    printf("   Metals: T_F ~ 1e4-1e5 K, so room-temperature electrons are deeply degenerate (T/T_F ~ 0.004).\n");
    printf("   He-4 ideal-gas T_c = 3.1 K vs real lambda point 2.17 K (interactions); He-3 is a degenerate Fermi liquid.\n");
}

typedef struct {
    int M, Emax;
    int *E;
    int *gE;
    int *sorted;
    int *nb;
} StateSet;

static const int *g_Ecmp;
static int cmp_idx(const void *a, const void *b)
{
    return g_Ecmp[*(const int *)a] - g_Ecmp[*(const int *)b];
}

static StateSet make_states(int nmax)
{
    StateSet ss;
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
    for (k = 0; k < ss.M; k++) { ss.gE[ss.E[k]]++; ss.sorted[k] = k; }
    g_Ecmp = ss.E;
    qsort(ss.sorted, ss.M, sizeof(int), cmp_idx);
    return ss;
}
static void free_states(StateSet *ss) { free(ss->E); free(ss->gE); free(ss->sorted); free(ss->nb); }

static double nsum_discrete(Stat s, const StateSet *ss, double mu, double T)
{
    double sum = 0.0;
    for (int e = 0; e <= ss->Emax; e++)
        if (ss->gE[e]) sum += ss->gE[e] * occ_x(s, (e - mu) / T);
    return sum;
}
static double solve_mu_discrete(Stat s, const StateSet *ss, int N, double T)
{
    double Emin = ss->E[ss->sorted[0]];
    double lo = Emin - 1.0, hi = (s == BE) ? Emin - 1e-12 : Emin + 1.0;
    while (nsum_discrete(s, ss, lo, T) > N) lo -= 2.0 * (Emin - lo);
    if (s != BE) while (nsum_discrete(s, ss, hi, T) < N) hi += 2.0 * (hi - Emin);
    for (int i = 0; i < 200; i++) {
        double mid = 0.5 * (lo + hi);
        if (nsum_discrete(s, ss, mid, T) > N) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}
static double energy_discrete(Stat s, const StateSet *ss, double mu, double T)
{
    double sum = 0.0;
    for (int e = 0; e <= ss->Emax; e++)
        if (ss->gE[e]) sum += (double)e * ss->gE[e] * occ_x(s, (e - mu) / T);
    return sum;
}

static void exact_bose(const StateSet *ss, int N, double T, double *n0, double *U)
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

typedef struct { double n0, U; } McOut;

static McOut run_mc(Stat s, const StateSet *ss, int N, double T, int neq, int nmeas, double *occE)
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
            int p = rng_below(N), a = st[p], b;

            if (rng_u01() < 0.5) b = rng_below(M);
            else { b = ss->nb[6 * a + rng_below(6)]; if (b < 0) continue; }
            if (b == a) continue;
            if (s == FD && occ[b]) continue;
            double dE = ss->E[b] - ss->E[a];

            double w = exp(-dE / T);
            if (s == BE) w *= (double)(occ[b] + 1) / occ[a];
            if (w >= 1.0 || rng_u01() < w) {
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

static void cmd_mc(int N, double T, int nmax)
{
    printf("\n[6] Monte Carlo: N=%d indistinguishable particles, T=%.3g E1, %d^3 box states\n", N, T, nmax);
    StateSet ss = make_states(nmax);
    double *occE[3], mu[3];
    McOut res[3];
    for (int s = 0; s < 3; s++) {
        occE[s] = malloc((ss.Emax + 1) * sizeof(double));
        mu[s] = solve_mu_discrete((Stat)s, &ss, N, T);
        res[s] = run_mc((Stat)s, &ss, N, T, 5000, 100000, occE[s]);
    }
    FILE *f = open_out("mc_occupation.csv");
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
               res[s].U / N, energy_discrete((Stat)s, &ss, mu[s], T) / N);
    }
    {
        double n0x, Ux;
        exact_bose(&ss, N, T, &n0x, &Ux);
        printf("   BE exact canonical (recursion, no sampling): n0 = %.3f, U/N = %.3f\n", n0x, Ux / N);
    }
    printf("   MC is canonical (fixed N). The grand-canonical formula is exact only as N -> infinity;\n"
           "   for bosons near/below Tc the two ensembles differ visibly at N=100 (compare MC to the exact line).\n");
    for (int s = 0; s < 3; s++) free(occE[s]);
    free_states(&ss);
}

static void cmd_mcscan(int N, int nmax)
{
    printf("\n[7] Monte Carlo temperature scan: N=%d, %d^3 states\n", N, nmax);
    StateSet ss = make_states(nmax);
    double *occE = malloc((ss.Emax + 1) * sizeof(double));
    FILE *f = open_out("mc_scan.csv");
    fprintf(f, "T,mu_FD,mu_BE,mu_MB,n0_FD_MC,n0_FD_GC,n0_BE_MC,n0_BE_GC,n0_MB_MC,n0_MB_GC,"
               "U_FD_MC,U_FD_GC,U_BE_MC,U_BE_GC,U_MB_MC,U_MB_GC,n0_BE_exact,U_BE_exact\n");
    printf("      T     n0_BE(MC)  n0_BE(exact) n0_BE(GC)  n0_FD(MC)  n0_MB(MC)   U/N: FD     BE      MB\n");
    const int nT = 40;
    for (int i = 0; i < nT; i++) {
        double T = 2.0 * pow(75.0, i / (double)(nT - 1));
        double mu[3], n0gc[3], ugc[3];
        McOut r[3];
        for (int s = 0; s < 3; s++) {
            mu[s] = solve_mu_discrete((Stat)s, &ss, N, T);
            n0gc[s] = occ_x((Stat)s, (ss.E[ss.sorted[0]] - mu[s]) / T);
            ugc[s] = energy_discrete((Stat)s, &ss, mu[s], T);
            r[s] = run_mc((Stat)s, &ss, N, T, 3000, 20000, occE);
        }
        fprintf(f, "%.5g,%.6g,%.6g,%.6g", T, mu[0], mu[1], mu[2]);
        for (int s = 0; s < 3; s++) fprintf(f, ",%.6g,%.6g", r[s].n0, n0gc[s]);
        for (int s = 0; s < 3; s++) fprintf(f, ",%.6g,%.6g", r[s].U / N, ugc[s] / N);
        double n0x, Ux;
        exact_bose(&ss, N, T, &n0x, &Ux);
        fprintf(f, ",%.6g,%.6g\n", n0x, Ux / N);
        if (i % 5 == 0 || i == nT - 1)
            printf("   %7.2f   %8.2f   %8.2f   %8.2f   %8.3f   %8.3f   %7.2f %7.2f %7.2f\n", T, r[1].n0, n0x, n0gc[1],
                   r[0].n0, r[2].n0, r[0].U / N, r[1].U / N, r[2].U / N);
    }
    fclose(f);
    printf("   Bosons pile into the ground state as T falls (finite-size BEC); fermions never exceed 1 per state\n");
    printf("   and keep a large zero-point energy (Fermi pressure); distinguishable particles just freeze out.\n");
    free(occE);
    free_states(&ss);
}

typedef struct {
    const char *name;
    double Eg0, alpha, beta;
    double me, mh;
    double Ebd, Eba;
    double Nmott;
} Material;

static const Material MATS[3] = {
    { "Si",   1.170,  4.73e-4,  636.0, 1.08, 0.81, 0.045, 0.045, 3.7e18 },
    { "Ge",   0.7437, 4.774e-4, 235.0, 0.55, 0.37, 0.012, 0.0104, 1.5e17 },
    { "GaAs", 1.519,  5.405e-4, 204.0, 0.067, 0.53, 0.0058, 0.028, 1.0e16 },
};

static double screen(double N, double Nmott)
{
    return (N <= 0.0) ? 1.0 : fmax(0.0, 1.0 - cbrt(N / Nmott));
}

static double mat_Eg(const Material *m, double T) { return m->Eg0 - m->alpha * T * T / (T + m->beta); }
static double mat_N(double mstar, double T)
{
    return 2.0 * pow(2.0 * PI * mstar * M_E0 * KB * T / (H_PLANCK * H_PLANCK), 1.5) * 1e-6;
}

static double fd_half(double eta)
{
    if (eta < -40.0) return exp(eta);
    const int n = 1000;
    double tmax = sqrt(fmax(eta, 0.0) + 40.0), h = tmax / n, sum = 0.0;
    for (int i = 0; i <= n; i++) {
        double t = i * h, a = t * t - eta;
        if (a > 700.0) a = 700.0;
        double f = 2.0 * t * t / (1.0 + exp(a));
        sum += (i == 0 || i == n) ? f : ((i & 1) ? 4.0 * f : 2.0 * f);
    }
    return (2.0 / sqrt(PI)) * sum * h / 3.0;
}

typedef struct { double Ef, n, p, Ndp, Nam; } SemiState;

static double semi_charge(const Material *m, double T, double Ef, double Nd, double Na, SemiState *st)
{
    double kT = KB_EV * T, Eg = mat_Eg(m, T);
    double n = mat_N(m->me, T) * fd_half((Ef - Eg) / kT);
    double p = mat_N(m->mh, T) * fd_half(-Ef / kT);
    double sd = screen(Nd, m->Nmott), sa = screen(Na, m->Nmott);
    double Ed = Eg - m->Ebd * sd, Ea = m->Eba * sa;
    double Ndp = (sd > 0.0) ? Nd / (1.0 + 2.0 * exp(fmin((Ef - Ed) / kT, 700.0))) : Nd;
    double Nam = (sa > 0.0) ? Na / (1.0 + 4.0 * exp(fmin((Ea - Ef) / kT, 700.0))) : Na;
    if (st) { st->Ef = Ef; st->n = n; st->p = p; st->Ndp = Ndp; st->Nam = Nam; }
    return p + Ndp - n - Nam;
}

static SemiState semi_solve(const Material *m, double T, double Nd, double Na)
{
    double lo = -0.6, hi = mat_Eg(m, T) + 0.6;
    SemiState st;
    for (int i = 0; i < 52; i++) {
        double mid = 0.5 * (lo + hi);
        if (semi_charge(m, T, mid, Nd, Na, NULL) > 0) lo = mid; else hi = mid;
    }
    semi_charge(m, T, 0.5 * (lo + hi), Nd, Na, &st);
    return st;
}

static double dos_coeff(double mstar)
{
    return 1.0 / (2.0 * PI * PI) * pow(2.0 * mstar * M_E0 / (HBAR * HBAR), 1.5) * pow(QE, 1.5) * 1e-6;
}

static void cmd_semi(void)
{
    printf("\n[8] electrons and holes in semiconductors (full Fermi-Dirac statistics)\n");

    FILE *f = open_out("semi_intrinsic.csv");
    fprintf(f, "material,T_K,Eg_eV,Nc_cm3,Nv_cm3,Ef_eV,Ef_minus_midgap_eV,ni_cm3,ni_boltzmann_cm3\n");
    for (int k = 0; k < 3; k++) {
        const Material *m = &MATS[k];
        for (double T = 100.0; T <= 900.0 + 1e-9; T += 25.0) {
            SemiState s = semi_solve(m, T, 0.0, 0.0);
            double Eg = mat_Eg(m, T), kT = KB_EV * T;
            double nib = sqrt(mat_N(m->me, T) * mat_N(m->mh, T)) * exp(-Eg / (2.0 * kT));
            fprintf(f, "%s,%.1f,%.5f,%.5e,%.5e,%.6f,%.6f,%.5e,%.5e\n", m->name, T, Eg,
                    mat_N(m->me, T), mat_N(m->mh, T), s.Ef, s.Ef - 0.5 * Eg, s.n, nib);
        }
    }
    fclose(f);
    printf("   intrinsic carrier density at 300 K:\n");
    for (int k = 0; k < 3; k++) {
        SemiState s = semi_solve(&MATS[k], 300.0, 0.0, 0.0);
        printf("     %-5s Eg=%.3f eV  ni=%.3e cm^-3  Ef-Eg/2=%+.4f eV\n", MATS[k].name,
               mat_Eg(&MATS[k], 300.0), s.n, s.Ef - 0.5 * mat_Eg(&MATS[k], 300.0));
    }

    struct { const char *label; double Nd, Na; } cases[] = {
        { "n-Si Nd=1e15", 1e15, 0 }, { "n-Si Nd=1e17", 1e17, 0 }, { "n-Si Nd=1e19", 1e19, 0 },
        { "n-Si Nd=1e20 (degenerate)", 1e20, 0 }, { "p-Si Na=1e16", 0, 1e16 },
    };
    const int nc = 5;
    const Material *si = &MATS[0];
    f = open_out("semi_doped_si.csv");
    fprintf(f, "case,T_K,Eg_eV,Ef_minus_Ev_eV,n_cm3,p_cm3,ionized_fraction,n_boltzmann_cm3,p_boltzmann_cm3\n");
    for (int c = 0; c < nc; c++)
        for (int i = 0; i < 70; i++) {
            double T = 20.0 * pow(50.0, i / 69.0), kT = KB_EV * T, Eg = mat_Eg(si, T);
            SemiState s = semi_solve(si, T, cases[c].Nd, cases[c].Na);
            double ion = cases[c].Nd > 0 ? s.Ndp / cases[c].Nd : s.Nam / cases[c].Na;
            fprintf(f, "%s,%.4f,%.5f,%.6f,%.5e,%.5e,%.6f,%.5e,%.5e\n", cases[c].label, T, Eg, s.Ef, s.n, s.p, ion,
                    mat_N(si->me, T) * exp((s.Ef - Eg) / kT), mat_N(si->mh, T) * exp(-s.Ef / kT));
        }
    fclose(f);
    printf("   doped silicon at 300 K (energies relative to the band edges):\n");
    printf("     %-28s Ef-Ec/Ev [eV]  n [cm^-3]   p [cm^-3]   ionized  n_Boltzmann/n_FD\n", "case");
    for (int c = 0; c < nc; c++) {
        double T = 300.0, kT = KB_EV * T, Eg = mat_Eg(si, T);
        SemiState s = semi_solve(si, T, cases[c].Nd, cases[c].Na);
        double ion = cases[c].Nd > 0 ? s.Ndp / cases[c].Nd : s.Nam / cases[c].Na;
        double ref = cases[c].Nd > 0 ? s.Ef - Eg : s.Ef;
        double rat = cases[c].Nd > 0 ? mat_N(si->me, T) * exp((s.Ef - Eg) / kT) / s.n
                                     : mat_N(si->mh, T) * exp(-s.Ef / kT) / s.p;
        printf("     %-28s %+10.4f     %.3e   %.3e   %5.3f    %.3f\n", cases[c].label, ref, s.n, s.p, ion, rat);
    }
    printf("   Ef is in the gap and Boltzmann holds (ratio 1) for light doping; at 1e20 Ef enters the band and\n");
    printf("   the Boltzmann approximation overestimates n.  At low T donors freeze out (ionized fraction -> 0).\n");

    struct { const char *label; double Nd; } dc[] = { { "intrinsic", 0 }, { "n-type 1e17", 1e17 }, { "n-type 1e20", 1e20 } };
    double T = 300.0, kT = KB_EV * T, Eg = mat_Eg(si, T);
    double Cc = dos_coeff(si->me), Cv = dos_coeff(si->mh);
    f = open_out("semi_dos_occupation.csv");
    fprintf(f, "case,Ef_eV,E_eV,f_FD,electrons_cm3_per_eV,holes_cm3_per_eV\n");
    for (int c = 0; c < 3; c++) {
        SemiState s = semi_solve(si, T, dc[c].Nd, 0.0);
        for (double E = -0.35; E <= Eg + 0.35 + 1e-9; E += 0.005) {
            double fE = occ_x(FD, (E - s.Ef) / kT), e_d = 0.0, h_d = 0.0;
            if (E > Eg) e_d = Cc * sqrt(E - Eg) * fE;
            if (E < 0.0) h_d = Cv * sqrt(-E) * (1.0 - fE);
            fprintf(f, "%s,%.5f,%.3f,%.6e,%.6e,%.6e\n", dc[c].label, s.Ef, E, fE, e_d, h_d);
        }
    }
    fclose(f);
}

typedef struct {
    double Na, Nd, T;
    double tau_n, tau_p;
    double dEt;
    double area;
    double Rs;
} DiodeCfg;

typedef struct {
    double Vbi;
    double ni, ni2;
    double nn0, pp0, np0, pn0;
    double eps;
    double J0;
} DiodeEq;

typedef struct { double Va, Vj, Jdiff, Jsrh, Jtot, Itot, neff, Jsrh_rev_an; } DiodePt;

static DiodeCfg diode_default(void)
{
    DiodeCfg c = { 1e16, 1e17, 300.0, 1e-6, 1e-6, 0.0, 1e-4, 0.0 };
    return c;
}

static double mobility_n(double N, double T) { return (65.0 + 1265.0 / (1.0 + pow(N / 8.5e16, 0.72))) * pow(T / 300.0, -2.3); }
static double mobility_p(double N, double T) { return (47.7 + 447.3 / (1.0 + pow(N / 6.3e16, 0.76))) * pow(T / 300.0, -2.2); }

static void diode_setup(const DiodeCfg *c, DiodeEq *q)
{
    const Material *si = &MATS[0];
    SemiState sn = semi_solve(si, c->T, c->Nd, 0.0);
    SemiState sp = semi_solve(si, c->T, 0.0, c->Na);
    SemiState sI = semi_solve(si, c->T, 0.0, 0.0);
    double Vt = KB_EV * c->T;
    double Dn = mobility_n(c->Na, c->T) * Vt, Dp = mobility_p(c->Nd, c->T) * Vt;
    double Ln = sqrt(Dn * c->tau_n), Lp = sqrt(Dp * c->tau_p);
    q->Vbi = sn.Ef - sp.Ef;
    q->ni = sI.n;
    q->nn0 = sn.n; q->pn0 = sn.p; q->pp0 = sp.p; q->np0 = sp.n;
    q->ni2 = sp.n * sp.p;
    q->eps = 11.7 * 8.8541878128e-14;
    q->J0 = QE * (Dn / Ln * q->np0 + Dp / Lp * q->pn0);
}

static void diode_depletion(const DiodeCfg *c, const DiodeEq *q, double Vj, double *W, double *xn, double *xp)
{
    double Vb = q->Vbi - Vj;
    if (Vb <= 1e-3) { *W = *xn = *xp = 0.0; return; }
    *W = sqrt(2.0 * q->eps * Vb / QE * (1.0 / c->Na + 1.0 / c->Nd));
    *xn = *W * c->Na / (c->Na + c->Nd);
    *xp = *W * c->Nd / (c->Na + c->Nd);
}

static double diode_phi(const DiodeCfg *c, const DiodeEq *q, double Vb, double xn, double xp, double x)
{
    if (x <= 0.0) return QE * c->Na * (x + xp) * (x + xp) / (2.0 * q->eps);
    return Vb - QE * c->Nd * (xn - x) * (xn - x) / (2.0 * q->eps);
}

static double srh_rate(const DiodeCfg *c, const DiodeEq *q, double Vj, double Vb, double xn, double xp, double x)
{
    double Vt = KB_EV * c->T, phi = diode_phi(c, q, Vb, xn, xp, x);
    double p = q->pp0 * exp(-phi / Vt);
    double n = q->ni2 / q->pp0 * exp((phi + Vj) / Vt);
    double n1 = q->ni * exp(c->dEt / Vt), p1 = q->ni * exp(-c->dEt / Vt);
    return q->ni2 * expm1(Vj / Vt) / (c->tau_p * (n + n1) + c->tau_n * (p + p1));
}

static double GLX[8], GLW[8];
static int gl_ready = 0;
static void gl_init(void)
{
    const int n = 16;
    for (int i = 0; i < n / 2; i++) {
        double z = cos(PI * (i + 0.75) / (n + 0.5)), z1, pp;
        do {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < n; j++) { double p3 = p2; p2 = p1; p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1); }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            z1 = z; z = z1 - p1 / pp;
        } while (fabs(z - z1) > 1e-15);
        GLX[i] = z; GLW[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
    gl_ready = 1;
}

static double diode_Jsrh(const DiodeCfg *c, const DiodeEq *q, double Vj)
{
    double W, xn, xp;
    diode_depletion(c, q, Vj, &W, &xn, &xp);
    if (W <= 0.0 || fabs(Vj) < 1e-12) return 0.0;
    if (!gl_ready) gl_init();
    double Vt = KB_EV * c->T, Vb = q->Vbi - Vj;
    double pts[24];
    int np = 0;
    pts[np++] = -xp; pts[np++] = 0.0; pts[np++] = xn;
    double phi_pk = 0.5 * (Vt * (log(c->tau_n / c->tau_p) + 2.0 * log(q->pp0) - log(q->ni2)) - Vj);
    if (phi_pk > 0.0 && phi_pk < Vb) {
        double phi0 = QE * c->Na * xp * xp / (2.0 * q->eps), x_pk, E_pk;
        if (phi_pk <= phi0) { double dx = sqrt(2.0 * q->eps * phi_pk / (QE * c->Na)); x_pk = -xp + dx; E_pk = QE * c->Na * dx / q->eps; }
        else { double dx = sqrt(2.0 * q->eps * (Vb - phi_pk) / (QE * c->Nd)); x_pk = xn - dx; E_pk = QE * c->Nd * dx / q->eps; }
        double d = Vt / fmax(E_pk, 1e-3 * QE * c->Na * xp / q->eps);
        static const double mult[4] = { 1.0, 3.0, 10.0, 30.0 };
        pts[np++] = x_pk;
        for (int k = 0; k < 4; k++) {
            double xl = x_pk - mult[k] * d, xr = x_pk + mult[k] * d;
            if (xl > -xp && xl < xn && np < 24) pts[np++] = xl;
            if (xr > -xp && xr < xn && np < 24) pts[np++] = xr;
        }
    }
    for (int i = 1; i < np; i++) {
        double key = pts[i]; int k = i - 1;
        while (k >= 0 && pts[k] > key) { pts[k + 1] = pts[k]; k--; }
        pts[k + 1] = key;
    }
    double total = 0.0;
    for (int pnl = 0; pnl < np - 1; pnl++) {
        double a = pts[pnl], b = pts[pnl + 1];
        if (b - a <= 1e-14 * W) continue;
        double mid = 0.5 * (a + b), half = 0.5 * (b - a), sum = 0.0;
        for (int i = 0; i < 8; i++)
            sum += GLW[i] * (srh_rate(c, q, Vj, Vb, xn, xp, mid + half * GLX[i]) + srh_rate(c, q, Vj, Vb, xn, xp, mid - half * GLX[i]));
        total += half * sum;
    }
    return QE * total;
}

static double diode_Jsrh_brute(const DiodeCfg *c, const DiodeEq *q, double Vj)
{
    double W, xn, xp;
    diode_depletion(c, q, Vj, &W, &xn, &xp);
    if (W <= 0.0 || fabs(Vj) < 1e-12) return 0.0;
    const int n = 40000;
    double Vb = q->Vbi - Vj, h = W / n, sum = 0.0;
    for (int i = 0; i <= n; i++)
        sum += ((i == 0 || i == n) ? 1.0 : ((i & 1) ? 4.0 : 2.0)) * srh_rate(c, q, Vj, Vb, xn, xp, -xp + i * h);
    return QE * sum * h / 3.0;
}

static DiodePt diode_internal(const DiodeCfg *c, const DiodeEq *q, double Vj)
{
    DiodePt p;
    memset(&p, 0, sizeof p);
    double Vt = KB_EV * c->T, x = fmin(Vj / Vt, 700.0);
    p.Va = p.Vj = Vj;
    p.Jdiff = q->J0 * expm1(x);
    p.Jsrh = diode_Jsrh(c, q, Vj);
    double W, xn, xp;
    diode_depletion(c, q, Vj, &W, &xn, &xp);
    p.Jsrh_rev_an = (Vj < 0.0) ? -QE * q->ni * W / (c->tau_n + c->tau_p) : NAN;
    p.Jtot = p.Jdiff + p.Jsrh;
    p.Itot = p.Jtot * c->area;
    return p;
}

static DiodePt diode_eval(const DiodeCfg *c, const DiodeEq *q, double Va)
{
    double vcap = q->Vbi - 1e-3;
    if (c->Rs <= 0.0) {
        DiodePt p = diode_internal(c, q, Va > vcap ? vcap : Va);
        p.Va = Va;
        return p;
    }
    double lo = (Va >= 0.0) ? 0.0 : Va, hi = (Va >= 0.0) ? fmin(Va, vcap) : 0.0;
    DiodePt ph = diode_internal(c, q, hi);
    if (Va >= 0.0 && hi + ph.Itot * c->Rs <= Va) { ph.Va = Va; return ph; }
    for (int it = 0; it < 80; it++) {
        double mid = 0.5 * (lo + hi);
        DiodePt pm = diode_internal(c, q, mid);
        if (mid + pm.Itot * c->Rs < Va) lo = mid; else hi = mid;
    }
    DiodePt p = diode_internal(c, q, 0.5 * (lo + hi));
    p.Va = Va;
    return p;
}

static double diode_ideality(const DiodeCfg *c, const DiodeEq *q, double Va)
{
    double Vt = KB_EV * c->T, dV = 1e-4;
    if (Va < 3.0 * Vt) return -1.0;
    DiodePt pp = diode_eval(c, q, Va + dV), pm = diode_eval(c, q, Va - dV);
    if (pp.Jtot <= 0.0 || pm.Jtot <= 0.0) return -1.0;
    double s = (log(pp.Jtot) - log(pm.Jtot)) / (2.0 * dV);
    return (s > 0.0) ? 1.0 / (Vt * s) : -1.0;
}

static void print_semilog_iv_plot(const double *va, const double *jd, const double *jr, const double *jt, int n,
                                  double lmin, double lmax)
{
    enum { W = 64, H = 16 };
    char grid[H][W + 1];
    for (int r = 0; r < H; r++) { memset(grid[r], ' ', W); grid[r][W] = '\0'; }
    double x0 = va[0], x1 = va[n - 1];
    for (int i = 0; i < n; i++) {
        int col = (int)((va[i] - x0) / (x1 - x0) * (W - 1) + 0.5);
        double v[3] = { fabs(jd[i]), fabs(jr[i]), fabs(jt[i]) };
        const char sym[3] = { 'D', 'R', 'T' };
        for (int k = 0; k < 3; k++) {
            if (v[k] <= 1e-30) continue;
            double ly = log10(v[k]);
            if (ly < lmin || ly > lmax) continue;
            int row = H - 1 - (int)((ly - lmin) / (lmax - lmin) * (H - 1) + 0.5);
            grid[row][col] = (grid[row][col] == ' ' || grid[row][col] == sym[k]) ? sym[k] : '*';
        }
    }
    printf("\n  Forward I-V, log10|J| [A/cm^2] vs Va     D = Shockley diffusion, R = depletion SRH, T = total, * = overlap\n");
    for (int r = 0; r < H; r++) printf("  1e%+03.0f |%s\n", lmax - (lmax - lmin) * r / (H - 1), grid[r]);
    printf("         +");
    for (int i = 0; i < W; i++) putchar('-');
    printf("\n         %-+6.2f V%*s%+6.2f V\n", x0, W - 16, "", x1);
}

static void cmd_diode(const DiodeCfg *c)
{
    printf("\n[9] silicon p-n diode: Shockley diffusion + depletion SRH + ideality factor\n");
    DiodeEq q;
    diode_setup(c, &q);
    double Vt = KB_EV * c->T;
    printf("   Na=%.1e Nd=%.1e cm^-3, T=%.0f K, tau_n=%.1e s, tau_p=%.1e s, Rs=%.3g Ohm, area=%.1e cm^2\n",
           c->Na, c->Nd, c->T, c->tau_n, c->tau_p, c->Rs, c->area);
    printf("   n_i=%.3e cm^-3 | V_bi=%.4f V (Boltzmann: %.4f) | J0_diff=%.3e A/cm^2\n",
           q.ni, q.Vbi, Vt * log(c->Na * c->Nd / (q.ni * q.ni)), q.J0);
    printf("   %7s | %11s %11s %11s | %11s | %6s | %s\n", "Va (V)", "J_diff", "J_SRH", "J_tot", "I_tot (A)", "n_eff", "dominant");
    const double tab[] = { -5, -2, -0.5, -0.1, 0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70 };
    for (unsigned i = 0; i < sizeof tab / sizeof tab[0]; i++) {
        DiodePt p = diode_eval(c, &q, tab[i]);
        double ne = diode_ideality(c, &q, tab[i]);
        const char *dom = "zero bias";
        if (fabs(tab[i]) > 1e-12) {
            if (tab[i] < 0) dom = (fabs(p.Jsrh) > fabs(p.Jdiff)) ? "SRH generation" : "diffusion sat.";
            else dom = (p.Jsrh > 2 * p.Jdiff) ? "SRH recomb." : (p.Jdiff > 2 * p.Jsrh ? "Shockley" : "crossover");
        }
        if (ne > 0) printf("   %+7.2f | %+11.3e %+11.3e %+11.3e | %+11.3e | %6.3f | %s\n", p.Va, p.Jdiff, p.Jsrh, p.Jtot, p.Itot, ne, dom);
        else        printf("   %+7.2f | %+11.3e %+11.3e %+11.3e | %+11.3e |   --   | %s\n", p.Va, p.Jdiff, p.Jsrh, p.Jtot, p.Itot, dom);
    }

    DiodeCfg fast = *c; fast.tau_n = fast.tau_p = 0.1 * c->tau_n;
    DiodeEq qf; diode_setup(&fast, &qf);
    DiodeCfg rs = *c; rs.Rs = (c->Rs > 0.0) ? c->Rs : 200.0;
    FILE *f = open_out("pn_diode_iv.csv");
    fprintf(f, "Va_V,Vj_V,J_diff_Acm2,J_SRH_Acm2,J_SRH_reverse_analytic_Acm2,J_tot_Acm2,I_tot_A,n_eff,n_eff_tau_div10,n_eff_with_Rs\n");
    enum { NF = 70 };
    double va[NF], jd[NF], jr[NF], jt[NF], n1[NF], n2[NF], n3[NF];
    for (int i = 0; i < 21; i++) {
        DiodePt p = diode_eval(c, &q, -5.0 + 0.25 * i);
        fprintf(f, "%.4f,%.6f,%.6e,%.6e,%.6e,%.6e,%.6e,nan,nan,nan\n", p.Va, p.Vj, p.Jdiff, p.Jsrh, p.Jsrh_rev_an, p.Jtot, p.Itot);
    }
    for (int i = 0; i < NF; i++) {
        double v = 0.05 + 0.70 * i / (NF - 1);
        DiodePt p = diode_eval(c, &q, v);
        va[i] = v; jd[i] = p.Jdiff; jr[i] = p.Jsrh; jt[i] = p.Jtot;
        n1[i] = diode_ideality(c, &q, v); n2[i] = diode_ideality(&fast, &qf, v); n3[i] = diode_ideality(&rs, &q, v);
        fprintf(f, "%.4f,%.6f,%.6e,%.6e,nan,%.6e,%.6e,%.5f,%.5f,%.5f\n", p.Va, p.Vj, p.Jdiff, p.Jsrh, p.Jtot, p.Itot, n1[i], n2[i], n3[i]);
    }
    fclose(f);
    printf("\n   ideality factor n_eff(Va):  Va     base   tau/10   Rs=%.0f Ohm\n", rs.Rs);
    for (int i = 4; i < NF; i += 8) printf("                              %5.3f  %6.3f  %6.3f  %6.3f\n", va[i], n1[i], n2[i], n3[i]);
    print_semilog_iv_plot(va, jd, jr, jt, NF, -11.0, 2.0);
    printf("   reverse: generation current ~ sqrt(Vbi-Va) dominates the flat diffusion saturation; low forward bias:\n"
           "   recombination in the depletion region gives n ~ 2; higher bias: neutral-region diffusion, n -> 1;\n"
           "   with Rs the ideality rises again as part of the bias drops across the resistor.\n");
}

typedef struct { double u0, du; int n; double *rho; } RhoTable;

static RhoTable rho_table(double T, double Nd, double Na, double u0, double u1)
{
    RhoTable t;
    t.u0 = u0;
    t.n = (int)ceil((u1 - u0) / 2e-4) + 2;
    t.du = (u1 - u0) / (t.n - 1);
    t.rho = malloc(t.n * sizeof(double));
    for (int i = 0; i < t.n; i++) t.rho[i] = semi_charge(&MATS[0], T, u0 + i * t.du, Nd, Na, NULL);
    return t;
}

static void rho_eval(const RhoTable *t, double u, double *r, double *dr)
{
    double s = (u - t->u0) / t->du;
    int i = (int)floor(s);
    if (i < 0) i = 0;
    if (i > t->n - 2) i = t->n - 2;
    *r = t->rho[i] + (s - i) * (t->rho[i + 1] - t->rho[i]);
    *dr = (t->rho[i + 1] - t->rho[i]) / t->du;
}

typedef struct {
    int n, iters;
    double *x, *phi, *E, *nn, *pp, *Ec, *Ev;
    double Emax, Emax_dep, resid, neutrality, Vbi;
} PoissonSol;

static void poisson_free(PoissonSol *s)
{
    free(s->x); free(s->phi); free(s->E); free(s->nn); free(s->pp); free(s->Ec); free(s->Ev);
}

static int grid_side(double len, double h0, double hmax, double r, double *xs)
{
    int n = 0;
    double x = 0.0, h = h0;
    while (x < len * (1.0 - 1e-12)) {
        double nx = x + h;
        if (nx > len || len - nx < 0.5 * h) nx = len;
        if (xs) xs[n] = nx;
        n++;
        x = nx;
        h = fmin(h * r, hmax);
    }
    return n;
}

static int poisson_fd(const DiodeCfg *c, const DiodeEq *q, PoissonSol *out)
{
    const Material *si = &MATS[0];
    double Vt = KB_EV * c->T, W, xn, xp;
    diode_depletion(c, q, 0.0, &W, &xn, &xp);
    double LDp = sqrt(q->eps * Vt / (QE * c->Na)), LDn = sqrt(q->eps * Vt / (QE * c->Nd));
    double Lp = xp + 8.0 * LDp, Ln = xn + 8.0 * LDn;
    double hmax = (Lp + Ln) / 300.0, h0 = fmin(fmin(LDp, LDn) / 8.0, hmax);
    int nl = grid_side(Lp, h0, hmax, 1.04, NULL), nr = grid_side(Ln, h0, hmax, 1.04, NULL), M = nl + 1 + nr;
    SemiState sp = semi_solve(si, c->T, 0.0, c->Na);
    double Efp = sp.Ef, Vbi = q->Vbi, Eg = mat_Eg(si, c->T);
    RhoTable tp = rho_table(c->T, 0.0, c->Na, Efp - 0.12, Efp + Vbi + 0.12);
    RhoTable tn = rho_table(c->T, c->Nd, 0.0, Efp - 0.12, Efp + Vbi + 0.12);

    out->n = M;
    out->x = malloc(M * sizeof(double)); out->phi = malloc(M * sizeof(double)); out->E = malloc(M * sizeof(double));
    out->nn = malloc(M * sizeof(double)); out->pp = malloc(M * sizeof(double));
    out->Ec = malloc(M * sizeof(double)); out->Ev = malloc(M * sizeof(double));
    double *F = malloc(M * sizeof(double)), *bd = malloc(M * sizeof(double)), *d = malloc(M * sizeof(double));
    double *dl = malloc(M * sizeof(double)), *aa = malloc(M * sizeof(double)), *cc = malloc(M * sizeof(double));
    double *hc = malloc(M * sizeof(double)), *xs = malloc((nl > nr ? nl : nr) * sizeof(double));
    grid_side(Lp, h0, hmax, 1.04, xs);
    for (int k = 0; k < nl; k++) out->x[nl - 1 - k] = -xs[k];
    out->x[nl] = 0.0;
    grid_side(Ln, h0, hmax, 1.04, xs);
    for (int k = 0; k < nr; k++) out->x[nl + 1 + k] = xs[k];
    for (int i = 1; i < M - 1; i++) {
        double hL = out->x[i] - out->x[i - 1], hR = out->x[i + 1] - out->x[i];
        hc[i] = 0.5 * (hL + hR);
        aa[i] = 1.0 / (hL * hc[i]);
        cc[i] = 1.0 / (hR * hc[i]);
        bd[i] = -(1.0 / hL + 1.0 / hR) / hc[i];
    }
    hc[0] = 0.5 * (out->x[1] - out->x[0]); hc[M - 1] = 0.5 * (out->x[M - 1] - out->x[M - 2]);
    for (int i = 0; i < M; i++)
        out->phi[i] = diode_phi(c, q, Vbi, xn, xp, fmax(-xp, fmin(out->x[i], xn)));
    out->phi[0] = 0.0; out->phi[M - 1] = Vbi;
    double kq = QE / q->eps, dmax = 1.0;
    int it;
    for (it = 0; it < 300 && dmax > 1e-10; it++) {
        double *diag = d, *rhs = dl;
        for (int i = 1; i < M - 1; i++) {
            double r, dr, ph = out->phi[i], rp, drp, rn, drn;
            if (i < nl) { rho_eval(&tp, Efp + ph, &r, &dr); }
            else if (i > nl) { rho_eval(&tn, Efp + ph, &r, &dr); }
            else {
                rho_eval(&tp, Efp + ph, &rp, &drp); rho_eval(&tn, Efp + ph, &rn, &drn);
                r = 0.5 * (rp + rn); dr = 0.5 * (drp + drn);
            }
            F[i] = ((out->phi[i + 1] - ph) / (out->x[i + 1] - out->x[i]) - (ph - out->phi[i - 1]) / (out->x[i] - out->x[i - 1])) / hc[i] + kq * r;
            diag[i] = bd[i] + kq * dr;
        }

        double *dg = malloc(M * sizeof(double));
        dg[1] = diag[1];
        rhs[1] = -F[1];
        for (int i = 2; i < M - 1; i++) {
            double m = aa[i] / dg[i - 1];
            dg[i] = diag[i] - m * cc[i - 1];
            rhs[i] = -F[i] - m * rhs[i - 1];
        }
        double *del = F;
        del[M - 2] = rhs[M - 2] / dg[M - 2];
        for (int i = M - 3; i >= 1; i--) del[i] = (rhs[i] - cc[i] * del[i + 1]) / dg[i];
        free(dg);
        dmax = 0.0;
        for (int i = 1; i < M - 1; i++) dmax = fmax(dmax, fabs(del[i]));
        double damp = (dmax > 0.1) ? 0.1 / dmax : 1.0;
        for (int i = 1; i < M - 1; i++) out->phi[i] += damp * del[i];
    }
    out->iters = it;
    out->resid = dmax;
    out->Vbi = Vbi;
    out->Emax = 0.0;
    double q_net = 0.0, q_abs = 0.0;
    for (int i = 0; i < M; i++) {
        int a = (i > 0) ? i - 1 : i, b = (i < M - 1) ? i + 1 : i;
        out->E[i] = -(out->phi[b] - out->phi[a]) / (out->x[b] - out->x[a]);
        out->Emax = fmax(out->Emax, fabs(out->E[i]));
        double u = Efp + out->phi[i], r, dr;
        out->nn[i] = mat_N(si->me, c->T) * fd_half((u - Eg) / Vt);
        out->pp[i] = mat_N(si->mh, c->T) * fd_half(-u / Vt);
        out->Ec[i] = Eg - out->phi[i] - Efp;
        out->Ev[i] = -out->phi[i] - Efp;
        if (i < nl) rho_eval(&tp, u, &r, &dr);
        else if (i > nl) rho_eval(&tn, u, &r, &dr);
        else { double r2, d2; rho_eval(&tp, u, &r, &dr); rho_eval(&tn, u, &r2, &d2); r = 0.5 * (r + r2); }
        q_net += r * hc[i]; q_abs += fabs(r) * hc[i];
    }
    out->neutrality = fabs(q_net) / q_abs;
    out->Emax_dep = QE * c->Na * xp / q->eps;
    free(F); free(bd); free(d); free(dl); free(aa); free(cc); free(hc); free(xs); free(tp.rho); free(tn.rho);
    return (dmax <= 1e-10) ? 0 : -1;
}

static double field_first_integral(const DiodeEq *q, double T, double phi0, int side)
{
    double Vt = KB_EV * T;
    if (side == 0) {
        double p0 = q->pp0, n0 = q->np0;
        double G = p0 * Vt * expm1(-phi0 / Vt) + n0 * Vt * expm1(phi0 / Vt) + (p0 - n0) * phi0;
        return sqrt(2.0 * QE * fmax(G, 0.0) / q->eps);
    }
    double psi = q->Vbi - phi0, p0 = q->pn0, n0 = q->nn0;
    double G = p0 * Vt * expm1(psi / Vt) + n0 * Vt * expm1(-psi / Vt) + (n0 - p0) * psi;
    return sqrt(2.0 * QE * fmax(G, 0.0) / q->eps);
}

static double poisson_phi_at_junction(const PoissonSol *ps, double *E0)
{
    int j = 0;
    for (int i = 1; i < ps->n; i++) if (fabs(ps->x[i]) < fabs(ps->x[j])) j = i;
    *E0 = fabs(ps->E[j]);
    return ps->phi[j];
}

static double ms_slope(const DiodeCfg *c, const DiodeEq *q, double v1, double v2)
{
    double W1, W2, xn, xp;
    diode_depletion(c, q, v1, &W1, &xn, &xp);
    diode_depletion(c, q, v2, &W2, &xn, &xp);
    double i1 = (W1 / q->eps) * (W1 / q->eps), i2 = (W2 / q->eps) * (W2 / q->eps);
    return (i2 - i1) / (v2 - v1);
}

static void cmd_pn(const DiodeCfg *c)
{
    printf("\n[8] silicon p-n junction: depletion, Mott-Schottky, 1D Poisson-Fermi-Dirac\n");
    DiodeEq q;
    diode_setup(c, &q);
    double Vt = KB_EV * c->T, Neff = c->Na * c->Nd / (c->Na + c->Nd);
    double Vbi_b = Vt * log(c->Na * c->Nd / (q.ni * q.ni));
    printf("   Na=%.1e Nd=%.1e cm^-3, T=%.0f K\n", c->Na, c->Nd, c->T);
    printf("   V_bi: exact FD (E_F,n - E_F,p) = %.4f V, Boltzmann kT ln(NaNd/ni^2) = %.4f V\n", q.Vbi, Vbi_b);

    printf("   %7s  %9s  %9s  %9s  %11s  %11s  %11s\n", "Va (V)", "W (um)", "xp (um)", "xn (um)", "Emax (V/cm)", "Cj (nF/cm2)", "1/Cj^2");
    FILE *f = open_out("pn_bias_sweep.csv");
    fprintf(f, "Va_V,W_cm,xp_cm,xn_cm,Emax_Vcm,Cj_Fcm2,invCj2_cm4F2\n");
    for (int k = 0; k <= 60; k++) {
        double Va = -5.0 + 5.5 * k / 60.0, W, xn, xp;
        diode_depletion(c, &q, Va, &W, &xn, &xp);
        double Em = QE * c->Na * xp / q.eps, Cj = q.eps / W;
        fprintf(f, "%.4f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n", Va, W, xp, xn, Em, Cj, 1.0 / (Cj * Cj));
        if (k % 10 == 0) printf("   %+7.2f  %9.4f  %9.4f  %9.4f  %11.3e  %11.3f  %11.3e\n", Va, W * 1e4, xp * 1e4, xn * 1e4, Em, Cj * 1e9, 1.0 / (Cj * Cj));
    }
    fclose(f);
    double slope = ms_slope(c, &q, -4.0, -1.0);
    printf("   Mott-Schottky: d(1/C^2)/dV = %.4e, analytic -2/(q eps Neff) = %.4e -> extracted Neff = %.3e (true %.3e) cm^-3\n",
           slope, -2.0 / (QE * q.eps * Neff), 2.0 / (QE * q.eps * fabs(slope)), Neff);

    PoissonSol ps;
    int rc = poisson_fd(c, &q, &ps);
    printf("   Poisson-FD (%d pts, refined at the junction): %s after %d Newton iterations, last step %.1e V, charge neutrality residual %.1e\n",
           ps.n, rc == 0 ? "converged" : "NOT converged", ps.iters, ps.resid, ps.neutrality);
    double ratio = ps.Emax / ps.Emax_dep;
    printf("   peak field: Poisson-FD %.4e V/cm vs depletion approximation %.4e V/cm (ratio %.3f)\n", ps.Emax, ps.Emax_dep, ratio);
    if (ratio < 1.0)
        printf("   ratio < 1: Debye-tail smoothing of the depletion edges lowers the peak field.\n");
    else
        printf("   ratio > 1: the heavily doped side has a Debye length longer than its depletion width, so carriers spill across\n"
               "   the abrupt junction and form an interface dipole layer that the depletion approximation cannot describe.\n");
    double E0, phi0 = poisson_phi_at_junction(&ps, &E0);
    printf("   independent check, exact first integral of Poisson at phi(0)=%.4f V: E(0) = %.4e (p side), %.4e (n side), solver %.4e V/cm\n",
           phi0, field_first_integral(&q, c->T, phi0, 0), field_first_integral(&q, c->T, phi0, 1), E0);
    FILE *g = open_out("pn_band_bending.csv");
    fprintf(g, "x_cm,phi_poisson_V,phi_depletion_V,E_Vcm,Ec_minus_Ef_eV,Ev_minus_Ef_eV,n_cm3,p_cm3\n");
    double W, xn, xp;
    diode_depletion(c, &q, 0.0, &W, &xn, &xp);
    for (int i = 0; i < ps.n; i++)
        fprintf(g, "%.6e,%.8f,%.8f,%.6e,%.6f,%.6f,%.6e,%.6e\n", ps.x[i], ps.phi[i],
                diode_phi(c, &q, q.Vbi, xn, xp, fmax(-xp, fmin(ps.x[i], xn))), ps.E[i], ps.Ec[i], ps.Ev[i], ps.nn[i], ps.pp[i]);
    fclose(g);
    poisson_free(&ps);
}

static void check(const char *name, int ok, double got, double want)
{
    printf("  [%s] %-58s got %-12.6g want %.6g\n", ok ? "PASS" : "FAIL", name, got, want);
    if (!ok) failures++;
}

static void cmd_selftest(void)
{
    printf("\n[selftest] comparison with analytic results\n");
    const double tcr = tc_gas();
    double mu, got, want;

    mu = solve_mu_gas(FD, 0.02); want = 1.0 - PI * PI / 12.0 * 0.02 * 0.02;
    check("FD mu(T) Sommerfeld, t=0.02", fabs(mu - want) < 1e-5, mu, want);
    got = gas_moment(FD, 1.0, 0.005, 0);
    check("FD density at mu=E_F, t=0.005 -> 1", fabs(got - 1.0) < 1e-4, got, 1.0);
    got = cv_gas(FD, 0.02); want = PI * PI / 2.0 * 0.02;
    check("FD Cv linear in T, t=0.02", fabs(got / want - 1.0) < 0.03, got, want);

    got = gas_moment(BE, 0.0, tcr, 0);
    check("BE: N(mu=0) = 1 exactly at Tc = 0.4361 eps0", fabs(got - 1.0) < 1e-6, got, 1.0);
    got = 1.0 - gas_moment(BE, 0.0, 0.3, 0); want = 1.0 - pow(0.3 / tcr, 1.5);
    check("BE condensate fraction 1-(T/Tc)^1.5 at t=0.3", fabs(got - want) < 1e-6, got, want);
    mu = solve_mu_gas(BE, 1.001 * tcr);
    check("BE mu -> 0^- just above Tc", mu <= 0.0 && fabs(mu) < 1e-3, mu, 0.0);
    got = cv_gas(BE, tcr); want = 3.75 * 1.341487257 / ZETA32;
    check("BE Cv(Tc) = 15 zeta(5/2) / 4 zeta(3/2)", fabs(got / want - 1.0) < 0.02, got, want);

    mu = solve_mu_gas(MB, 50.0); want = mu_mb(50.0);
    check("MB mu numeric vs closed form, t=50", fabs(mu - want) / 50.0 < 1e-8, mu, want);
    double t = 200.0, mF = solve_mu_gas(FD, t), mB = solve_mu_gas(BE, t);
    check("classical limit t=200: |mu_FD-mu_MB|/kT < 1e-3", fabs(mF - mu_mb(t)) / t < 1e-3, fabs(mF - mu_mb(t)) / t, 0.0);
    check("classical limit t=200: |mu_BE-mu_MB|/kT < 1e-3", fabs(mB - mu_mb(t)) / t < 1e-3, fabs(mB - mu_mb(t)) / t, 0.0);
    t = 2.0; mF = solve_mu_gas(FD, t); mB = solve_mu_gas(BE, t);
    check("ordering at fixed n,T: mu_BE < mu_MB < mu_FD", mB < mu_mb(t) && mu_mb(t) < mF, mB, mF);
    t = 1.0;
    double pF = (2.0 / 3.0) * u_gas(FD, t) / t, pB = (2.0 / 3.0) * u_gas(BE, t) / t;
    check("PV/NkT: FD > 1 > BE", pF > 1.0 && pB < 1.0, pF, pB);

    SemiState s = semi_solve(&MATS[0], 300.0, 0.0, 0.0);
    check("Si n_i(300 K) in 0.7e10..1.5e10 cm^-3", s.n > 7e9 && s.n < 1.5e10, s.n, 1.0e10);
    want = 0.75 * KB_EV * 300.0 * log(MATS[0].mh / MATS[0].me);
    got = s.Ef - 0.5 * mat_Eg(&MATS[0], 300.0);
    check("Si intrinsic Ef - Eg/2 = (3/4) kT ln(mh/me)", fabs(got - want) < 1e-3, got, want);
    check("intrinsic: n = p", fabs(s.n - s.p) / s.n < 1e-6, s.n / s.p, 1.0);
    got = fd_half(30.0); want = 4.0 / (3.0 * sqrt(PI)) * pow(30.0, 1.5) * (1.0 + PI * PI / (8.0 * 900.0));
    check("F_1/2(30) vs Sommerfeld expansion", fabs(got / want - 1.0) < 1e-4, got, want);
    got = fd_half(-8.0); want = exp(-8.0);
    check("F_1/2(-8) -> exp(-8) (Boltzmann limit)", fabs(got / want - 1.0) < 2e-3, got, want);

    s = semi_solve(&MATS[0], 300.0, 1e15, 0.0);
    double kT = KB_EV * 300.0, Eg = mat_Eg(&MATS[0], 300.0);
    double rho = fabs(semi_charge(&MATS[0], 300.0, s.Ef, 1e15, 0.0, NULL)) / 1e15;
    check("n-Si 1e15 @300K: charge neutrality residual", rho < 1e-6, rho, 0.0);
    check("n-Si 1e15 @300K: n = Nd (full ionization)", fabs(s.n / 1e15 - 1.0) < 1e-3, s.n, 1e15);
    s = semi_solve(&MATS[0], 300.0, 1e20, 0.0);
    double nB = mat_N(MATS[0].me, 300.0) * exp((s.Ef - Eg) / kT);
    check("n-Si 1e20: Ef above Ec, Boltzmann overestimates n (>1.5x)", s.Ef > Eg && nB / s.n > 1.5, nB / s.n, 1.5);
    s = semi_solve(&MATS[0], 25.0, 1e15, 0.0);
    check("n-Si 1e15 @25K: freeze-out (<50% ionized)", s.Ndp / 1e15 < 0.5, s.Ndp / 1e15, 0.5);

    {
        double Ef = Eg - 0.15, Cc = dos_coeff(MATS[0].me), sum = 0.0;
        const int n = 4000;
        double umax = sqrt(1.0), h = umax / n;
        for (int i = 0; i <= n; i++) {
            double u = i * h, E = Eg + u * u;
            double fv = 2.0 * u * Cc * u * occ_x(FD, (E - Ef) / kT);
            sum += ((i == 0 || i == n) ? 1.0 : ((i & 1) ? 4.0 : 2.0)) * fv;
        }
        sum *= h / 3.0;
        want = mat_N(MATS[0].me, 300.0) * fd_half((Ef - Eg) / kT);
        check("int g_c(E) f(E) dE = Nc F_1/2(eta)", fabs(sum / want - 1.0) < 1e-3, sum, want);
    }

    {
        const int N = 100;
        const double T = 30.0;
        StateSet ss = make_states(14);
        double *occE = malloc((ss.Emax + 1) * sizeof(double));
        rng_seed(2024);
        for (int k = 0; k < 3; k++) {
            double muk = solve_mu_discrete((Stat)k, &ss, N, T);
            McOut r = run_mc((Stat)k, &ss, N, T, 3000, 60000, occE);
            double ugc = energy_discrete((Stat)k, &ss, muk, T) / N;
            char label[96];
            if (k == BE) {
                double n0x, Ux;
                exact_bose(&ss, N, T, &n0x, &Ux);
                snprintf(label, sizeof label, "MC vs EXACT canonical U/N, BE, N=100, T=30");
                check(label, fabs(r.U / Ux - 1.0) < 0.015, r.U / N, Ux / N);
                snprintf(label, sizeof label, "MC vs EXACT canonical n0, BE, N=100, T=30");
                check(label, fabs(r.n0 / n0x - 1.0) < 0.10, r.n0, n0x);
                exact_bose(&ss, N, 20.0, &n0x, &Ux);
                McOut r2 = run_mc(BE, &ss, N, 20.0, 3000, 100000, occE);
                snprintf(label, sizeof label, "MC vs EXACT canonical U/N, BE, N=100, T=20");
                check(label, fabs(r2.U / Ux - 1.0) < 0.015, r2.U / N, Ux / N);
                snprintf(label, sizeof label, "MC vs EXACT canonical n0, BE, N=100, T=20");
                check(label, fabs(r2.n0 / n0x - 1.0) < 0.10, r2.n0, n0x);
            } else {
                snprintf(label, sizeof label, "MC vs grand-canonical U/N, %s, N=100, T=30", stat_name[k]);
                check(label, fabs(r.U / N / ugc - 1.0) < 0.04, r.U / N, ugc);
            }
        }
        double fdmu = solve_mu_discrete(FD, &ss, N, 5.0);
        McOut r = run_mc(FD, &ss, N, 5.0, 2000, 10000, occE);
        double n0gc = occ_x(FD, (ss.E[ss.sorted[0]] - fdmu) / 5.0);
        check("FD ground state filled at T=5 (n0 -> 1, MC vs GC)", r.n0 > 0.97 && fabs(r.n0 - n0gc) < 0.03, r.n0, n0gc);
        r = run_mc(BE, &ss, N, 4.0, 2000, 10000, occE);
        check("BE at T=4: ground state holds most particles (BEC)", r.n0 > 0.8 * N, r.n0, (double)N);
        free(occE);
        free_states(&ss);
    }

    {
        DiodeCfg c = diode_default();
        DiodeEq q;
        diode_setup(&c, &q);
        const double vs[4] = { -3.0, -0.5, 0.2, 0.45 };
        for (int k = 0; k < 4; k++) {
            double a = diode_Jsrh(&c, &q, vs[k]), b = diode_Jsrh_brute(&c, &q, vs[k]);
            char label[96];
            snprintf(label, sizeof label, "SRH integral: peak-clustered GL vs brute Simpson, Va=%+.2f", vs[k]);
            check(label, fabs(a / b - 1.0) < 2e-3, a, b);
        }
        double Vt = KB_EV * c.T, W, xn, xp;
        diode_depletion(&c, &q, 0.2, &W, &xn, &xp);
        double phi_pk = 0.5 * (Vt * (2.0 * log(q.pp0) - log(q.ni2)) - 0.2);
        double Epk = sqrt(2.0 * QE * c.Na * phi_pk / q.eps);
        double closed = QE * PI * Vt / Epk * q.ni * sinh(0.2 / (2.0 * Vt)) / c.tau_n;
        got = diode_Jsrh(&c, &q, 0.2);
        check("SRH Va=0.2: closed form q pi (kT/qE_pk) U_max, 3%", fabs(got / closed - 1.0) < 0.03, got, closed);
        check("zero bias: J_tot = 0", diode_eval(&c, &q, 0.0).Jtot == 0.0, diode_eval(&c, &q, 0.0).Jtot, 0.0);
        DiodePt pr = diode_eval(&c, &q, -1.0);
        check("reverse: |J_SRH| > 100 |J_diff| (generation dominates)", fabs(pr.Jsrh) > 100.0 * fabs(pr.Jdiff), fabs(pr.Jsrh / pr.Jdiff), 100.0);

        for (int k = 0; k < 2; k++) {
            double Vj = (k == 0) ? -1.0 : -5.0, Wd, xnd, xpd;
            diode_depletion(&c, &q, Vj, &Wd, &xnd, &xpd);
            double Vbb = q.Vbi - Vj, phi_lo = Vt * log(q.pp0 / q.ni), phi_hi = Vbb - Vt * log(q.nn0 / q.ni);
            double x_lo = -xpd + sqrt(2.0 * q.eps * phi_lo / (QE * c.Na));
            double x_hi = xnd - sqrt(2.0 * q.eps * (Vbb - phi_hi) / (QE * c.Nd));
            double est = -QE * q.ni * (x_hi - x_lo) / (c.tau_n + c.tau_p), num = diode_Jsrh(&c, &q, Vj);
            char label[96];
            snprintf(label, sizeof label, "reverse generation: -q ni (W_gen)/2tau within 8%%, Va=%+.0f", Vj);
            check(label, fabs(num / est - 1.0) < 0.08, num, est);
        }
        got = diode_eval(&c, &q, -5.0).Jsrh / diode_eval(&c, &q, -1.0).Jsrh;
        check("reverse generation grows faster than the sqrt law of W alone (edge regions shrink)",
              got > sqrt((q.Vbi + 5.0) / (q.Vbi + 1.0)), got, sqrt((q.Vbi + 5.0) / (q.Vbi + 1.0)));
        got = diode_ideality(&c, &q, 0.15);
        check("low forward bias: SRH slope, 1.6 < n_eff < 2.0 at 0.15 V", got > 1.6 && got < 2.0, got, 2.0);
        got = diode_ideality(&c, &q, 0.6);
        check("high forward bias: n_eff -> 1 at 0.60 V", got > 0.99 && got < 1.02, got, 1.0);
        DiodePt p3 = diode_eval(&c, &q, 0.30);
        check("crossover: J_diff ~ J_SRH near 0.30 V", p3.Jdiff / p3.Jsrh > 0.5 && p3.Jdiff / p3.Jsrh < 2.0, p3.Jdiff / p3.Jsrh, 1.0);
        DiodeCfg fast = c; fast.tau_n = fast.tau_p = 1e-7;
        DiodeEq qf; diode_setup(&fast, &qf);
        check("10x shorter lifetime: crossover moves to higher V (J_SRH/J_diff larger at 0.30 V)",
              diode_eval(&fast, &qf, 0.30).Jsrh / diode_eval(&fast, &qf, 0.30).Jdiff > p3.Jsrh / p3.Jdiff,
              diode_eval(&fast, &qf, 0.30).Jsrh / diode_eval(&fast, &qf, 0.30).Jdiff, p3.Jsrh / p3.Jdiff);
        DiodeCfg rs = c; rs.Rs = 200.0;
        DiodePt pq = diode_eval(&rs, &q, 0.70);
        check("series resistance: V_j < V_a - 10 mV at 0.70 V", pq.Vj < 0.69, pq.Vj, 0.69);
        got = diode_ideality(&rs, &q, 0.70);
        check("series resistance: n_eff > 1.5 at 0.70 V", got > 1.5, got, 1.5);
        check("Va = Vj + I Rs consistency", fabs(pq.Vj + pq.Itot * 200.0 - 0.70) < 1e-6, pq.Vj + pq.Itot * 200.0, 0.70);
    }

    {
        DiodeCfg c = diode_default();
        DiodeEq q;
        diode_setup(&c, &q);
        double W, xn, xp;
        diode_depletion(&c, &q, -2.0, &W, &xn, &xp);
        check("depletion: Na xp = Nd xn", fabs(c.Na * xp / (c.Nd * xn) - 1.0) < 1e-12, c.Na * xp, c.Nd * xn);
        check("depletion: W = xp + xn", fabs(W / (xp + xn) - 1.0) < 1e-12, W, xp + xn);
        double Neff = c.Na * c.Nd / (c.Na + c.Nd);
        got = ms_slope(&c, &q, -4.0, -1.0); want = -2.0 / (QE * q.eps * Neff);
        check("Mott-Schottky slope = -2/(q eps Neff)", fabs(got / want - 1.0) < 1e-9, got, want);
        double Vb_boltz = KB_EV * c.T * log(c.Na * c.Nd / (q.ni * q.ni));
        check("V_bi: exact FD within 2% of Boltzmann at moderate doping", fabs(q.Vbi / Vb_boltz - 1.0) < 0.02, q.Vbi, Vb_boltz);
        DiodeCfg dg = c; dg.Na = 1e20; dg.Nd = 1e20;
        DiodeEq qd; diode_setup(&dg, &qd);
        check("degenerate p++/n++: V_bi > E_g/q", qd.Vbi > mat_Eg(&MATS[0], 300.0), qd.Vbi, mat_Eg(&MATS[0], 300.0));
        PoissonSol ps;
        int rc = poisson_fd(&c, &q, &ps);
        check("Poisson-FD: Newton converged", rc == 0, ps.resid, 1e-10);
        check("Poisson-FD: phi = 0 in p bulk, V_bi in n bulk",
              fabs(ps.phi[0]) < 1e-12 && fabs(ps.phi[ps.n - 1] - q.Vbi) < 1e-12, ps.phi[ps.n - 1], q.Vbi);
        int mono = 1;
        for (int i = 1; i < ps.n; i++) if (ps.phi[i] < ps.phi[i - 1] - 1e-12) mono = 0;
        check("Poisson-FD: potential monotonic", mono, mono, 1.0);
        check("Poisson-FD: overall charge neutrality (|sum rho| / sum |rho| < 1e-3)", ps.neutrality < 1e-3, ps.neutrality, 0.0);
        check("Poisson-FD: peak field 0.9-1.0 x depletion approximation (Debye-tail softening)",
              ps.Emax < ps.Emax_dep && ps.Emax > 0.9 * ps.Emax_dep, ps.Emax / ps.Emax_dep, 1.0);
        check("Poisson-FD: p = neutral-region p0 deep in p side", fabs(ps.pp[2] / q.pp0 - 1.0) < 2e-3, ps.pp[2], q.pp0);
        check("Poisson-FD: n = neutral-region n0 deep in n side", fabs(ps.nn[ps.n - 3] / q.nn0 - 1.0) < 2e-3, ps.nn[ps.n - 3], q.nn0);
        {
            double E0, phi0 = poisson_phi_at_junction(&ps, &E0);
            double Ep = field_first_integral(&q, c.T, phi0, 0), En = field_first_integral(&q, c.T, phi0, 1);
            check("Poisson-FD: E(0) equals exact first integral from the p side (3%)", fabs(E0 / Ep - 1.0) < 0.03, E0, Ep);
            check("Poisson-FD: first integrals from p and n sides agree at the junction (3%)", fabs(Ep / En - 1.0) < 0.03, Ep, En);
        }
        poisson_free(&ps);
        {
            DiodeCfg ca = c; ca.Na = 1e15; ca.Nd = 1e19; ca.T = 400.0;
            DiodeEq qa; diode_setup(&ca, &qa);
            PoissonSol pa;
            int rca = poisson_fd(&ca, &qa, &pa);
            double E0, phi0 = poisson_phi_at_junction(&pa, &E0);
            double Ep = field_first_integral(&qa, ca.T, phi0, 0), En = field_first_integral(&qa, ca.T, phi0, 1);
            check("asymmetric 1e15/1e19 @400K: Newton converged", rca == 0, pa.resid, 1e-10);
            check("asymmetric: interface dipole raises peak field > 3x depletion approximation", pa.Emax > 3.0 * pa.Emax_dep, pa.Emax / pa.Emax_dep, 3.0);
            check("asymmetric: E(0) equals exact first integral from the p side (8%)", fabs(E0 / Ep - 1.0) < 0.08, E0, Ep);
            check("asymmetric: first integrals from p and n sides agree (10%)", fabs(Ep / En - 1.0) < 0.10, Ep, En);
            poisson_free(&pa);
        }
    }
    printf("\n  %s (%d failure%s)\n", failures ? "SOME CHECKS FAILED" : "ALL CHECKS PASSED", failures, failures == 1 ? "" : "s");
}

static void usage(void)
{
    printf("Bose-Einstein vs Fermi-Dirac statistics simulator\n\n"
           "usage: quantum_stats <mode> [options]\n\n"
           "modes:\n"
           "  occupation   f(x) for FD, BE, MB\n"
           "  temperature  f(E) of the 3D gas at several T\n"
           "  mu           mu(T), U(T), Cv(T), condensate fraction\n"
           "  classical    approach to the classical limit\n"
           "  scales       E_F and T_BEC for real systems\n"
           "  mc           Monte Carlo occupation at one temperature\n"
           "  mcscan       Monte Carlo temperature scan (finite-size BEC)\n"
           "  semi         electrons/holes in Si, Ge, GaAs\n"
           "  pn           p-n junction: V_bi, depletion, Mott-Schottky, Poisson-FD solver\n"
           "  diode        Shockley + SRH diode I-V, ideality factor, series resistance\n"
           "  menu         interactive menu with custom inputs\n"
           "  all          everything above except menu\n"
           "  selftest     check against analytic results\n\n"
           "options:\n"
           "  -o DIR     output directory for CSV files (default: out)\n"
           "  -N INT     number of particles for mc / mcscan (default 100)\n"
           "  -T FLOAT   temperature for mc, in units of E1 (default 20)\n"
           "  -nmax INT  box levels per axis for mc (default 14 -> 2744 states)\n"
           "  -seed INT  random seed (default 12345)\n"
           "  -Na X -Nd X   acceptor / donor doping for pn, diode [cm^-3] (default 1e16, 1e17)\n"
           "  -Tk X         temperature for pn, diode [K] (default 300)\n"
           "  -tau X        SRH lifetime for diode [s] (default 1e-6)\n"
           "  -Rs X         series resistance for diode [Ohm] (default 0)\n"
           "  -area X       diode area [cm^2] (default 1e-4)\n"
           "  -dEt X        trap level E_t - E_i [eV] (default 0)\n");
}

static double ask(const char *prompt, double def)
{
    char buf[128];
    printf("%s [%g]: ", prompt, def);
    fflush(stdout);
    if (!fgets(buf, sizeof buf, stdin)) return def;
    char *end;
    double v = strtod(buf, &end);
    return (end == buf) ? def : v;
}

static int diode_cfg_ok(const DiodeCfg *c)
{
    return c->Na > 0 && c->Nd > 0 && c->T > 10 && c->tau_n > 0 && c->tau_p > 0 && c->area > 0 && c->Rs >= 0;
}

static void menu(int N, double T, int nmax, DiodeCfg dc)
{
    for (;;) {
        printf("\n=== Bose-Einstein vs Fermi-Dirac simulator ===\n"
               "  1 occupation numbers      2 temperature dependence   3 mu(T), U, Cv, condensate\n"
               "  4 classical limit         5 Fermi energy / T_BEC     6 Monte Carlo (one T)\n"
               "  7 Monte Carlo T scan      8 semiconductors           9 p-n junction (custom)\n"
               " 10 diode I-V (custom)     11 everything               0 exit\n"
               "choice: ");
        int ch;
        if (scanf("%d", &ch) != 1) return;
        { int c; while ((c = getchar()) != '\n' && c != EOF) { } }
        if (ch == 0) return;
        if (ch == 1) cmd_occupation();
        else if (ch == 2) cmd_temperature();
        else if (ch == 3) cmd_mu();
        else if (ch == 4) cmd_classical();
        else if (ch == 5) cmd_scales();
        else if (ch == 6) {
            int n = (int)ask("particles N", N);
            double t = ask("temperature [E1/k]", T);
            if (n >= 1 && n < nmax * nmax * nmax && t > 0) cmd_mc(n, t, nmax); else printf("invalid input\n");
        }
        else if (ch == 7) cmd_mcscan(N, nmax);
        else if (ch == 8) cmd_semi();
        else if (ch == 9 || ch == 10) {
            dc.Na = ask("p-side Na [cm^-3]", dc.Na);
            dc.Nd = ask("n-side Nd [cm^-3]", dc.Nd);
            dc.T = ask("temperature [K]", dc.T);
            if (ch == 10) {
                dc.tau_n = dc.tau_p = ask("SRH lifetime tau [s]", dc.tau_n);
                dc.area = ask("area [cm^2]", dc.area);
                dc.Rs = ask("series resistance Rs [Ohm]", dc.Rs);
                dc.dEt = ask("trap level Et-Ei [eV]", dc.dEt);
            }
            if (!diode_cfg_ok(&dc)) { printf("invalid input\n"); continue; }
            if (ch == 9) cmd_pn(&dc); else cmd_diode(&dc);
        }
        else if (ch == 11) {
            cmd_occupation(); cmd_temperature(); cmd_mu(); cmd_classical(); cmd_scales();
            cmd_mc(N, T, nmax); cmd_mcscan(N, nmax); cmd_semi(); cmd_pn(&dc); cmd_diode(&dc);
        }
    }
}

int main(int argc, char **argv)
{
    const char *cmd = (argc > 1) ? argv[1] : "help";
    int N = 100, nmax = 14;
    double T = 20.0;
    uint64_t seed = 12345;
    DiodeCfg dc = diode_default();
    for (int i = 2; i < argc; i++) {
        if (!strcmp(argv[i], "-o") && i + 1 < argc) outdir = argv[++i];
        else if (!strcmp(argv[i], "-N") && i + 1 < argc) N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-T") && i + 1 < argc) T = atof(argv[++i]);
        else if (!strcmp(argv[i], "-nmax") && i + 1 < argc) nmax = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-seed") && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-Na") && i + 1 < argc) dc.Na = atof(argv[++i]);
        else if (!strcmp(argv[i], "-Nd") && i + 1 < argc) dc.Nd = atof(argv[++i]);
        else if (!strcmp(argv[i], "-Tk") && i + 1 < argc) dc.T = atof(argv[++i]);
        else if (!strcmp(argv[i], "-tau") && i + 1 < argc) dc.tau_n = dc.tau_p = atof(argv[++i]);
        else if (!strcmp(argv[i], "-Rs") && i + 1 < argc) dc.Rs = atof(argv[++i]);
        else if (!strcmp(argv[i], "-area") && i + 1 < argc) dc.area = atof(argv[++i]);
        else if (!strcmp(argv[i], "-dEt") && i + 1 < argc) dc.dEt = atof(argv[++i]);
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    if (N < 1 || nmax < 2 || N >= nmax * nmax * nmax || T <= 0.0) {
        fprintf(stderr, "invalid N / nmax / T (need N < nmax^3 so fermions fit)\n");
        return 2;
    }
    if (!diode_cfg_ok(&dc)) {
        fprintf(stderr, "invalid diode parameters (need Na, Nd, tau, area > 0, T > 10 K, Rs >= 0)\n");
        return 2;
    }
    mkdir(outdir, 0755);
    rng_seed(seed);

    int all = !strcmp(cmd, "all");
    if (!strcmp(cmd, "help") || !strcmp(cmd, "-h") || !strcmp(cmd, "--help")) { usage(); return 0; }
    if (!strcmp(cmd, "menu")) { menu(N, T, nmax, dc); return 0; }
    int known = all;
    if (all || !strcmp(cmd, "occupation"))  { cmd_occupation();  known = 1; }
    if (all || !strcmp(cmd, "temperature")) { cmd_temperature(); known = 1; }
    if (all || !strcmp(cmd, "mu"))          { cmd_mu();          known = 1; }
    if (all || !strcmp(cmd, "classical"))   { cmd_classical();   known = 1; }
    if (all || !strcmp(cmd, "scales"))      { cmd_scales();      known = 1; }
    if (all || !strcmp(cmd, "mc"))          { cmd_mc(N, T, nmax); known = 1; }
    if (all || !strcmp(cmd, "mcscan"))      { cmd_mcscan(N, nmax); known = 1; }
    if (all || !strcmp(cmd, "semi"))        { cmd_semi();        known = 1; }
    if (all || !strcmp(cmd, "pn"))          { cmd_pn(&dc);       known = 1; }
    if (all || !strcmp(cmd, "diode"))       { cmd_diode(&dc);    known = 1; }
    if (!strcmp(cmd, "selftest"))           { cmd_selftest();    known = 1; }
    if (!known) { fprintf(stderr, "unknown mode '%s'\n\n", cmd); usage(); return 2; }
    return failures ? 1 : 0;
}
