#include "semiconductor.h"
#include "constants.h"
#include <math.h>
#include <stddef.h>

const Material MATERIALS[MATERIAL_COUNT] = {
    { "Si",   1.170,  4.73e-4,  636.0, 1.08, 0.81, 0.045, 0.045, 3.7e18 },
    { "Ge",   0.7437, 4.774e-4, 235.0, 0.55, 0.37, 0.012, 0.0104, 1.5e17 },
    { "GaAs", 1.519,  5.405e-4, 204.0, 0.067, 0.53, 0.0058, 0.028, 1.0e16 },
};

static double screen(double N, double Nmott)
{
    return (N <= 0.0) ? 1.0 : fmax(0.0, 1.0 - cbrt(N / Nmott));
}

double mat_Eg(const Material *m, double T) { return m->Eg0 - m->alpha * T * T / (T + m->beta); }
double mat_N(double mstar, double T)
{
    return 2.0 * pow(2.0 * PI * mstar * M_E0 * KB * T / (H_PLANCK * H_PLANCK), 1.5) * 1e-6;
}

double fd_half(double eta)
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

double semi_charge(const Material *m, double T, double Ef, double Nd, double Na, SemiState *st)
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

SemiState semi_solve(const Material *m, double T, double Nd, double Na)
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

double dos_coeff(double mstar)
{
    return 1.0 / (2.0 * PI * PI) * pow(2.0 * mstar * M_E0 / (HBAR * HBAR), 1.5) * pow(QE, 1.5) * 1e-6;
}
