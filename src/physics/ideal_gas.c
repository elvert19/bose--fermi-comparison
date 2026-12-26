#include "ideal_gas.h"
#include "constants.h"
#include <math.h>

double tc_gas(void)
{
    return pow(4.0 / (3.0 * sqrt(PI) * ZETA32), 2.0 / 3.0);
}

double gas_moment(Stat s, double mu, double t, int p)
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

double solve_mu_gas(Stat s, double t)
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

double mu_mb(double t) { return t * log(4.0 / (3.0 * sqrt(PI) * pow(t, 1.5))); }

double u_gas(Stat s, double t)
{
    if (s == MB) return 1.5 * t;
    return gas_moment(s, solve_mu_gas(s, t), t, 1);
}
double cv_gas(Stat s, double t)
{
    if (s == MB) return 1.5;
    double h = 0.01 * t;
    return (u_gas(s, t + h) - u_gas(s, t - h)) / (2.0 * h);
}

double degeneracy(double t, int gs) { return gs * 4.0 / (3.0 * sqrt(PI)) * pow(t, -1.5); }
