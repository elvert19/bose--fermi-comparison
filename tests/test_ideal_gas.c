#include "harness.h"
#include "suites.h"
#include "constants.h"
#include "ideal_gas.h"
#include "occupation.h"
#include <math.h>

void test_ideal_gas(void)
{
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
}
