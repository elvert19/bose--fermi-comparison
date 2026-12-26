#include "harness.h"
#include "suites.h"
#include "constants.h"
#include "occupation.h"
#include "semiconductor.h"
#include <math.h>
#include <stddef.h>

void test_semiconductor(void)
{
    double got, want;
    SemiState s = semi_solve(&MATERIALS[0], 300.0, 0.0, 0.0);
    check("Si n_i(300 K) in 0.7e10..1.5e10 cm^-3", s.n > 7e9 && s.n < 1.5e10, s.n, 1.0e10);
    want = 0.75 * KB_EV * 300.0 * log(MATERIALS[0].mh / MATERIALS[0].me);
    got = s.Ef - 0.5 * mat_Eg(&MATERIALS[0], 300.0);
    check("Si intrinsic Ef - Eg/2 = (3/4) kT ln(mh/me)", fabs(got - want) < 1e-3, got, want);
    check("intrinsic: n = p", fabs(s.n - s.p) / s.n < 1e-6, s.n / s.p, 1.0);
    got = fd_half(30.0); want = 4.0 / (3.0 * sqrt(PI)) * pow(30.0, 1.5) * (1.0 + PI * PI / (8.0 * 900.0));
    check("F_1/2(30) vs Sommerfeld expansion", fabs(got / want - 1.0) < 1e-4, got, want);
    got = fd_half(-8.0); want = exp(-8.0);
    check("F_1/2(-8) -> exp(-8) (Boltzmann limit)", fabs(got / want - 1.0) < 2e-3, got, want);

    s = semi_solve(&MATERIALS[0], 300.0, 1e15, 0.0);
    double kT = KB_EV * 300.0, Eg = mat_Eg(&MATERIALS[0], 300.0);
    double rho = fabs(semi_charge(&MATERIALS[0], 300.0, s.Ef, 1e15, 0.0, NULL)) / 1e15;
    check("n-Si 1e15 @300K: charge neutrality residual", rho < 1e-6, rho, 0.0);
    check("n-Si 1e15 @300K: n = Nd (full ionization)", fabs(s.n / 1e15 - 1.0) < 1e-3, s.n, 1e15);
    s = semi_solve(&MATERIALS[0], 300.0, 1e20, 0.0);
    double nB = mat_N(MATERIALS[0].me, 300.0) * exp((s.Ef - Eg) / kT);
    check("n-Si 1e20: Ef above Ec, Boltzmann overestimates n (>1.5x)", s.Ef > Eg && nB / s.n > 1.5, nB / s.n, 1.5);
    s = semi_solve(&MATERIALS[0], 25.0, 1e15, 0.0);
    check("n-Si 1e15 @25K: freeze-out (<50% ionized)", s.Ndp / 1e15 < 0.5, s.Ndp / 1e15, 0.5);

    {
        double Ef = Eg - 0.15, Cc = dos_coeff(MATERIALS[0].me), sum = 0.0;
        const int n = 4000;
        double umax = sqrt(1.0), h = umax / n;
        for (int i = 0; i <= n; i++) {
            double u = i * h, E = Eg + u * u;
            double fv = 2.0 * u * Cc * u * occ_x(FD, (E - Ef) / kT);
            sum += ((i == 0 || i == n) ? 1.0 : ((i & 1) ? 4.0 : 2.0)) * fv;
        }
        sum *= h / 3.0;
        want = mat_N(MATERIALS[0].me, 300.0) * fd_half((Ef - Eg) / kT);
        check("int g_c(E) f(E) dE = Nc F_1/2(eta)", fabs(sum / want - 1.0) < 1e-3, sum, want);
    }
}
