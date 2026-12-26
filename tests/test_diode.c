#include "harness.h"
#include "suites.h"
#include "constants.h"
#include "diode.h"
#include <math.h>
#include <stdio.h>

void test_diode(void)
{
    double got;
    {
        DiodeCfg c = diode_default();
        Diode d = diode_init(&c);
        const JunctionEq q = d.eq;
        const double vs[4] = { -3.0, -0.5, 0.2, 0.45 };
        for (int k = 0; k < 4; k++) {
            double a = diode_jsrh(&d, vs[k]), b = diode_jsrh_reference(&d, vs[k]);
            char label[96];
            snprintf(label, sizeof label, "SRH integral: peak-clustered GL vs brute Simpson, Va=%+.2f", vs[k]);
            check(label, fabs(a / b - 1.0) < 2e-3, a, b);
        }
        double Vt = KB_EV * c.j.T, W, xn, xp;
        junction_depletion(&c.j, &q, 0.2, &W, &xn, &xp);
        double phi_pk = 0.5 * (Vt * (2.0 * log(q.pp0) - log(q.ni2)) - 0.2);
        double Epk = sqrt(2.0 * QE * c.j.Na * phi_pk / q.eps);
        double closed = QE * PI * Vt / Epk * q.ni * sinh(0.2 / (2.0 * Vt)) / c.tau_n;
        got = diode_jsrh(&d, 0.2);
        check("SRH Va=0.2: closed form q pi (kT/qE_pk) U_max, 3%", fabs(got / closed - 1.0) < 0.03, got, closed);
        check("zero bias: J_tot = 0", diode_eval(&d, 0.0).Jtot == 0.0, diode_eval(&d, 0.0).Jtot, 0.0);
        DiodePt pr = diode_eval(&d, -1.0);
        check("reverse: |J_SRH| > 100 |J_diff| (generation dominates)", fabs(pr.Jsrh) > 100.0 * fabs(pr.Jdiff), fabs(pr.Jsrh / pr.Jdiff), 100.0);

        for (int k = 0; k < 2; k++) {
            double Vj = (k == 0) ? -1.0 : -5.0, Wd, xnd, xpd;
            junction_depletion(&c.j, &q, Vj, &Wd, &xnd, &xpd);
            double Vbb = q.Vbi - Vj, phi_lo = Vt * log(q.pp0 / q.ni), phi_hi = Vbb - Vt * log(q.nn0 / q.ni);
            double x_lo = -xpd + sqrt(2.0 * q.eps * phi_lo / (QE * c.j.Na));
            double x_hi = xnd - sqrt(2.0 * q.eps * (Vbb - phi_hi) / (QE * c.j.Nd));
            double est = -QE * q.ni * (x_hi - x_lo) / (c.tau_n + c.tau_p), num = diode_jsrh(&d, Vj);
            char label[96];
            snprintf(label, sizeof label, "reverse generation: -q ni (W_gen)/2tau within 8%%, Va=%+.0f", Vj);
            check(label, fabs(num / est - 1.0) < 0.08, num, est);
        }
        got = diode_eval(&d, -5.0).Jsrh / diode_eval(&d, -1.0).Jsrh;
        check("reverse generation grows faster than the sqrt law of W alone (edge regions shrink)",
              got > sqrt((q.Vbi + 5.0) / (q.Vbi + 1.0)), got, sqrt((q.Vbi + 5.0) / (q.Vbi + 1.0)));
        got = diode_ideality(&d, 0.15);
        check("low forward bias: SRH slope, 1.6 < n_eff < 2.0 at 0.15 V", got > 1.6 && got < 2.0, got, 2.0);
        got = diode_ideality(&d, 0.6);
        check("high forward bias: n_eff -> 1 at 0.60 V", got > 0.99 && got < 1.02, got, 1.0);
        DiodePt p3 = diode_eval(&d, 0.30);
        check("crossover: J_diff ~ J_SRH near 0.30 V", p3.Jdiff / p3.Jsrh > 0.5 && p3.Jdiff / p3.Jsrh < 2.0, p3.Jdiff / p3.Jsrh, 1.0);
        DiodeCfg fast = c; fast.tau_n = fast.tau_p = 1e-7;
        Diode df = diode_init(&fast);
        check("10x shorter lifetime: crossover moves to higher V (J_SRH/J_diff larger at 0.30 V)",
              diode_eval(&df, 0.30).Jsrh / diode_eval(&df, 0.30).Jdiff > p3.Jsrh / p3.Jdiff,
              diode_eval(&df, 0.30).Jsrh / diode_eval(&df, 0.30).Jdiff, p3.Jsrh / p3.Jdiff);
        Diode dr = d; dr.cfg.Rs = 200.0;
        DiodePt pq = diode_eval(&dr, 0.70);
        check("series resistance: V_j < V_a - 10 mV at 0.70 V", pq.Vj < 0.69, pq.Vj, 0.69);
        got = diode_ideality(&dr, 0.70);
        check("series resistance: n_eff > 1.5 at 0.70 V", got > 1.5, got, 1.5);
        check("Va = Vj + I Rs consistency", fabs(pq.Vj + pq.Itot * 200.0 - 0.70) < 1e-6, pq.Vj + pq.Itot * 200.0, 0.70);
    }
}
