#include "harness.h"
#include "suites.h"
#include "constants.h"
#include "pn_junction.h"
#include "poisson.h"
#include "semiconductor.h"
#include <math.h>

void test_junction(void)
{
    {
        JunctionCfg c = { 1e16, 1e17, 300.0 };
        JunctionEq q = junction_equilibrium(&c);
        double got, want;
        double W, xn, xp;
        junction_depletion(&c, &q, -2.0, &W, &xn, &xp);
        check("depletion: Na xp = Nd xn", fabs(c.Na * xp / (c.Nd * xn) - 1.0) < 1e-12, c.Na * xp, c.Nd * xn);
        check("depletion: W = xp + xn", fabs(W / (xp + xn) - 1.0) < 1e-12, W, xp + xn);
        double Neff = c.Na * c.Nd / (c.Na + c.Nd);
        got = junction_ms_slope(&c, &q, -4.0, -1.0); want = -2.0 / (QE * q.eps * Neff);
        check("Mott-Schottky slope = -2/(q eps Neff)", fabs(got / want - 1.0) < 1e-9, got, want);
        double Vb_boltz = KB_EV * c.T * log(c.Na * c.Nd / (q.ni * q.ni));
        check("V_bi: exact FD within 2% of Boltzmann at moderate doping", fabs(q.Vbi / Vb_boltz - 1.0) < 0.02, q.Vbi, Vb_boltz);
        JunctionCfg dg = c; dg.Na = 1e20; dg.Nd = 1e20;
        JunctionEq qd = junction_equilibrium(&dg);
        check("degenerate p++/n++: V_bi > E_g/q", qd.Vbi > mat_Eg(&MATERIALS[0], 300.0), qd.Vbi, mat_Eg(&MATERIALS[0], 300.0));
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
            double Ep = junction_field_first_integral(&q, c.T, phi0, 0), En = junction_field_first_integral(&q, c.T, phi0, 1);
            check("Poisson-FD: E(0) equals exact first integral from the p side (3%)", fabs(E0 / Ep - 1.0) < 0.03, E0, Ep);
            check("Poisson-FD: first integrals from p and n sides agree at the junction (3%)", fabs(Ep / En - 1.0) < 0.03, Ep, En);
        }
        poisson_free(&ps);
        {
            JunctionCfg ca = c; ca.Na = 1e15; ca.Nd = 1e19; ca.T = 400.0;
            JunctionEq qa = junction_equilibrium(&ca);
            PoissonSol pa;
            int rca = poisson_fd(&ca, &qa, &pa);
            double E0, phi0 = poisson_phi_at_junction(&pa, &E0);
            double Ep = junction_field_first_integral(&qa, ca.T, phi0, 0), En = junction_field_first_integral(&qa, ca.T, phi0, 1);
            check("asymmetric 1e15/1e19 @400K: Newton converged", rca == 0, pa.resid, 1e-10);
            check("asymmetric: interface dipole raises peak field > 3x depletion approximation", pa.Emax > 3.0 * pa.Emax_dep, pa.Emax / pa.Emax_dep, 3.0);
            check("asymmetric: E(0) equals exact first integral from the p side (8%)", fabs(E0 / Ep - 1.0) < 0.08, E0, Ep);
            check("asymmetric: first integrals from p and n sides agree (10%)", fabs(Ep / En - 1.0) < 0.10, Ep, En);
            poisson_free(&pa);
        }
    }
}
