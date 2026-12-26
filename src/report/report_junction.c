#include "report.h"
#include "ascii_plot.h"
#include "constants.h"
#include "diode.h"
#include "poisson.h"
#include "pn_junction.h"
#include <math.h>

void report_pn(const ReportCtx *ctx, const JunctionCfg *c)
{
    printf("\n[8] silicon p-n junction: depletion, Mott-Schottky, 1D Poisson-Fermi-Dirac\n");
    JunctionEq q = junction_equilibrium(c);
    double Vt = KB_EV * c->T, Neff = c->Na * c->Nd / (c->Na + c->Nd);
    double Vbi_b = Vt * log(c->Na * c->Nd / (q.ni * q.ni));
    printf("   Na=%.1e Nd=%.1e cm^-3, T=%.0f K\n", c->Na, c->Nd, c->T);
    printf("   V_bi: exact FD (E_F,n - E_F,p) = %.4f V, Boltzmann kT ln(NaNd/ni^2) = %.4f V\n", q.Vbi, Vbi_b);

    printf("   %7s  %9s  %9s  %9s  %11s  %11s  %11s\n", "Va (V)", "W (um)", "xp (um)", "xn (um)", "Emax (V/cm)", "Cj (nF/cm2)", "1/Cj^2");
    FILE *f = report_open(ctx, "pn_bias_sweep.csv");
    fprintf(f, "Va_V,W_cm,xp_cm,xn_cm,Emax_Vcm,Cj_Fcm2,invCj2_cm4F2\n");
    for (int k = 0; k <= 60; k++) {
        double Va = -5.0 + 5.5 * k / 60.0, W, xn, xp;
        junction_depletion(c, &q, Va, &W, &xn, &xp);
        double Em = QE * c->Na * xp / q.eps, Cj = q.eps / W;
        fprintf(f, "%.4f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n", Va, W, xp, xn, Em, Cj, 1.0 / (Cj * Cj));
        if (k % 10 == 0) printf("   %+7.2f  %9.4f  %9.4f  %9.4f  %11.3e  %11.3f  %11.3e\n", Va, W * 1e4, xp * 1e4, xn * 1e4, Em, Cj * 1e9, 1.0 / (Cj * Cj));
    }
    fclose(f);
    double slope = junction_ms_slope(c, &q, -4.0, -1.0);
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
           phi0, junction_field_first_integral(&q, c->T, phi0, 0), junction_field_first_integral(&q, c->T, phi0, 1), E0);
    FILE *g = report_open(ctx, "pn_band_bending.csv");
    fprintf(g, "x_cm,phi_poisson_V,phi_depletion_V,E_Vcm,Ec_minus_Ef_eV,Ev_minus_Ef_eV,n_cm3,p_cm3\n");
    double W, xn, xp;
    junction_depletion(c, &q, 0.0, &W, &xn, &xp);
    for (int i = 0; i < ps.n; i++)
        fprintf(g, "%.6e,%.8f,%.8f,%.6e,%.6f,%.6f,%.6e,%.6e\n", ps.x[i], ps.phi[i],
                junction_phi(c, &q, q.Vbi, xn, xp, fmax(-xp, fmin(ps.x[i], xn))), ps.E[i], ps.Ec[i], ps.Ev[i], ps.nn[i], ps.pp[i]);
    fclose(g);
    poisson_free(&ps);
}

void report_diode(const ReportCtx *ctx, const DiodeCfg *c)
{
    printf("\n[9] silicon p-n diode: Shockley diffusion + depletion SRH + ideality factor\n");
    Diode d = diode_init(c);
    double Vt = KB_EV * c->j.T;
    printf("   Na=%.1e Nd=%.1e cm^-3, T=%.0f K, tau_n=%.1e s, tau_p=%.1e s, Rs=%.3g Ohm, area=%.1e cm^2\n",
           c->j.Na, c->j.Nd, c->j.T, c->tau_n, c->tau_p, c->Rs, c->area);
    printf("   n_i=%.3e cm^-3 | V_bi=%.4f V (Boltzmann: %.4f) | J0_diff=%.3e A/cm^2\n",
           d.eq.ni, d.eq.Vbi, Vt * log(c->j.Na * c->j.Nd / (d.eq.ni * d.eq.ni)), d.J0);
    printf("   %7s | %11s %11s %11s | %11s | %6s | %s\n", "Va (V)", "J_diff", "J_SRH", "J_tot", "I_tot (A)", "n_eff", "dominant");
    const double tab[] = { -5, -2, -0.5, -0.1, 0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70 };
    for (unsigned i = 0; i < sizeof tab / sizeof tab[0]; i++) {
        DiodePt p = diode_eval(&d, tab[i]);
        double ne = diode_ideality(&d, tab[i]);
        const char *dom = "zero bias";
        if (fabs(tab[i]) > 1e-12) {
            if (tab[i] < 0) dom = (fabs(p.Jsrh) > fabs(p.Jdiff)) ? "SRH generation" : "diffusion sat.";
            else dom = (p.Jsrh > 2 * p.Jdiff) ? "SRH recomb." : (p.Jdiff > 2 * p.Jsrh ? "Shockley" : "crossover");
        }
        if (ne > 0) printf("   %+7.2f | %+11.3e %+11.3e %+11.3e | %+11.3e | %6.3f | %s\n", p.Va, p.Jdiff, p.Jsrh, p.Jtot, p.Itot, ne, dom);
        else        printf("   %+7.2f | %+11.3e %+11.3e %+11.3e | %+11.3e |   --   | %s\n", p.Va, p.Jdiff, p.Jsrh, p.Jtot, p.Itot, dom);
    }

    DiodeCfg fcfg = *c; fcfg.tau_n = fcfg.tau_p = 0.1 * c->tau_n;
    Diode dfast = diode_init(&fcfg);
    Diode drs = d; drs.cfg.Rs = (c->Rs > 0.0) ? c->Rs : 200.0;
    FILE *f = report_open(ctx, "pn_diode_iv.csv");
    fprintf(f, "Va_V,Vj_V,J_diff_Acm2,J_SRH_Acm2,J_SRH_reverse_analytic_Acm2,J_tot_Acm2,I_tot_A,n_eff,n_eff_tau_div10,n_eff_with_Rs\n");
    enum { NF = 70 };
    double va[NF], jd[NF], jr[NF], jt[NF], n1[NF], n2[NF], n3[NF];
    for (int i = 0; i < 21; i++) {
        DiodePt p = diode_eval(&d, -5.0 + 0.25 * i);
        fprintf(f, "%.4f,%.6f,%.6e,%.6e,%.6e,%.6e,%.6e,nan,nan,nan\n", p.Va, p.Vj, p.Jdiff, p.Jsrh, p.Jsrh_rev_an, p.Jtot, p.Itot);
    }
    for (int i = 0; i < NF; i++) {
        double v = 0.05 + 0.70 * i / (NF - 1);
        DiodePt p = diode_eval(&d, v);
        va[i] = v; jd[i] = p.Jdiff; jr[i] = p.Jsrh; jt[i] = p.Jtot;
        n1[i] = diode_ideality(&d, v); n2[i] = diode_ideality(&dfast, v); n3[i] = diode_ideality(&drs, v);
        fprintf(f, "%.4f,%.6f,%.6e,%.6e,nan,%.6e,%.6e,%.5f,%.5f,%.5f\n", p.Va, p.Vj, p.Jdiff, p.Jsrh, p.Jtot, p.Itot, n1[i], n2[i], n3[i]);
    }
    fclose(f);
    printf("\n   ideality factor n_eff(Va):  Va     base   tau/10   Rs=%.0f Ohm\n", drs.cfg.Rs);
    for (int i = 4; i < NF; i += 8) printf("                              %5.3f  %6.3f  %6.3f  %6.3f\n", va[i], n1[i], n2[i], n3[i]);
    ascii_semilog_iv(va, jd, jr, jt, NF, -11.0, 2.0);
    printf("   reverse: generation current ~ sqrt(Vbi-Va) dominates the flat diffusion saturation; low forward bias:\n"
           "   recombination in the depletion region gives n ~ 2; higher bias: neutral-region diffusion, n -> 1;\n"
           "   with Rs the ideality rises again as part of the bias drops across the resistor.\n");
}
