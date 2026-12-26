#include "report.h"
#include "constants.h"
#include "ideal_gas.h"
#include "occupation.h"
#include "real_systems.h"
#include <math.h>

void report_occupation(const ReportCtx *ctx)
{
    printf("\n[1] occupation of a single state vs x = (E-mu)/kT\n");
    FILE *f = report_open(ctx, "occupation_vs_x.csv");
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

void report_temperature(const ReportCtx *ctx)
{
    printf("\n[2] temperature dependence of f(E) at fixed density\n");
    const double tcr = tc_gas();
    const double tF[] = { 0.0, 0.02, 0.1, 0.25, 0.5, 1.0, 2.0 };
    const double tB[] = { 0.2, tcr, 0.8, 1.5, 3.0 };
    const int nF = 7, nB = 5;
    double muF[7], muB[5];

    FILE *f = report_open(ctx, "fd_temperature.csv");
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

    f = report_open(ctx, "be_temperature.csv");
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

void report_mu(const ReportCtx *ctx)
{
    printf("\n[3] chemical potential mu(T), U(T), Cv(T), condensate fraction\n");
    const double tcr = tc_gas();
    FILE *f = report_open(ctx, "chemical_potential.csv");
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

void report_classical(const ReportCtx *ctx)
{
    printf("\n[4] classical limit (high T / low density)\n");
    FILE *f = report_open(ctx, "classical_limit.csv");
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

void report_scales(const ReportCtx *ctx)
{
    printf("\n[5] Fermi energy and Bose-Einstein condensation temperature (ideal-gas formulas)\n");
    FILE *f = report_open(ctx, "scales.csv");
    fprintf(f, "system,species,n_m3,E0_eV,T0_K,T_BEC_K\n");
    printf("   %-27s %-4s %-10s %-11s %-11s %s\n", "system", "type", "n [m^-3]", "E0 [eV]", "T_F or T_c [K]", "300K/T_F");
    for (int i = 0; i < REAL_SYSTEM_COUNT; i++) {
        const SystemSpec *s = &REAL_SYSTEMS[i];
        double E0 = system_fermi_energy(s);
        double Tc = system_bec_temperature(s);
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
