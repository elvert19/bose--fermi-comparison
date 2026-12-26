#include "report.h"
#include "constants.h"
#include "occupation.h"
#include "semiconductor.h"
#include <math.h>

void report_semi(const ReportCtx *ctx)
{
    printf("\n[8] electrons and holes in semiconductors (full Fermi-Dirac statistics)\n");

    FILE *f = report_open(ctx, "semi_intrinsic.csv");
    fprintf(f, "material,T_K,Eg_eV,Nc_cm3,Nv_cm3,Ef_eV,Ef_minus_midgap_eV,ni_cm3,ni_boltzmann_cm3\n");
    for (int k = 0; k < 3; k++) {
        const Material *m = &MATERIALS[k];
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
        SemiState s = semi_solve(&MATERIALS[k], 300.0, 0.0, 0.0);
        printf("     %-5s Eg=%.3f eV  ni=%.3e cm^-3  Ef-Eg/2=%+.4f eV\n", MATERIALS[k].name,
               mat_Eg(&MATERIALS[k], 300.0), s.n, s.Ef - 0.5 * mat_Eg(&MATERIALS[k], 300.0));
    }

    struct { const char *label; double Nd, Na; } cases[] = {
        { "n-Si Nd=1e15", 1e15, 0 }, { "n-Si Nd=1e17", 1e17, 0 }, { "n-Si Nd=1e19", 1e19, 0 },
        { "n-Si Nd=1e20 (degenerate)", 1e20, 0 }, { "p-Si Na=1e16", 0, 1e16 },
    };
    const int nc = 5;
    const Material *si = MAT_SI;
    f = report_open(ctx, "semi_doped_si.csv");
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
    f = report_open(ctx, "semi_dos_occupation.csv");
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
