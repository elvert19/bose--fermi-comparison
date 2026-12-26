#include "menu.h"
#include <stdio.h>
#include <stdlib.h>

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

void menu_run(const ReportCtx *ctx, const Options *o)
{
    const int N = o->N, nmax = o->nmax;
    const double T = o->T;
    DiodeCfg dc = o->diode;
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
        if (ch == 1) report_occupation(ctx);
        else if (ch == 2) report_temperature(ctx);
        else if (ch == 3) report_mu(ctx);
        else if (ch == 4) report_classical(ctx);
        else if (ch == 5) report_scales(ctx);
        else if (ch == 6) {
            int n = (int)ask("particles N", N);
            double t = ask("temperature [E1/k]", T);
            if (n >= 1 && n < nmax * nmax * nmax && t > 0) report_mc(ctx, n, t, nmax); else printf("invalid input\n");
        }
        else if (ch == 7) report_mcscan(ctx, N, nmax);
        else if (ch == 8) report_semi(ctx);
        else if (ch == 9 || ch == 10) {
            dc.j.Na = ask("p-side Na [cm^-3]", dc.j.Na);
            dc.j.Nd = ask("n-side Nd [cm^-3]", dc.j.Nd);
            dc.j.T = ask("temperature [K]", dc.j.T);
            if (ch == 10) {
                dc.tau_n = dc.tau_p = ask("SRH lifetime tau [s]", dc.tau_n);
                dc.area = ask("area [cm^2]", dc.area);
                dc.Rs = ask("series resistance Rs [Ohm]", dc.Rs);
                dc.dEt = ask("trap level Et-Ei [eV]", dc.dEt);
            }
            if (!diode_cfg_valid(&dc)) { printf("invalid input\n"); continue; }
            if (ch == 9) report_pn(ctx, &dc.j); else report_diode(ctx, &dc);
        }
        else if (ch == 11) {
            report_occupation(ctx); report_temperature(ctx); report_mu(ctx); report_classical(ctx); report_scales(ctx);
            report_mc(ctx, N, T, nmax); report_mcscan(ctx, N, nmax); report_semi(ctx); report_pn(ctx, &dc.j); report_diode(ctx, &dc);
        }
    }
}
