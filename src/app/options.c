#include "options.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int options_parse(int argc, char **argv, Options *o)
{
    o->mode = (argc > 1) ? argv[1] : "help";
    o->outdir = "out";
    o->N = 100;
    o->nmax = 14;
    o->T = 20.0;
    o->seed = 12345;
    o->diode = diode_default();
    for (int i = 2; i < argc; i++) {
        const int has_val = i + 1 < argc;
        if (!strcmp(argv[i], "-o") && has_val) o->outdir = argv[++i];
        else if (!strcmp(argv[i], "-N") && has_val) o->N = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-T") && has_val) o->T = atof(argv[++i]);
        else if (!strcmp(argv[i], "-nmax") && has_val) o->nmax = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-seed") && has_val) o->seed = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-Na") && has_val) o->diode.j.Na = atof(argv[++i]);
        else if (!strcmp(argv[i], "-Nd") && has_val) o->diode.j.Nd = atof(argv[++i]);
        else if (!strcmp(argv[i], "-Tk") && has_val) o->diode.j.T = atof(argv[++i]);
        else if (!strcmp(argv[i], "-tau") && has_val) o->diode.tau_n = o->diode.tau_p = atof(argv[++i]);
        else if (!strcmp(argv[i], "-Rs") && has_val) o->diode.Rs = atof(argv[++i]);
        else if (!strcmp(argv[i], "-area") && has_val) o->diode.area = atof(argv[++i]);
        else if (!strcmp(argv[i], "-dEt") && has_val) o->diode.dEt = atof(argv[++i]);
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    if (o->N < 1 || o->nmax < 2 || o->N >= o->nmax * o->nmax * o->nmax || o->T <= 0.0) {
        fprintf(stderr, "invalid N / nmax / T (need N < nmax^3 so fermions fit)\n");
        return 2;
    }
    if (!diode_cfg_valid(&o->diode)) {
        fprintf(stderr, "invalid diode parameters (need Na, Nd, tau, area > 0, T > 10 K, Rs >= 0)\n");
        return 2;
    }
    return 0;
}

void usage(void)
{
    printf("Bose-Einstein vs Fermi-Dirac statistics simulator\n\n"
           "usage: quantum_stats <mode> [options]\n\n"
           "modes:\n"
           "  occupation   f(x) for FD, BE, MB\n"
           "  temperature  f(E) of the 3D gas at several T\n"
           "  mu           mu(T), U(T), Cv(T), condensate fraction\n"
           "  classical    approach to the classical limit\n"
           "  scales       E_F and T_BEC for real systems\n"
           "  mc           Monte Carlo occupation at one temperature\n"
           "  mcscan       Monte Carlo temperature scan (finite-size BEC)\n"
           "  semi         electrons/holes in Si, Ge, GaAs\n"
           "  pn           p-n junction: V_bi, depletion, Mott-Schottky, Poisson-FD solver\n"
           "  diode        Shockley + SRH diode I-V, ideality factor, series resistance\n"
           "  menu         interactive menu with custom inputs\n"
           "  all          everything above except menu\n\n"
           "options:\n"
           "  -o DIR     output directory for CSV files (default: out)\n"
           "  -N INT     number of particles for mc / mcscan (default 100)\n"
           "  -T FLOAT   temperature for mc, in units of E1 (default 20)\n"
           "  -nmax INT  box levels per axis for mc (default 14 -> 2744 states)\n"
           "  -seed INT  random seed (default 12345)\n"
           "  -Na X -Nd X   acceptor / donor doping for pn, diode [cm^-3] (default 1e16, 1e17)\n"
           "  -Tk X         temperature for pn, diode [K] (default 300)\n"
           "  -tau X        SRH lifetime for diode [s] (default 1e-6)\n"
           "  -Rs X         series resistance for diode [Ohm] (default 0)\n"
           "  -area X       diode area [cm^2] (default 1e-4)\n"
           "  -dEt X        trap level E_t - E_i [eV] (default 0)\n");
}
