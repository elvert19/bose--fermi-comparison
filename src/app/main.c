#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include "menu.h"
#include "options.h"
#include "report.h"
#include "rng.h"

int main(int argc, char **argv)
{
    Options o;
    int rc = options_parse(argc, argv, &o);
    if (rc) return rc;

    const char *cmd = o.mode;
    if (!strcmp(cmd, "help") || !strcmp(cmd, "-h") || !strcmp(cmd, "--help")) { usage(); return 0; }

    mkdir(o.outdir, 0755);
    Rng rng;
    rng_seed(&rng, o.seed);
    ReportCtx ctx = { o.outdir, &rng };

    if (!strcmp(cmd, "menu")) { menu_run(&ctx, &o); return 0; }

    const int all = !strcmp(cmd, "all");
    int known = all;
    if (all || !strcmp(cmd, "occupation"))  { report_occupation(&ctx);  known = 1; }
    if (all || !strcmp(cmd, "temperature")) { report_temperature(&ctx); known = 1; }
    if (all || !strcmp(cmd, "mu"))          { report_mu(&ctx);          known = 1; }
    if (all || !strcmp(cmd, "classical"))   { report_classical(&ctx);   known = 1; }
    if (all || !strcmp(cmd, "scales"))      { report_scales(&ctx);      known = 1; }
    if (all || !strcmp(cmd, "mc"))          { report_mc(&ctx, o.N, o.T, o.nmax); known = 1; }
    if (all || !strcmp(cmd, "mcscan"))      { report_mcscan(&ctx, o.N, o.nmax);  known = 1; }
    if (all || !strcmp(cmd, "semi"))        { report_semi(&ctx);        known = 1; }
    if (all || !strcmp(cmd, "pn"))          { report_pn(&ctx, &o.diode.j); known = 1; }
    if (all || !strcmp(cmd, "diode"))       { report_diode(&ctx, &o.diode); known = 1; }
    if (!known) { fprintf(stderr, "unknown mode '%s'\n\n", cmd); usage(); return 2; }
    return 0;
}
