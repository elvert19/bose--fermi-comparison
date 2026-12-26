#include "report.h"
#include <stdlib.h>

FILE *report_open(const ReportCtx *ctx, const char *name)
{
    char path[512];
    snprintf(path, sizeof path, "%s/%s", ctx->outdir, name);
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); exit(1); }
    printf("  wrote %s\n", path);
    return f;
}
