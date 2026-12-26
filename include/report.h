#ifndef QS_REPORT_H
#define QS_REPORT_H

#include <stdio.h>
#include "diode.h"
#include "pn_junction.h"
#include "rng.h"

typedef struct {
    const char *outdir;
    Rng *rng;
} ReportCtx;

FILE *report_open(const ReportCtx *ctx, const char *name);

void report_occupation(const ReportCtx *ctx);
void report_temperature(const ReportCtx *ctx);
void report_mu(const ReportCtx *ctx);
void report_classical(const ReportCtx *ctx);
void report_scales(const ReportCtx *ctx);

void report_mc(const ReportCtx *ctx, int N, double T, int nmax);
void report_mcscan(const ReportCtx *ctx, int N, int nmax);

void report_semi(const ReportCtx *ctx);

void report_pn(const ReportCtx *ctx, const JunctionCfg *c);
void report_diode(const ReportCtx *ctx, const DiodeCfg *c);

#endif
