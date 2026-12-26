#ifndef QS_DIODE_H
#define QS_DIODE_H

#include "pn_junction.h"

typedef struct {
    JunctionCfg j;
    double tau_n, tau_p;
    double dEt;
    double area;
    double Rs;
} DiodeCfg;

typedef struct {
    DiodeCfg cfg;
    JunctionEq eq;
    double J0;
} Diode;

typedef struct {
    double Va, Vj;
    double Jdiff, Jsrh;
    double Jtot, Itot;
    double Jsrh_rev_an;
} DiodePt;

DiodeCfg diode_default(void);
int diode_cfg_valid(const DiodeCfg *c);
Diode diode_init(const DiodeCfg *c);

DiodePt diode_eval(const Diode *d, double Va);

double diode_ideality(const Diode *d, double Va);

double diode_jsrh(const Diode *d, double Vj);

double diode_jsrh_reference(const Diode *d, double Vj);

#endif
