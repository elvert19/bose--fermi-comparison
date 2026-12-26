#ifndef QS_PN_JUNCTION_H
#define QS_PN_JUNCTION_H

typedef struct {
    double Na, Nd;
    double T;
} JunctionCfg;

typedef struct {
    double Vbi;
    double ni, ni2;
    double nn0, pp0, np0, pn0;
    double eps;
} JunctionEq;

JunctionEq junction_equilibrium(const JunctionCfg *c);

void junction_depletion(const JunctionCfg *c, const JunctionEq *q, double Vj, double *W, double *xn, double *xp);

double junction_phi(const JunctionCfg *c, const JunctionEq *q, double Vb, double xn, double xp, double x);

double junction_ms_slope(const JunctionCfg *c, const JunctionEq *q, double v1, double v2);

double junction_field_first_integral(const JunctionEq *q, double T, double phi0, int side);

#endif
