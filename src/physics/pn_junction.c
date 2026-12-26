#include "pn_junction.h"
#include "constants.h"
#include "semiconductor.h"
#include <math.h>

JunctionEq junction_equilibrium(const JunctionCfg *c)
{
    JunctionEq q;
    SemiState sn = semi_solve(MAT_SI, c->T, c->Nd, 0.0);
    SemiState sp = semi_solve(MAT_SI, c->T, 0.0, c->Na);
    SemiState sI = semi_solve(MAT_SI, c->T, 0.0, 0.0);
    q.Vbi = sn.Ef - sp.Ef;
    q.ni = sI.n;
    q.nn0 = sn.n; q.pn0 = sn.p; q.pp0 = sp.p; q.np0 = sp.n;
    q.ni2 = sp.n * sp.p;
    q.eps = 11.7 * 8.8541878128e-14;
    return q;
}

void junction_depletion(const JunctionCfg *c, const JunctionEq *q, double Vj, double *W, double *xn, double *xp)
{
    double Vb = q->Vbi - Vj;
    if (Vb <= 1e-3) { *W = *xn = *xp = 0.0; return; }
    *W = sqrt(2.0 * q->eps * Vb / QE * (1.0 / c->Na + 1.0 / c->Nd));
    *xn = *W * c->Na / (c->Na + c->Nd);
    *xp = *W * c->Nd / (c->Na + c->Nd);
}

double junction_phi(const JunctionCfg *c, const JunctionEq *q, double Vb, double xn, double xp, double x)
{
    if (x <= 0.0) return QE * c->Na * (x + xp) * (x + xp) / (2.0 * q->eps);
    return Vb - QE * c->Nd * (xn - x) * (xn - x) / (2.0 * q->eps);
}

double junction_ms_slope(const JunctionCfg *c, const JunctionEq *q, double v1, double v2)
{
    double W1, W2, xn, xp;
    junction_depletion(c, q, v1, &W1, &xn, &xp);
    junction_depletion(c, q, v2, &W2, &xn, &xp);
    double i1 = (W1 / q->eps) * (W1 / q->eps), i2 = (W2 / q->eps) * (W2 / q->eps);
    return (i2 - i1) / (v2 - v1);
}

double junction_field_first_integral(const JunctionEq *q, double T, double phi0, int side)
{
    double Vt = KB_EV * T;
    if (side == 0) {
        double p0 = q->pp0, n0 = q->np0;
        double G = p0 * Vt * expm1(-phi0 / Vt) + n0 * Vt * expm1(phi0 / Vt) + (p0 - n0) * phi0;
        return sqrt(2.0 * QE * fmax(G, 0.0) / q->eps);
    }
    double psi = q->Vbi - phi0, p0 = q->pn0, n0 = q->nn0;
    double G = p0 * Vt * expm1(psi / Vt) + n0 * Vt * expm1(-psi / Vt) + (n0 - p0) * psi;
    return sqrt(2.0 * QE * fmax(G, 0.0) / q->eps);
}
