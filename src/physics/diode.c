#include "diode.h"
#include "constants.h"
#include "quadrature.h"
#include "semiconductor.h"
#include <math.h>
#include <string.h>

DiodeCfg diode_default(void)
{
    DiodeCfg c = { { 1e16, 1e17, 300.0 }, 1e-6, 1e-6, 0.0, 1e-4, 0.0 };
    return c;
}

int diode_cfg_valid(const DiodeCfg *c)
{
    return c->j.Na > 0 && c->j.Nd > 0 && c->j.T > 10 && c->tau_n > 0 && c->tau_p > 0 && c->area > 0 && c->Rs >= 0;
}

static double mobility_n(double N, double T) { return (65.0 + 1265.0 / (1.0 + pow(N / 8.5e16, 0.72))) * pow(T / 300.0, -2.3); }
static double mobility_p(double N, double T) { return (47.7 + 447.3 / (1.0 + pow(N / 6.3e16, 0.76))) * pow(T / 300.0, -2.2); }

Diode diode_init(const DiodeCfg *c)
{
    Diode d;
    d.cfg = *c;
    d.eq = junction_equilibrium(&c->j);
    double Vt = KB_EV * c->j.T;
    double Dn = mobility_n(c->j.Na, c->j.T) * Vt, Dp = mobility_p(c->j.Nd, c->j.T) * Vt;
    double Ln = sqrt(Dn * c->tau_n), Lp = sqrt(Dp * c->tau_p);
    d.J0 = QE * (Dn / Ln * d.eq.np0 + Dp / Lp * d.eq.pn0);
    return d;
}

typedef struct { const DiodeCfg *c; const JunctionEq *q; double Vj, Vb, xn, xp; } SrhCtx;

static double srh_rate(const SrhCtx *s, double x)
{
    const DiodeCfg *c = s->c;
    const JunctionEq *q = s->q;
    double Vt = KB_EV * c->j.T, phi = junction_phi(&c->j, q, s->Vb, s->xn, s->xp, x);
    double p = q->pp0 * exp(-phi / Vt);
    double n = q->ni2 / q->pp0 * exp((phi + s->Vj) / Vt);
    double n1 = q->ni * exp(c->dEt / Vt), p1 = q->ni * exp(-c->dEt / Vt);
    return q->ni2 * expm1(s->Vj / Vt) / (c->tau_p * (n + n1) + c->tau_n * (p + p1));
}

static double srh_integrand(void *ctx, double x) { return srh_rate(ctx, x); }

double diode_jsrh(const Diode *d, double Vj)
{
    const DiodeCfg *c = &d->cfg;
    const JunctionEq *q = &d->eq;
    double W, xn, xp;
    junction_depletion(&c->j, q, Vj, &W, &xn, &xp);
    if (W <= 0.0 || fabs(Vj) < 1e-12) return 0.0;
    double Vt = KB_EV * c->j.T, Vb = q->Vbi - Vj;
    SrhCtx ctx = { c, q, Vj, Vb, xn, xp };
    double pts[24];
    int np = 0;
    pts[np++] = -xp; pts[np++] = 0.0; pts[np++] = xn;
    double phi_pk = 0.5 * (Vt * (log(c->tau_n / c->tau_p) + 2.0 * log(q->pp0) - log(q->ni2)) - Vj);
    if (phi_pk > 0.0 && phi_pk < Vb) {
        double phi0 = QE * c->j.Na * xp * xp / (2.0 * q->eps), x_pk, E_pk;
        if (phi_pk <= phi0) { double dx = sqrt(2.0 * q->eps * phi_pk / (QE * c->j.Na)); x_pk = -xp + dx; E_pk = QE * c->j.Na * dx / q->eps; }
        else { double dx = sqrt(2.0 * q->eps * (Vb - phi_pk) / (QE * c->j.Nd)); x_pk = xn - dx; E_pk = QE * c->j.Nd * dx / q->eps; }
        double dpk = Vt / fmax(E_pk, 1e-3 * QE * c->j.Na * xp / q->eps);
        static const double mult[4] = { 1.0, 3.0, 10.0, 30.0 };
        pts[np++] = x_pk;
        for (int k = 0; k < 4; k++) {
            double xl = x_pk - mult[k] * dpk, xr = x_pk + mult[k] * dpk;
            if (xl > -xp && xl < xn && np < 24) pts[np++] = xl;
            if (xr > -xp && xr < xn && np < 24) pts[np++] = xr;
        }
    }
    for (int i = 1; i < np; i++) {
        double key = pts[i]; int k = i - 1;
        while (k >= 0 && pts[k] > key) { pts[k + 1] = pts[k]; k--; }
        pts[k + 1] = key;
    }
    double total = 0.0;
    for (int pnl = 0; pnl < np - 1; pnl++) {
        double a = pts[pnl], b = pts[pnl + 1];
        if (b - a <= 1e-14 * W) continue;
        total += gl16_panel(srh_integrand, &ctx, a, b);
    }
    return QE * total;
}

double diode_jsrh_reference(const Diode *d, double Vj)
{
    const DiodeCfg *c = &d->cfg;
    const JunctionEq *q = &d->eq;
    double W, xn, xp;
    junction_depletion(&c->j, q, Vj, &W, &xn, &xp);
    if (W <= 0.0 || fabs(Vj) < 1e-12) return 0.0;
    const int n = 40000;
    double Vb = q->Vbi - Vj, h = W / n, sum = 0.0;
    SrhCtx ctx = { c, q, Vj, Vb, xn, xp };
    for (int i = 0; i <= n; i++)
        sum += ((i == 0 || i == n) ? 1.0 : ((i & 1) ? 4.0 : 2.0)) * srh_rate(&ctx, -xp + i * h);
    return QE * sum * h / 3.0;
}

static DiodePt diode_internal(const Diode *d, double Vj)
{
    const DiodeCfg *c = &d->cfg;
    DiodePt p;
    memset(&p, 0, sizeof p);
    double Vt = KB_EV * c->j.T, x = fmin(Vj / Vt, 700.0);
    p.Va = p.Vj = Vj;
    p.Jdiff = d->J0 * expm1(x);
    p.Jsrh = diode_jsrh(d, Vj);
    double W, xn, xp;
    junction_depletion(&c->j, &d->eq, Vj, &W, &xn, &xp);
    p.Jsrh_rev_an = (Vj < 0.0) ? -QE * d->eq.ni * W / (c->tau_n + c->tau_p) : NAN;
    p.Jtot = p.Jdiff + p.Jsrh;
    p.Itot = p.Jtot * c->area;
    return p;
}

DiodePt diode_eval(const Diode *d, double Va)
{
    const DiodeCfg *c = &d->cfg;
    double vcap = d->eq.Vbi - 1e-3;
    if (c->Rs <= 0.0) {
        DiodePt p = diode_internal(d, Va > vcap ? vcap : Va);
        p.Va = Va;
        return p;
    }
    double lo = (Va >= 0.0) ? 0.0 : Va, hi = (Va >= 0.0) ? fmin(Va, vcap) : 0.0;
    DiodePt ph = diode_internal(d, hi);
    if (Va >= 0.0 && hi + ph.Itot * c->Rs <= Va) { ph.Va = Va; return ph; }
    for (int it = 0; it < 80; it++) {
        double mid = 0.5 * (lo + hi);
        DiodePt pm = diode_internal(d, mid);
        if (mid + pm.Itot * c->Rs < Va) lo = mid; else hi = mid;
    }
    DiodePt p = diode_internal(d, 0.5 * (lo + hi));
    p.Va = Va;
    return p;
}

double diode_ideality(const Diode *d, double Va)
{
    double Vt = KB_EV * d->cfg.j.T, dV = 1e-4;
    if (Va < 3.0 * Vt) return -1.0;
    DiodePt pp = diode_eval(d, Va + dV), pm = diode_eval(d, Va - dV);
    if (pp.Jtot <= 0.0 || pm.Jtot <= 0.0) return -1.0;
    double s = (log(pp.Jtot) - log(pm.Jtot)) / (2.0 * dV);
    return (s > 0.0) ? 1.0 / (Vt * s) : -1.0;
}
