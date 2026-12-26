#include "poisson.h"
#include "constants.h"
#include "semiconductor.h"
#include <math.h>
#include <stdlib.h>

typedef struct { double u0, du; int n; double *rho; } RhoTable;

static RhoTable rho_table(double T, double Nd, double Na, double u0, double u1)
{
    RhoTable t;
    t.u0 = u0;
    t.n = (int)ceil((u1 - u0) / 2e-4) + 2;
    t.du = (u1 - u0) / (t.n - 1);
    t.rho = malloc(t.n * sizeof(double));
    for (int i = 0; i < t.n; i++) t.rho[i] = semi_charge(MAT_SI, T, u0 + i * t.du, Nd, Na, NULL);
    return t;
}

static void rho_eval(const RhoTable *t, double u, double *r, double *dr)
{
    double s = (u - t->u0) / t->du;
    int i = (int)floor(s);
    if (i < 0) i = 0;
    if (i > t->n - 2) i = t->n - 2;
    *r = t->rho[i] + (s - i) * (t->rho[i + 1] - t->rho[i]);
    *dr = (t->rho[i + 1] - t->rho[i]) / t->du;
}

void poisson_free(PoissonSol *s)
{
    free(s->x); free(s->phi); free(s->E); free(s->nn); free(s->pp); free(s->Ec); free(s->Ev);
}

static int grid_side(double len, double h0, double hmax, double r, double *xs)
{
    int n = 0;
    double x = 0.0, h = h0;
    while (x < len * (1.0 - 1e-12)) {
        double nx = x + h;
        if (nx > len || len - nx < 0.5 * h) nx = len;
        if (xs) xs[n] = nx;
        n++;
        x = nx;
        h = fmin(h * r, hmax);
    }
    return n;
}

int poisson_fd(const JunctionCfg *c, const JunctionEq *q, PoissonSol *out)
{
    const Material *si = MAT_SI;
    double Vt = KB_EV * c->T, W, xn, xp;
    junction_depletion(c, q, 0.0, &W, &xn, &xp);
    double LDp = sqrt(q->eps * Vt / (QE * c->Na)), LDn = sqrt(q->eps * Vt / (QE * c->Nd));
    double Lp = xp + 8.0 * LDp, Ln = xn + 8.0 * LDn;
    double hmax = (Lp + Ln) / 300.0, h0 = fmin(fmin(LDp, LDn) / 8.0, hmax);
    int nl = grid_side(Lp, h0, hmax, 1.04, NULL), nr = grid_side(Ln, h0, hmax, 1.04, NULL), M = nl + 1 + nr;
    SemiState sp = semi_solve(si, c->T, 0.0, c->Na);
    double Efp = sp.Ef, Vbi = q->Vbi, Eg = mat_Eg(si, c->T);
    RhoTable tp = rho_table(c->T, 0.0, c->Na, Efp - 0.12, Efp + Vbi + 0.12);
    RhoTable tn = rho_table(c->T, c->Nd, 0.0, Efp - 0.12, Efp + Vbi + 0.12);

    out->n = M;
    out->x = malloc(M * sizeof(double)); out->phi = malloc(M * sizeof(double)); out->E = malloc(M * sizeof(double));
    out->nn = malloc(M * sizeof(double)); out->pp = malloc(M * sizeof(double));
    out->Ec = malloc(M * sizeof(double)); out->Ev = malloc(M * sizeof(double));
    double *F = malloc(M * sizeof(double)), *bd = malloc(M * sizeof(double)), *d = malloc(M * sizeof(double));
    double *dl = malloc(M * sizeof(double)), *aa = malloc(M * sizeof(double)), *cc = malloc(M * sizeof(double));
    double *hc = malloc(M * sizeof(double)), *xs = malloc((nl > nr ? nl : nr) * sizeof(double));
    grid_side(Lp, h0, hmax, 1.04, xs);
    for (int k = 0; k < nl; k++) out->x[nl - 1 - k] = -xs[k];
    out->x[nl] = 0.0;
    grid_side(Ln, h0, hmax, 1.04, xs);
    for (int k = 0; k < nr; k++) out->x[nl + 1 + k] = xs[k];
    for (int i = 1; i < M - 1; i++) {
        double hL = out->x[i] - out->x[i - 1], hR = out->x[i + 1] - out->x[i];
        hc[i] = 0.5 * (hL + hR);
        aa[i] = 1.0 / (hL * hc[i]);
        cc[i] = 1.0 / (hR * hc[i]);
        bd[i] = -(1.0 / hL + 1.0 / hR) / hc[i];
    }
    hc[0] = 0.5 * (out->x[1] - out->x[0]); hc[M - 1] = 0.5 * (out->x[M - 1] - out->x[M - 2]);
    for (int i = 0; i < M; i++)
        out->phi[i] = junction_phi(c, q, Vbi, xn, xp, fmax(-xp, fmin(out->x[i], xn)));
    out->phi[0] = 0.0; out->phi[M - 1] = Vbi;
    double kq = QE / q->eps, dmax = 1.0;
    int it;
    for (it = 0; it < 300 && dmax > 1e-10; it++) {
        double *diag = d, *rhs = dl;
        for (int i = 1; i < M - 1; i++) {
            double r, dr, ph = out->phi[i], rp, drp, rn, drn;
            if (i < nl) { rho_eval(&tp, Efp + ph, &r, &dr); }
            else if (i > nl) { rho_eval(&tn, Efp + ph, &r, &dr); }
            else {
                rho_eval(&tp, Efp + ph, &rp, &drp); rho_eval(&tn, Efp + ph, &rn, &drn);
                r = 0.5 * (rp + rn); dr = 0.5 * (drp + drn);
            }
            F[i] = ((out->phi[i + 1] - ph) / (out->x[i + 1] - out->x[i]) - (ph - out->phi[i - 1]) / (out->x[i] - out->x[i - 1])) / hc[i] + kq * r;
            diag[i] = bd[i] + kq * dr;
        }

        double *dg = malloc(M * sizeof(double));
        dg[1] = diag[1];
        rhs[1] = -F[1];
        for (int i = 2; i < M - 1; i++) {
            double m = aa[i] / dg[i - 1];
            dg[i] = diag[i] - m * cc[i - 1];
            rhs[i] = -F[i] - m * rhs[i - 1];
        }
        double *del = F;
        del[M - 2] = rhs[M - 2] / dg[M - 2];
        for (int i = M - 3; i >= 1; i--) del[i] = (rhs[i] - cc[i] * del[i + 1]) / dg[i];
        free(dg);
        dmax = 0.0;
        for (int i = 1; i < M - 1; i++) dmax = fmax(dmax, fabs(del[i]));
        double damp = (dmax > 0.1) ? 0.1 / dmax : 1.0;
        for (int i = 1; i < M - 1; i++) out->phi[i] += damp * del[i];
    }
    out->iters = it;
    out->resid = dmax;
    out->Vbi = Vbi;
    out->Emax = 0.0;
    double q_net = 0.0, q_abs = 0.0;
    for (int i = 0; i < M; i++) {
        int a = (i > 0) ? i - 1 : i, b = (i < M - 1) ? i + 1 : i;
        out->E[i] = -(out->phi[b] - out->phi[a]) / (out->x[b] - out->x[a]);
        out->Emax = fmax(out->Emax, fabs(out->E[i]));
        double u = Efp + out->phi[i], r, dr;
        out->nn[i] = mat_N(si->me, c->T) * fd_half((u - Eg) / Vt);
        out->pp[i] = mat_N(si->mh, c->T) * fd_half(-u / Vt);
        out->Ec[i] = Eg - out->phi[i] - Efp;
        out->Ev[i] = -out->phi[i] - Efp;
        if (i < nl) rho_eval(&tp, u, &r, &dr);
        else if (i > nl) rho_eval(&tn, u, &r, &dr);
        else { double r2, d2; rho_eval(&tp, u, &r, &dr); rho_eval(&tn, u, &r2, &d2); r = 0.5 * (r + r2); }
        q_net += r * hc[i]; q_abs += fabs(r) * hc[i];
    }
    out->neutrality = fabs(q_net) / q_abs;
    out->Emax_dep = QE * c->Na * xp / q->eps;
    free(F); free(bd); free(d); free(dl); free(aa); free(cc); free(hc); free(xs); free(tp.rho); free(tn.rho);
    return (dmax <= 1e-10) ? 0 : -1;
}

double poisson_phi_at_junction(const PoissonSol *ps, double *E0)
{
    int j = 0;
    for (int i = 1; i < ps->n; i++) if (fabs(ps->x[i]) < fabs(ps->x[j])) j = i;
    *E0 = fabs(ps->E[j]);
    return ps->phi[j];
}
