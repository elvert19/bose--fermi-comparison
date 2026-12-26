#ifndef QS_SEMICONDUCTOR_H
#define QS_SEMICONDUCTOR_H

typedef struct {
    const char *name;
    double Eg0, alpha, beta;
    double me, mh;
    double Ebd, Eba;
    double Nmott;
} Material;

#define MATERIAL_COUNT 3
extern const Material MATERIALS[MATERIAL_COUNT];
#define MAT_SI (&MATERIALS[0])

typedef struct { double Ef, n, p, Ndp, Nam; } SemiState;

double mat_Eg(const Material *m, double T);
double mat_N(double mstar, double T);

double fd_half(double eta);

double semi_charge(const Material *m, double T, double Ef, double Nd, double Na, SemiState *st);

SemiState semi_solve(const Material *m, double T, double Nd, double Na);

double dos_coeff(double mstar);

#endif
