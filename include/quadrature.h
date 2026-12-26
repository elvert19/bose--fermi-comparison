#ifndef QS_QUADRATURE_H
#define QS_QUADRATURE_H

typedef double (*IntegrandFn)(void *ctx, double x);

double gl16_panel(IntegrandFn f, void *ctx, double a, double b);

#endif
