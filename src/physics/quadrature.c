#include "quadrature.h"
#include "constants.h"
#include <math.h>

static double GLX[8], GLW[8];
static int gl_ready = 0;

static void gl_init(void)
{
    const int n = 16;
    for (int i = 0; i < n / 2; i++) {
        double z = cos(PI * (i + 0.75) / (n + 0.5)), z1, pp;
        do {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < n; j++) { double p3 = p2; p2 = p1; p1 = ((2.0 * j + 1.0) * z * p2 - j * p3) / (j + 1); }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            z1 = z; z = z1 - p1 / pp;
        } while (fabs(z - z1) > 1e-15);
        GLX[i] = z; GLW[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
    gl_ready = 1;
}

double gl16_panel(IntegrandFn f, void *ctx, double a, double b)
{
    if (!gl_ready) gl_init();
    double mid = 0.5 * (a + b), half = 0.5 * (b - a), sum = 0.0;
    for (int i = 0; i < 8; i++)
        sum += GLW[i] * (f(ctx, mid + half * GLX[i]) + f(ctx, mid - half * GLX[i]));
    return half * sum;
}
