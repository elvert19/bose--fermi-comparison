#include "occupation.h"
#include <math.h>

const char *const stat_name[3] = { "FD", "BE", "MB" };

double occ_x(Stat s, double x)
{
    switch (s) {
    case FD:
        if (x > 0) { double e = exp(-x); return e / (1.0 + e); }
        return 1.0 / (1.0 + exp(x));
    case BE:
        return (x > 0) ? 1.0 / expm1(x) : INFINITY;
    default:
        return exp(-x);
    }
}
