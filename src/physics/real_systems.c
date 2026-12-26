#include "real_systems.h"
#include "constants.h"
#include <math.h>

const SystemSpec REAL_SYSTEMS[REAL_SYSTEM_COUNT] = {
    { "Na metal, conduction e-",     2.65e28, M_E0,          2, 0, 1 },
    { "Cu, conduction e-",           8.49e28, M_E0,          2, 0, 1 },
    { "Al, conduction e-",          18.1e28,  M_E0,          2, 0, 1 },
    { "liquid He-3 (ideal gas)",     1.63e28, 3.016 * AMU,   2, 0, 0 },
    { "liquid He-4 (ideal gas)",     2.18e28, 4.0026 * AMU,  1, 1, 0 },
    { "Rb-87 gas, n=1e20 m^-3",      1.0e20,  86.909 * AMU,  1, 1, 0 },
    { "Na-23 gas, n=1e20 m^-3",      1.0e20,  22.990 * AMU,  1, 1, 0 },
};

double system_fermi_energy(const SystemSpec *s)
{
    return HBAR * HBAR / (2.0 * s->mass) * pow(6.0 * PI * PI * s->n / s->gs, 2.0 / 3.0);
}

double system_bec_temperature(const SystemSpec *s)
{
    return 2.0 * PI * HBAR * HBAR / (s->mass * KB) * pow(s->n / (s->gs * ZETA32), 2.0 / 3.0);
}
