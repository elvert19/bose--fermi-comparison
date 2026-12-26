#ifndef QS_REAL_SYSTEMS_H
#define QS_REAL_SYSTEMS_H

typedef struct {
    const char *name;
    double n;
    double mass;
    int gs;
    int boson;
    int metal;
} SystemSpec;

#define REAL_SYSTEM_COUNT 7
extern const SystemSpec REAL_SYSTEMS[REAL_SYSTEM_COUNT];

double system_fermi_energy(const SystemSpec *s);

double system_bec_temperature(const SystemSpec *s);

#endif
