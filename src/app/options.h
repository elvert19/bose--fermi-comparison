#ifndef QS_OPTIONS_H
#define QS_OPTIONS_H

#include <stdint.h>
#include "diode.h"

typedef struct {
    const char *mode;
    const char *outdir;
    int N, nmax;
    double T;
    uint64_t seed;
    DiodeCfg diode;
} Options;

int options_parse(int argc, char **argv, Options *o);

void usage(void);

#endif
