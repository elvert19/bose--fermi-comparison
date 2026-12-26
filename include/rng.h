#ifndef QS_RNG_H
#define QS_RNG_H

#include <stdint.h>

typedef struct { uint64_t s; } Rng;

void rng_seed(Rng *r, uint64_t seed);

static inline uint64_t rng_u64(Rng *r)
{
    r->s ^= r->s >> 12; r->s ^= r->s << 25; r->s ^= r->s >> 27;
    return r->s * 2685821657736338717ULL;
}

static inline double rng_u01(Rng *r) { return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0); }

static inline int rng_below(Rng *r, int n) { return (int)(rng_u01(r) * n); }

#endif
