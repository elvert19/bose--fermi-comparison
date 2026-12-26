#ifndef QS_OCCUPATION_H
#define QS_OCCUPATION_H

typedef enum { FD = 0, BE = 1, MB = 2 } Stat;

extern const char *const stat_name[3];

double occ_x(Stat s, double x);

#endif
