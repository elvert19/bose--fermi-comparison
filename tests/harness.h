#ifndef QS_HARNESS_H
#define QS_HARNESS_H

void check(const char *name, int ok, double got, double want);
int harness_failures(void);
void harness_section(const char *title);

#endif
