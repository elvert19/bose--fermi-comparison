#include "harness.h"
#include <stdio.h>

static int failures = 0;

void check(const char *name, int ok, double got, double want)
{
    printf("  [%s] %-58s got %-12.6g want %.6g\n", ok ? "PASS" : "FAIL", name, got, want);
    if (!ok) failures++;
}

int harness_failures(void) { return failures; }
void harness_section(const char *title) { printf("\n[%s]\n", title); }
