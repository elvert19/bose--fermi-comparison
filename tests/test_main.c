#include "harness.h"
#include "suites.h"
#include <stdio.h>

int main(void)
{
    printf("\n[selftest] comparison with analytic results\n");
    test_ideal_gas();
    test_semiconductor();
    test_metropolis();
    test_diode();
    test_junction();
    int f = harness_failures();
    printf("\n  %s (%d failure%s)\n", f ? "SOME CHECKS FAILED" : "ALL CHECKS PASSED", f, f == 1 ? "" : "s");
    return f ? 1 : 0;
}
