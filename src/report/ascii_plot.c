#include "ascii_plot.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

void ascii_semilog_iv(const double *va, const double *jd, const double *jr, const double *jt, int n,
                                  double lmin, double lmax)
{
    enum { W = 64, H = 16 };
    char grid[H][W + 1];
    for (int r = 0; r < H; r++) { memset(grid[r], ' ', W); grid[r][W] = '\0'; }
    double x0 = va[0], x1 = va[n - 1];
    for (int i = 0; i < n; i++) {
        int col = (int)((va[i] - x0) / (x1 - x0) * (W - 1) + 0.5);
        double v[3] = { fabs(jd[i]), fabs(jr[i]), fabs(jt[i]) };
        const char sym[3] = { 'D', 'R', 'T' };
        for (int k = 0; k < 3; k++) {
            if (v[k] <= 1e-30) continue;
            double ly = log10(v[k]);
            if (ly < lmin || ly > lmax) continue;
            int row = H - 1 - (int)((ly - lmin) / (lmax - lmin) * (H - 1) + 0.5);
            grid[row][col] = (grid[row][col] == ' ' || grid[row][col] == sym[k]) ? sym[k] : '*';
        }
    }
    printf("\n  Forward I-V, log10|J| [A/cm^2] vs Va     D = Shockley diffusion, R = depletion SRH, T = total, * = overlap\n");
    for (int r = 0; r < H; r++) printf("  1e%+03.0f |%s\n", lmax - (lmax - lmin) * r / (H - 1), grid[r]);
    printf("         +");
    for (int i = 0; i < W; i++) putchar('-');
    printf("\n         %-+6.2f V%*s%+6.2f V\n", x0, W - 16, "", x1);
}
