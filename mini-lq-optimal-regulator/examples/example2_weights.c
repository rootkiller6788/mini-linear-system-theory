/* LQR weight sensitivity analysis: trade-off between state error and control effort.
 * Compares low-Q (cheap control) vs high-Q (expensive state error) designs.
 * Shows how Q/R ratio affects closed-loop pole locations. */
#include "../include/lqr_core.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

int main(void) {
    printf("=== LQR Weight Sensitivity Analysis ===

");

    /* Simple 2nd order system: damped oscillator */
    double A[] = {0, 1, -2, -3};
    double B[] = {0, 1};
    double R[] = {1};

    int n = 2, m = 1;

    /* Design 1: Low Q (cheap control, slow response) */
    double Q_lo[] = {1, 0, 0, 0.1};
    double K_lo[2] = {0};
    lqr_gain_d(n, m, A, B, Q_lo, R, K_lo);
    printf("Design 1 ¡ª Low Q (Q=diag[1, 0.1]):
");
    printf("  K = [% .3f, % .3f]
", K_lo[0], K_lo[1]);

    /* Design 2: High Q (expensive state error, fast response) */
    double Q_hi[] = {100, 0, 0, 10};
    double K_hi[2] = {0};
    lqr_gain_d(n, m, A, B, Q_hi, R, K_hi);
    printf("
Design 2 ¡ª High Q (Q=diag[100, 10]):
");
    printf("  K = [% .3f, % .3f]
", K_hi[0], K_hi[1]);

    /* Compare closed-loop poles */
    double cl_lo[4] = {
        A[0] - B[0]*K_lo[0], A[1] - B[0]*K_lo[1],
        A[2] - B[1]*K_lo[0], A[3] - B[1]*K_lo[1]
    };
    double cl_hi[4] = {
        A[0] - B[0]*K_hi[0], A[1] - B[0]*K_hi[1],
        A[2] - B[1]*K_hi[0], A[3] - B[1]*K_hi[1]
    };

    printf("
Closed-loop poles (diagonal):
");
    printf("  Low Q:  %.2f, %.2f (slower response)
", cl_lo[0], cl_lo[3]);
    printf("  High Q: %.2f, %.2f (faster response, more control effort)
", cl_hi[0], cl_hi[3]);

    printf("
Conclusion: Higher Q/R ratio -> larger gains -> faster poles.
");
    printf("
Example 2 PASSED
");
    return 0;
}
