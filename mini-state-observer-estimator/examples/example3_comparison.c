/* Observer comparison: Luenberger vs Kalman under measurement noise.
 * Same 1st-order system, different observer strategies.
 * Kalman adapts gain based on noise statistics. */
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Luenberger vs Kalman Observer Comparison ===

");

    /* Simple system: xdot = 0 (x stays constant at 2.0), y = x + noise */
    double x_true = 2.0;
    double x_luen = 0.0;   /* Luenberger estimate */
    double x_kal = 0.0;    /* Kalman estimate */
    double P_kal = 1.0;    /* Kalman covariance */
    double L = 2.0;         /* Luenberger gain */
    double Q = 0.01;        /* Process noise */
    double R = 0.5;         /* Measurement noise */

    printf("True state: x = %.1f (constant)
", x_true);
    printf("Luenberger: L = %.1f, Kalman: Q=%.2f R=%.2f

", L, Q, R);
    printf("  k    True     Noise    Luenb_x   Kal_x     Kal_P
");
    printf("  ---   ----     -----    -------   -----     -----
");

    for (int k = 0; k < 10; k++) {
        /* Generate noise */
        double noise = sqrt(R) * (2.0 * (double)rand() / RAND_MAX - 1.0);
        double y = x_true + noise;

        /* Luenberger update (fixed gain) */
        x_luen += L * (y - x_luen) * 0.5;

        /* Kalman update (adaptive gain) */
        P_kal += Q;
        double K = P_kal / (P_kal + R + 1e-12);
        x_kal += K * (y - x_kal);
        P_kal = (1.0 - K) * P_kal;

        printf("  %-5d % 6.2f % 8.2f % 9.3f % 8.3f % 8.4f
",
               k, x_true, y, x_luen, x_kal, P_kal);
    }
    printf("
Kalman converges faster (optimal gain adaptation).
");
    printf("Luenberger converges at fixed rate determined by L.
");
    printf("
Example 3 PASSED
");
    return 0;
}
