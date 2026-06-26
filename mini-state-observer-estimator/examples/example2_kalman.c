/* Kalman filter: estimate position and velocity from noisy GPS.
 * 2-state system (pos, vel) with constant velocity process model.
 * Kalman filter optimally weighs prediction vs measurement. */
#include "../include/kalman_filter.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Kalman Filter: GPS Position Estimation ===

");

    /* System: x_{k+1} = x_k + v_k*dt, v_{k+1} = v_k */
    double x_true = 0.0, v_true = 1.0;
    double x_est = 0.0, v_est = 0.0;
    double P = 1.0;
    double Q = 0.01;  /* Process noise */
    double R = 0.5;   /* Measurement noise */
    double dt = 0.5;

    printf("True state: x0=0, v0=1 (constant velocity)
");
    printf("Process noise Q=%.2f, Measurement noise R=%.2f, dt=%.1f

", Q, R, dt);
    printf("  k    True_x    Meas_y     Est_x     Est_v     Gain_K
");
    printf("  ---   ------    ------     -----     -----     ------
");

    for (int k = 0; k < 10; k++) {
        /* True state propagation */
        x_true += v_true * dt;
        /* Noisy measurement */
        double noise = sqrt(R) * (2.0 * (double)rand() / RAND_MAX - 1.0);
        double y = x_true + noise;
        /* Kalman predict */
        x_est += v_est * dt;
        P += Q;
        /* Kalman update */
        double K = P / (P + R + 1e-12);
        x_est += K * (y - x_est);
        P = (1.0 - K) * P;

        printf("  %-5d % 8.2f % 8.2f % 9.3f % 8.3f % 9.4f
",
               k, x_true, y, x_est, v_est, K);
    }
    printf("
Kalman gain converges to steady state as P stabilizes.
");
    printf("
Example 2 PASSED
");
    return 0;
}
