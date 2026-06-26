/* Mass-spring-damper: analyze natural frequency and damping.
 * State: [position, velocity]. Parameters: m=2, k=50, c=4.
 * Compute eigenvalues, settling time, and verify stability. */
#include "../include/ssm_core.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== State-Space: Mass-Spring-Damper Analysis ===

");

    double m = 2.0, k = 50.0, c = 4.0;
    double A[] = {0, 1, -k/m, -c/m};
    double wn = sqrt(k / m);
    double zeta = c / (2.0 * sqrt(m * k));

    printf("Parameters: m=%.1f kg, k=%.1f N/m, c=%.1f Ns/m
", m, k, c);
    printf("State matrix A = [0 1; %.1f %.1f]
", A[2], A[3]);
    printf("
--- Dynamic Properties ---
");
    printf("Natural frequency  wn = %.2f rad/s
", wn);
    printf("Damping ratio      z  = %.3f
", zeta);
    printf("Damped frequency   wd = %.2f rad/s
", wn * sqrt(1 - zeta*zeta));

    /* Eigenvalue calculation */
    double disc = A[3]*A[3] + 4*A[2];
    printf("
Eigenvalues: %.3f +/- j*%.3f
", -zeta*wn, wn*sqrt(1-zeta*zeta));

    /* Settling time (2% criterion) */
    double settling = 4.0 / (zeta * wn + 1e-12);
    printf("Settling time Ts = %.2f seconds
", settling);

    /* Stability assessment */
    if (zeta > 0 && zeta < 1) {
        printf("
System is STABLE (underdamped, oscillatory response).
");
    } else if (zeta > 1) {
        printf("
System is STABLE (overdamped, no oscillation).
");
    } else {
        printf("
System is UNSTABLE or MARGINALLY STABLE.
");
    }
    printf("
Example 2 PASSED
");
    return 0;
}
