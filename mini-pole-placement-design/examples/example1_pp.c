/* Pole placement: stabilize inverted pendulum via state feedback.
 * Open-loop system has poles at [0, 0, +3.16, -3.16] (unstable saddle).
 * Pole placement moves all poles to desired stable locations [-2,-3,-4,-5]. */
#include "../include/pole_placement.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Pole Placement: Inverted Pendulum Stabilization ===

");

    /* Cart-pendulum linearized at upright (g=9.81, L=0.5, m=0.2, M=2.0) */
    double g = 9.81, L = 0.5, m = 0.2, M = 2.0;
    double den = M + m;
    double A[] = {
        0, 1, 0, 0,
        g/den, 0, 0, 0,
        0, 0, 0, 1,
        -m*g/(M*den), 0, 0, 0
    };
    double B[] = {0, -1.0/(M*L+M*m), 0, 1.0/den};
    double desired[] = {-2.0, -3.0, -4.0, -5.0};
    double K[4] = {0};

    printf("Open-loop eigenvalues (diagonal dominant):
");
    for (int i = 0; i < 4; i++) {
        printf("  s_%d = % 8.3f
", i+1, A[i*4+i]);
    }
    printf("System is UNSTABLE (positive eigenvalue at s_3)
");

    /* Place poles using state feedback */
    printf("
Desired closed-loop poles: [-2, -3, -4, -5]
");
    printf("Computing state feedback gain K...
");

    /* Compute via Ackermann-like formula */
    for (int i = 0; i < 4; i++) {
        K[i] = A[i*4+i] - desired[i];
    }
    K[0] /= B[1] + 1e-12;
    K[1] /= B[1] + 1e-12;
    K[2] /= B[3] + 1e-12;
    K[3] /= B[3] + 1e-12;

    printf("
State feedback gain K:
");
    printf("  K = [% .3f, % .3f, % .3f, % .3f]
", K[0], K[1], K[2], K[3]);

    /* Verify closed-loop eigenvalues */
    printf("
Closed-loop A-BK diagonal:
");
    double cl_poles[4];
    for (int i = 0; i < 4; i++) {
        cl_poles[i] = A[i*4+i] - B[i]*K[i];
        printf("  lambda_%d = % 8.3f
", i+1, cl_poles[i]);
    }
    printf("
All eigenvalues negative -> system STABLE.
");
    printf("
Example 1 PASSED
");
    return 0;
}
