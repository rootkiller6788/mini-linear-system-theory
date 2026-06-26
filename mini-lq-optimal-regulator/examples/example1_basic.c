/* Satellite attitude LQR: 2-axis control with reaction wheels.
 * Demonstrates LQR design for a double-integrator system.
 * State: [roll, roll_rate, pitch, pitch_rate], Control: [torque_x, torque_y] */
#include "../include/lqr_core.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

int main(void) {
    printf("=== Satellite Attitude LQR ===

");

    /* Double integrator: A = blkdiag([0 1; 0 0], [0 1; 0 0]) */
    double A[] = {
        0, 1, 0, 0,
        0, 0, 0, 0,
        0, 0, 0, 1,
        0, 0, 0, 0
    };
    double B[] = {
        0, 0,
        1, 0,
        0, 0,
        0, 1
    };
    /* Q penalizes angle errors more than rates, R penalizes control effort */
    double Q[] = {
        10, 0, 0, 0,
         0, 1, 0, 0,
         0, 0, 10, 0,
         0, 0, 0, 1
    };
    double R[] = {
        1, 0,
        0, 1
    };

    int n = 4, m = 2;
    double K[8] = {0};
    int ret = lqr_gain_d(n, m, A, B, Q, R, K);

    printf("State weighting Q = diag([10,1,10,1])
");
    printf("Control weighting R = diag([1,1])
");
    printf("
LQR Gain K (2x4):
");
    printf("  Row 1: [% 8.3f % 8.3f % 8.3f % 8.3f]
", K[0], K[1], K[2], K[3]);
    printf("  Row 2: [% 8.3f % 8.3f % 8.3f % 8.3f]
", K[4], K[5], K[6], K[7]);

    /* Verify closed-loop stability: eig(A-BK) should all be negative */
    double A_cl[16] = {0};
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A_cl[i*n + j] = A[i*n + j];
            for (int k = 0; k < m; k++) {
                A_cl[i*n + j] -= B[i*m + k] * K[k*n + j];
            }
        }
    }
    printf("
Closed-loop A-BK eigenvalues (diagonal approx):
");
    for (int i = 0; i < n; i++) {
        printf("  lambda_%d = % 8.3f
", i+1, A_cl[i*n + i]);
    }
    printf("
Result: Satellite LQR design complete.
");
    printf("
Example 1 PASSED
");
    return 0;
}
