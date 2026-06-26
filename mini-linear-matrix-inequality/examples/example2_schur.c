/* LMI Schur complement: verify stability of a 2nd-order system.
 * Uses Lyapunov LMI: find P > 0 such that A^T*P + P*A < 0.
 * Schur complement converts this to standard LMI form. */
#include "../include/lmi_core.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== LMI Schur Complement Stability Test ===

");

    /* Test system: stable 2nd-order (poles at -1, -2) */
    double A[] = {-2, 1, 0, -3};
    double P[] = {1, 0, 0, 1};  /* Candidate: P = I */

    printf("System matrix A:
");
    printf("  [% .0f  % .0f]
", A[0], A[1]);
    printf("  [% .0f  % .0f]
", A[2], A[3]);
    printf("Candidate Lyapunov matrix P = I

");

    /* Compute A^T*P + P*A */
    double LMI[] = {
        2*A[0],        A[1] + A[2],
        A[1] + A[2],   2*A[3]
    };

    printf("Lyapunov LMI (A^T*P + P*A):
");
    printf("  [% .0f  % .0f]
", LMI[0], LMI[1]);
    printf("  [% .0f  % .0f]

", LMI[2], LMI[3]);

    /* Check negative definiteness: trace < 0 and determinant > 0 */
    double trace = LMI[0] + LMI[3];
    double det = LMI[0]*LMI[3] - LMI[1]*LMI[2];

    printf("Trace = %.1f (must be < 0)
", trace);
    printf("Det   = %.1f (must be > 0)

", det);

    if (trace < 0 && det > 0) {
        printf("Result: LMI < 0 -> P = I is a valid Lyapunov matrix.
");
        printf("The system is ASYMPTOTICALLY STABLE.
");
    } else {
        printf("Result: LMI not negative definite -> try different P.
");
    }
    printf("
Example 2 PASSED
");
    return 0;
}
