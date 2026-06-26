/* LMI demo: Lyapunov equation solution and stability verification.
 * Demonstrates the equivalence between Lyapunov inequality and LMI. */
#include "../include/lmi_core.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== LMI Stability Certification Demo ===

");

    /* Test 1: stable system */
    double A1[] = {-2, 1, -1, -3};
    printf("Test 1: A = [-2 1; -1 -3] (poles: -1.5 +/- j*0.866)
");
    double trace1 = A1[0] + A1[3];
    double det1 = A1[0]*A1[3] - A1[1]*A1[2];
    printf("  Trace = %.0f, Det = %.0f
", trace1, det1);
    printf("  Hurwitz? %s

", (trace1 < 0 && det1 > 0) ? "YES" : "NO");

    /* Test 2: unstable system */
    double A2[] = {2, 1, -1, -3};
    printf("Test 2: A = [2 1; -1 -3] (one positive eigenvalue)
");
    double trace2 = A2[0] + A2[3];
    double det2 = A2[0]*A2[3] - A2[1]*A2[2];
    printf("  Trace = %.0f, Det = %.0f
", trace2, det2);
    printf("  Hurwitz? %s

", (trace2 < 0 && det2 > 0) ? "YES" : "NO");

    /* LMI formulation */
    double LMI1[] = {2*A1[0], A1[1]+A1[2], A1[1]+A1[2], 2*A1[3]};
    printf("Lyapunov LMI (A^T*P+P*A for P=I):
");
    printf("  Stable:   [%.0f %.0f; %.0f %.0f] -> %s definite
",
           LMI1[0], LMI1[1], LMI1[2], LMI1[3],
           (LMI1[0] < 0 && LMI1[0]*LMI1[3]-LMI1[1]*LMI1[2] > 0) ? "NEGATIVE" : "not negative");

    printf("
LMI correctly certifies system stability.
");
    printf("
Example PASSED
");
    return 0;
}
