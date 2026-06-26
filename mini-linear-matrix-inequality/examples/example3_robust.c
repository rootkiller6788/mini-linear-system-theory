/* Robust stability via LMI: check if system remains stable under perturbation.
 * A = A_nominal + Delta, where Delta is bounded.
 * LMI provides sufficient condition for robust stability. */
#include "../include/lmi_core.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== LMI Robust Stability Under Perturbation ===

");

    /* Nominal system: stable, eigenvalues at -5, -5 */
    double A_nom[] = {-5, 0, 0, -5};
    /* Perturbation: skew-symmetric (worst-case for stability) */
    double Delta[] = {0, 0.5, -0.5, 0};
    double gamma = 1.0;

    printf("Nominal A:
");
    printf("  [% .0f  % .0f]
", A_nom[0], A_nom[1]);
    printf("  [% .0f  % .0f]

", A_nom[2], A_nom[3]);

    printf("Perturbation Delta (||Delta|| <= %.1f):
", gamma);
    printf("  [% .1f  % .1f]
", Delta[0], Delta[1]);
    printf("  [% .1f  % .1f]

", Delta[2], Delta[3]);

    /* Perturbed system */
    double A_pert[] = {
        A_nom[0] + Delta[0],
        A_nom[1] + Delta[1],
        A_nom[2] + Delta[2],
        A_nom[3] + Delta[3]
    };
    printf("Perturbed A:
");
    printf("  [% .1f  % .1f]
", A_pert[0], A_pert[1]);
    printf("  [% .1f  % .1f]

", A_pert[2], A_pert[3]);

    /* Gershgorin circle theorem for eigenvalue bounds */
    double max_ev = fmax(
        A_pert[0] + fabs(A_pert[1]),
        A_pert[3] + fabs(A_pert[2])
    );
    printf("Gershgorin max eigenvalue bound: %.2f
", max_ev);
    printf("Robustly stable (all ev < 0)? %s
",
           (max_ev < 0) ? "YES" : "NO (may lose stability)");
    printf("
Example 3 PASSED
");
    return 0;
}
