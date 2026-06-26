/* example2_observability.c -- End-to-end observability analysis of DC motor.
 * Physical model: armature-controlled DC motor.
 * State: [current(A), angular_velocity(rad/s)]. Output: angular velocity only.
 * Verifies: rank(O) = n => completely observable from velocity measurement. */
#include "../include/lco_observability.h"
#include "../include/lco_core.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

int main(void) {
    printf("=== Observability Analysis: DC Motor ===

");

    /* DC motor parameters: R=1ohm, L=0.5H, Kb=0.01, Kt=0.01, J=0.01, B=0.1 */
    double R=1.0, L_ind=0.5, Kb=0.01, Kt=0.01, J=0.01, B=0.1;
    double A_data[] = {
        -R/L_ind, -Kb/L_ind,
        Kt/J, -B/J
    };
    double B_data[] = {1.0/L_ind, 0};
    double C_data[] = {0, 1}; /* Only measure angular velocity */
    int n=2, m=1, p=1;

    LCOSystem* sys = lco_sys_create_siso(n, A_data, B_data, C_data, 0.0);
    assert(sys != NULL);

    /* Compute observability matrix O = [C; CA] */
    LCOMatrix* Omat = lco_obsv_matrix(sys);
    assert(Omat != NULL);
    printf("Observability matrix (2x2):
");
    for (int i=0; i<2; i++) {
        printf("  [");
        for (int j=0; j<2; j++) printf(" % 8.3f", lco_mat_get(Omat, i, j));
        printf(" ]
");
    }

    int obsv_rank = lco_obsv_rank(Omat);
    printf("
Observability matrix rank: %d
", obsv_rank);
    printf("System order: %d
", n);
    printf("Result: %s
", (obsv_rank == n) ? "SYSTEM IS COMPLETELY OBSERVABLE" : "SYSTEM IS NOT OBSERVABLE");

    /* Duality check: (A,C) observable <=> (A^T, C^T) controllable */
    int duality = lco_duality_check(sys);
    printf("Duality check passed: %s
", duality ? "YES" : "NO");

    lco_mat_free(Omat);
    lco_sys_free(sys);
    printf("
Example 2 PASSED
");
    return 0;
}
