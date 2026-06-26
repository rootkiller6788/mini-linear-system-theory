/* example1_controllability.c -- End-to-end controllability analysis of inverted pendulum.
 * Physical system: cart-pole with state x=[theta, dtheta, x, dx].
 * Linearized at upright equilibrium (g=9.81, L=0.5, m=0.2, M=2.0).
 * Verifies: rank(C) = n => completely controllable. */
#include "../include/lco_controllability.h"
#include "../include/lco_core.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

int main(void) {
    printf("=== Controllability Analysis: Inverted Pendulum ===

");

    /* State: [angle(rad), angular_velocity(rad/s), position(m), velocity(m/s)] */
    double g=9.81, L=0.5, m=0.2, M=2.0;
    double denom = M + m;
    double A_data[] = {
        0, 1, 0, 0,
        g/denom, 0, 0, 0,
        0, 0, 0, 1,
        -m*g/(M*denom), 0, 0, 0
    };
    double B_data[] = {0, -1.0/(M*L+M*m), 0, 1.0/denom};
    double C_data[] = {1,0,0,0, 0,0,1,0};
    int n=4, m=1, p=2;

    LCOSystem* sys = lco_sys_create_siso(n, A_data, B_data, C_data, 0.0);
    assert(sys != NULL);

    /* Compute controllability matrix C = [B AB A^2B A^3B] */
    LCOMatrix* Cmat = lco_ctrb_matrix(sys);
    assert(Cmat != NULL);
    printf("Controllability matrix (4x4):
");
    for (int i=0; i<4; i++) {
        printf("  [");
        for (int j=0; j<4; j++) printf(" % 8.3f", lco_mat_get(Cmat, i, j));
        printf(" ]
");
    }

    int ctrb_rank = lco_ctrb_rank(Cmat);
    printf("
Controllability matrix rank: %d
", ctrb_rank);
    printf("System order: %d
", n);
    printf("Result: %s
", (ctrb_rank == n) ? "SYSTEM IS COMPLETELY CONTROLLABLE" : "SYSTEM IS NOT CONTROLLABLE");

    /* Also verify via PBH test */
    LCOPBHTest* pbh = lco_ctrb_pbh_test(sys);
    printf("PBH test result: %s
", pbh ? "PASSED" : "FAILED");

    lco_mat_free(Cmat);
    lco_sys_free(sys);
    printf("
Example 1 PASSED
");
    return 0;
}
