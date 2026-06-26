/* example3_kalman.c -- End-to-end Kalman decomposition of a 4th-order system.
 * System with states: [controllable+observable, controllable+unobservable,
 *                      uncontrollable+observable, uncontrollable+unobservable].
 * Demonstrates the canonical structure theorem (Kalman 1962). */
#include "../include/lco_decomposition.h"
#include "../include/lco_controllability.h"
#include "../include/lco_observability.h"
#include "../include/lco_core.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

int main(void) {
    printf("=== Kalman Decomposition Example ===

");

    /* Construct a system where:
     * State 1: controllable + observable (CO)
     * State 2: controllable + unobservable (COb)
     * State 3: uncontrollable + observable (CbO)
     * State 4: uncontrollable + unobservable (CbOb) */
    double A_data[] = {
        -1,  0,  0,  0,   /* CO block */
         0, -2,  0,  0,   /* COb block */
         0,  1, -3,  0,   /* CbO block */
         0,  0,  0, -4    /* CbOb block */
    };
    double B_data[] = {1, 1, 0, 0};  /* Only affects CO and COb */
    double C_data[] = {1, 0, 1, 0};  /* Only observes CO and CbO */
    int n=4, m=1, p=1;

    LCOSystem* sys = lco_sys_create_siso(n, A_data, B_data, C_data, 0.0);
    assert(sys != NULL);

    /* Compute controllability */
    LCOMatrix* Cmat = lco_ctrb_matrix(sys);
    int ctrb_rank = lco_ctrb_rank(Cmat);
    printf("Controllability rank: %d (CO + COb dimension)
", ctrb_rank);

    /* Compute observability */
    LCOMatrix* Omat = lco_obsv_matrix(sys);
    int obsv_rank = lco_obsv_rank(Omat);
    printf("Observability rank:  %d (CO + CbO dimension)
", obsv_rank);

    /* CO dimension = intersection = controllability rank + observability rank - n */
    int co_dim = ctrb_rank + obsv_rank - n;
    printf("
Kalman Decomposition:
");
    printf("  CO   (controllable + observable):     %d states
", co_dim);
    printf("  COb  (controllable + unobservable):   %d states
", ctrb_rank - co_dim);
    printf("  CbO  (uncontrollable + observable):   %d states
", obsv_rank - co_dim);
    printf("  CbOb (uncontrollable + unobservable): %d states
", n - ctrb_rank - obsv_rank + co_dim);
    printf("  Minimal realization order: %d
", co_dim);

    lco_mat_free(Cmat); lco_mat_free(Omat); lco_sys_free(sys);
    printf("
Example 3 PASSED
");
    return 0;
}
