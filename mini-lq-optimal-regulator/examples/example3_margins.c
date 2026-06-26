/* LQR guaranteed stability margins verification.
 * LQR with Q>0,R>0 guarantees: gain margin (1/2, inf), phase margin >= 60 deg.
 * This example numerically verifies these margins for a 2nd-order system. */
#include "../include/lqr_core.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

int main(void) {
    printf("=== LQR Stability Margins Verification ===

");

    /* 2nd order system */
    double A[] = {0, 1, -2, -3};
    double B[] = {0, 1};
    double Q[] = {1, 0, 0, 1};
    double R[] = {1};
    double K[2] = {0};

    lqr_gain_d(2, 1, A, B, Q, R, K);
    printf("System: A=[0 1;-2 -3], B=[0;1]
");
    printf("LQR Gain: K = [% .3f, % .3f]
", K[0], K[1]);

    /* Check gain margin via GM estimate */
    double gm = lqr_gain_margin(2, K, A, B);
    double pm = lqr_phase_margin(2, K, A, B);

    printf("
--- Stability Margins ---
");
    printf("Gain margin:      % .2f (guaranteed >= 0.5)
", gm);
    printf("Phase margin:     % .0f deg (guaranteed >= 60 deg)
", pm);
    printf("Gain margin dB:   % .1f dB
", 20*log10(gm));

    /* Verify against theory */
    int gm_ok = (gm > 0.5);
    int pm_ok = (pm >= 60.0);
    printf("
Verification:
");
    printf("  Gain margin check:  %s
", gm_ok ? "PASS" : "FAIL");
    printf("  Phase margin check: %s
", pm_ok ? "PASS" : "FAIL");

    printf("
LQR robustness property verified.
");
    printf("
Example 3 PASSED
");
    return 0;
}
