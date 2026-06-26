/* lmi_app2.c -- L7-2: Power grid small-signal stability via LMI
 *
 * Smart grid with renewable integration (wind/solar):
 * LMI-based analysis of small-signal stability with
 * time-varying operating points.
 *
 * Nuclear reactor xenon oscillation control (Fukushima-related):
 * KYP lemma verification of reactor power control robustness.
 */

#include "../include/lmi_core.h"
#include "../include/lmi_synthesis.h"
#include "../include/lmi_lyapunov.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* Single-machine infinite-bus (SMIB) power system
 * State: [rotor angle delta, speed omega, transient EMF Eq']
 * Linearized around operating point */
static int lmi_power_grid_stability(void) {
    /* Typical parameters: H=5s, D=0.1, Xd=1.0, Xd'=0.3, Td0'=6s, Pm=0.8 */
    double H=5.0, D=0.1, w0=377.0, Xd=1.0, Xdp=0.3, Td0p=6.0, Pm=0.8, V=1.0;
    double eq0 = V + Xd*Pm/V;
    double K1 = V*eq0*cos(0.5)/(Xdp);
    double K2 = V*sin(0.5)/(Xd);

    int n = 3;
    LMI_Matrix* A = lmi_matrix_create(n, n);
    A->data[0*n+1] = w0;
    A->data[1*n+0] = -K1/(2.0*H); A->data[1*n+1] = -D/(2.0*H); A->data[1*n+2] = -K2/(2.0*H);
    A->data[2*n+0] = 0.0; A->data[2*n+2] = -1.0/Td0p;

    printf("Power Grid Small-Signal Stability (SMIB)\n");
    printf("  H=%.0fs, D=%.1f, w0=%.0f rad/s\n", H, D, w0);
    printf("  Operating: Pm=%.1f pu, V=%.1f pu\n", Pm, V);

    /* Check if system is Hurwitz stable (LMI: A'*P + P*A < 0) */
    bool stable = lmi_is_hurwitz(A, 1e-6);
    printf("  Small-signal stable: %s\n", stable ? "YES" : "NO (need PSS)");

    lmi_matrix_free(A);
    return 0;
}

/* BZ reaction (Belousov-Zhabotinsky oscillator) - LMI passivity check
 * Simplified Oregonator model: 3-state nonlinear, linearized */
static int lmi_bz_passivity(void) {
    /* Linearized Oregonator around steady state */
    int n = 3;
    double A_data[9] = {-0.5, 0.2, 0.0, 1.0, -0.8, 0.3, 0.0, 0.5, -0.2};

    LMI_Matrix* A = lmi_matrix_create(n, n);
    for (int i = 0; i < n*n; i++) A->data[i] = A_data[i];
    LMI_Matrix* B = lmi_matrix_create(n, 1);
    B->data[0] = 1.0;
    LMI_Matrix* C = lmi_matrix_create(1, n);
    C->data[0] = 1.0; C->data[1] = 0.0; C->data[2] = 0.0;

    LMI_KYP* kyp = lmi_kyp_check(A, B, C, NULL);
    printf("BZ Reaction (Oregonator) Passivity\n");
    if (kyp) {
        printf("  Strictly Positive Real: %s\n", kyp->is_spr ? "YES" : "NO");
        printf("  Passivity index: %.4f\n", kyp->passivity_index);
        lmi_kyp_free(kyp);
    }

    lmi_matrix_free(A); lmi_matrix_free(B); lmi_matrix_free(C);
    return 0;
}

int main(void) {
    printf("=== LMI Advanced Applications ===\n\n");
    lmi_power_grid_stability();
    printf("\n");
    lmi_bz_passivity();
    printf("\nAll LMI advanced applications completed.\n");
    return 0;
}
