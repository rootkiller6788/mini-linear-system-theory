/* lqr_applications.c -- L7: LQR applications to real systems
 *
 * Apollo Lunar Module descent control (NASA, 1969):
 * The LM used optimal control concepts for powered descent.
 * This implementation models the 1D descent dynamics.
 *
 * Boeing 747 longitudinal autopilot (altitude hold):
 * LQR-based altitude-hold controller with pitch attitude feedback.
 *
 * References:
 *   NASA Apollo Lunar Module Descent Guidance (TR D-6720)
 *   McRuer, Ashkenas & Graham (1973) Aircraft Dynamics and
 *     Automatic Control
 */

#include "../include/lqr_core.h"
#include "../include/lqr_output.h"
#include "../include/lqr_analysis.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* Lunar module 1D descent dynamics
 * State: [altitude (m), vertical velocity (m/s)]
 * Control: thrust (N)
 * m = 15000 kg (LM mass), g_moon = 1.62 m/s^2 */
static int lqr_lunar_descent(void) {
    double m_lm = 15000.0, g_moon = 1.62;
    int n = 2, m = 1;

    LQR_Matrix* A = lqr_matrix_create(n, n);
    LQR_Matrix* B = lqr_matrix_create(n, m);
    A->data[0*n+1] = 1.0;  /* dh/dt = v */
    B->data[1*n+0] = 1.0 / m_lm; /* dv/dt = F/m - g */

    LQR_Matrix* Q = lqr_matrix_eye(n);
    Q->data[0*n+0] = 10.0; /* Weight altitude error */
    Q->data[1*n+1] = 1.0;  /* Weight velocity */
    LQR_Matrix* R = lqr_matrix_create(m, m);
    R->data[0] = 0.001;    /* Penalize fuel usage */

    LQR_System sys = {A, B, NULL, n, m, 0, LQR_CONTINUOUS};
    LQR_Solution* sol = lqr_solve(A, B, Q, R, false);

    printf("Apollo LM Descent LQR (m=%.0f kg, g=%.2f m/s^2)\n", m_lm, g_moon);
    if (sol && sol->converged) {
        printf("  LQR gain K = [%.4f  %.4f]\n", sol->K->data[0], sol->K->data[1]);
        printf("  Closed-loop poles: ");
        for (int i = 0; i < n; i++)
            printf("%.3f ", sol->closed_loop_poles[i]);
        printf("\n  Cost: %.2f\n", sol->cost);
    } else {
        printf("  LQR failed to converge\n");
    }

    if (sol) lqr_solution_free(sol);
    lqr_matrix_free(A); lqr_matrix_free(B);
    lqr_matrix_free(Q); lqr_matrix_free(R);
    return 0;
}

/* Boeing 747 longitudinal autopilot (simplified short-period + phugoid)
 * State: [u (forward speed, ft/s), alpha (AoA, rad), theta (pitch, rad), q (pitch rate)]
 * Control: elevator deflection (rad) */
static int lqr_boeing747_autopilot(void) {
    int n = 4, m = 1;
    double A_data[16] = {
        -0.00643, 0.0263, -32.2, 0.0,
        -0.0941, -0.624, 0.0, 0.821,
        0.0, 0.0, 0.0, 1.0,
        -0.0222, -1.57, 0.0, -0.437
    };
    double B_data[4] = {0.0, -0.000579, 0.0, -0.122};

    LQR_Matrix* A = lqr_matrix_create(n, n);
    LQR_Matrix* B = lqr_matrix_create(n, m);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) A->data[i*n+j] = A_data[i*n+j];
        B->data[i*m] = B_data[i];
    }

    LQR_Matrix* Q = lqr_matrix_create(n, n);
    Q->data[0*n+0] = 1.0;   /* speed deviation */
    Q->data[2*n+2] = 100.0; /* pitch angle */
    LQR_Matrix* R = lqr_matrix_create(m, m);
    R->data[0] = 100.0;     /* elevator effort */

    LQR_System sys = {A, B, NULL, n, m, 0, LQR_CONTINUOUS};
    LQR_Solution* sol = lqr_solve(A, B, Q, R, false);

    printf("Boeing 747 Autopilot LQR (Mach 0.8, 40,000 ft)\n");
    if (sol && sol->converged) {
        printf("  LQR gains: ");
        for (int i = 0; i < m*n; i++) printf("%.4f ", sol->K->data[i]);
        printf("\n  Closed-loop eigenvalues:\n");
        for (int i = 0; i < n; i++) {
            printf("    %.4f", sol->closed_loop_poles[i]);
            if (i < n-1 && fabs(sol->closed_loop_poles[i] - sol->closed_loop_poles[i+1]) < 0.1)
                printf("  +/- j%.4f", fabs(sol->closed_loop_poles[++i]));
            printf("\n");
        }
        double gm = lqr_gain_margin_guaranteed(&sys, sol->K);
        double pm = lqr_phase_margin_guaranteed(&sys, sol->K);
        printf("  Guaranteed margins: GM >= %.1f dB, PM >= %.0f deg\n", gm, pm);
    }

    if (sol) lqr_solution_free(sol);
    lqr_matrix_free(A); lqr_matrix_free(B);
    lqr_matrix_free(Q); lqr_matrix_free(R);
    return 0;
}

int main(void) {
    printf("=== LQR Real-World Applications ===\n\n");
    lqr_lunar_descent();
    printf("\n");
    lqr_boeing747_autopilot();
    printf("\nAll LQR applications completed.\n");
    return 0;
}
