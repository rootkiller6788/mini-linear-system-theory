/* lqr_app2.c -- L7-2: LQG/LTR on quadrotor and DC motor servo
 *
 * Quadrotor UAV hover stabilization using LQG with LTR.
 * The DJI Phantom-like quadrotor uses an onboard IMU for
 * attitude estimation and LQG for stabilization.
 *
 * DC motor servo: precision position control with integral action.
 * Used in CNC machines, 3D printers (NEMA 17 stepper replaced
 * with brushless DC servo + LQI controller).
 */

#include "../include/lqr_core.h"
#include "../include/lqr_output.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* Quadrotor pitch axis: [theta (angle), q (rate)]
 * Inertia Iyy = 0.02 kg*m^2, arm length = 0.2 m */
static int lqr_quadrotor_hover(void) {
    double Iyy = 0.02, l_arm = 0.2, Kt = 1.1e-5;
    int n = 2, m = 1, p = 1;

    LQR_Matrix* A = lqr_matrix_create(n, n);
    LQR_Matrix* B = lqr_matrix_create(n, m);
    LQR_Matrix* C = lqr_matrix_create(p, n);
    A->data[0*n+1] = 1.0;
    B->data[1*m+0] = l_arm * Kt / Iyy;
    C->data[0*n+0] = 1.0;  /* Measure pitch angle */

    LQR_Matrix* Q = lqr_matrix_create(n, n);
    Q->data[0] = 500.0; Q->data[3] = 10.0;
    LQR_Matrix* R = lqr_matrix_create(m, m);
    R->data[0] = 0.1;

    LQR_System sys = {A, B, C, n, m, p, LQR_CONTINUOUS};

    /* Standard LQR */
    LQR_Solution* sol = lqr_solve(A, B, Q, R, false);
    printf("Quadrotor Pitch LQR\n");
    if (sol && sol->converged) {
        printf("  K = [%.3f %.3f]\n", sol->K->data[0], sol->K->data[1]);
        printf("  Closed-loop poles: %.3f, %.3f\n",
            sol->closed_loop_poles[0], sol->closed_loop_poles[1]);
        lqr_solution_free(sol);
    }

    /* LTR recovery */
    LQR_LTR* ltr = lqr_ltr_input(&sys, 100.0, Q, R);
    if (ltr) {
        printf("  LTR recovery error: %.4f (%s)\n",
            ltr->recovery_error,
            ltr->recovery_achieved ? "RECOVERED" : "PARTIAL");
        printf("  Recovered PM: %.0f deg\n", ltr->phase_margin);
        ltr_free(ltr);
    }

    lqr_matrix_free(A); lqr_matrix_free(B); lqr_matrix_free(C);
    lqr_matrix_free(Q); lqr_matrix_free(R);
    return 0;
}

/* DC Motor Servo with LQI (Linear Quadratic Integral)
 * Motor: Kt=0.1 Nm/A, Ke=0.1 V*s/rad, R=2 ohm, L=0.5 mH, J=0.02, B=0.01
 * Augment with integral of position error for zero steady-state error */
static int lqr_servo_lqi(void) {
    double R=2.0, L=0.0005, Ke=0.1, Kt=0.1, J=0.02, B=0.01;
    int n = 2, m = 1;

    LQR_Matrix* A = lqr_matrix_create(n, n);
    LQR_Matrix* B = lqr_matrix_create(n, m);
    A->data[0] = -R/L;  A->data[1] = -Ke/L;
    A->data[2] = Kt/J;  A->data[3] = -B/J;
    B->data[0] = 1.0/L; B->data[2] = 0;

    LQR_Matrix* Q = lqr_matrix_create(n, n);
    Q->data[0] = 1.0; Q->data[3] = 0.1;
    LQR_Matrix* Rmat = lqr_matrix_create(m, m);
    Rmat->data[0] = 0.01;
    LQR_Matrix* Qi = lqr_matrix_create(1, 1);
    Qi->data[0] = 100.0; /* Integral weight */

    LQR_System sys = {A, B, NULL, n, m, 0, LQR_CONTINUOUS};
    LQR_LQG* lqi = lqr_lqi_design(&sys, Q, Rmat, Qi);

    printf("DC Motor Servo with LQI\n");
    if (lqi && lqi->is_separated) {
        printf("  Augmented state dim: %d (2 motor + 1 integrator)\n", n+1);
        printf("  LQI gains: [");
        for (int i = 0; i < 3; i++)
            printf("%.4f%s", lqi->K_lqr->data[i], i<2?", ":"");
        printf("]\n");
        lqg_free(lqi);
    } else {
        printf("  LQI design failed\n");
    }

    lqr_matrix_free(A); lqr_matrix_free(B);
    lqr_matrix_free(Q); lqr_matrix_free(Rmat); lqr_matrix_free(Qi);
    return 0;
}

int main(void) {
    printf("=== LQR Advanced Applications ===\n\n");
    lqr_quadrotor_hover();
    printf("\n");
    lqr_servo_lqi();
    printf("\nAll LQR advanced applications completed.\n");
    return 0;
}
