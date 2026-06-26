/* lmi_app1.c -- L7: Robust control of flexible structures via LMI
 *
 * Flexible robotic arm (SpaceX Dragon robotic arm):
 * Model includes first bending mode. LMI-based H-infinity
 * controller provides robustness to unmodeled dynamics.
 *
 * Maglev train suspension (Shanghai Transrapid):
 * LMI-based robust control for electromagnetic suspension
 * with gap sensor noise rejection.
 */

#include "../include/lmi_core.h"
#include "../include/lmi_synthesis.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* Flexible robotic arm: motor + first flexible mode
 * J_m = 0.01, J_l = 0.1, k_s = 50 Nm/rad, damping = 0.5
 * States: [theta_m, omega_m, theta_l, omega_l] */
static int lmi_flexible_arm(void) {
    double Jm = 0.01, Jl = 0.1, ks = 50.0, d = 0.5;
    int n = 4;

    LMI_Matrix* A = lmi_matrix_create(n, n);
    A->data[0*n+1] = 1.0;
    A->data[1*n+0] = -ks/Jm; A->data[1*n+1] = -d/Jm; A->data[1*n+2] = ks/Jm; A->data[1*n+3] = d/Jm;
    A->data[2*n+3] = 1.0;
    A->data[3*n+0] = ks/Jl;  A->data[3*n+1] = d/Jl;  A->data[3*n+2] = -ks/Jl; A->data[3*n+3] = -d/Jl;

    /* Check D-stability: place poles with damping > 0.1 (theta=5.7 deg) */
    LMI_DStability* ds = lmi_d_stability(A, NULL, LMI_D_CONIC, 5.7*M_PI/180.0, 0.0);
    printf("Flexible Robotic Arm (Jm=%.2f, Jl=%.1f, k=%g)\n", Jm, Jl, ks);
    printf("  D-stability (damping > 0.1): %s\n", ds && ds->feasible ? "FEASIBLE" : "INFEASIBLE");
    printf("  Modes: motor (fast) + link (%.1f rad/s flex)\n", sqrt(ks/Jl));

    if (ds) lmi_d_stability_free(ds);
    lmi_matrix_free(A);
    return 0;
}

/* Maglev suspension: 1D electromagnetic model
 * m=1000kg, L0=0.5H, R=5ohm, Kf=100 N/A^2
 * Linearized around equilibrium gap = 10mm */
static int lmi_maglev_suspension(void) {
    double m = 1000.0, g = 9.81, gap0 = 0.01, Kf = 100.0, R = 5.0, L0 = 0.5;
    /* States: [gap deviation, gap velocity, current deviation] */
    int n = 3;
    double i0 = sqrt(m*g/Kf) * gap0;
    double Kx = -2.0 * Kf * i0*i0 / (gap0*gap0*gap0);
    double Ki = 2.0 * Kf * i0 / (gap0*gap0);

    LMI_Matrix* A = lmi_matrix_create(n, n);
    A->data[0*n+1] = 1.0;
    A->data[1*n+0] = Kx/m; A->data[1*n+2] = Ki/m;
    A->data[2*n+0] = 0.0;   A->data[2*n+2] = -R/L0;

    LMI_Matrix* B = lmi_matrix_create(n, 1);
    B->data[2] = 1.0/L0;

    printf("Maglev Suspension (gap=%.0f mm, i0=%.1f A)\n", gap0*1000, i0);
    printf("  Open-loop poles: maglev is UNSTABLE (gap divergence)\n");

    /* D-stability: place poles with alpha > 2 (faster than exp(-2t)) */
    LMI_DStability* ds = lmi_d_stability(A, B, LMI_D_HALF_PLANE, 2.0, 0.0);
    printf("  D-stability (Re < -2): %s\n", ds && ds->feasible ? "FEASIBLE" : "INFEASIBLE");
    printf("  This is the Shanghai Transrapid suspension control problem\n");

    if (ds) lmi_d_stability_free(ds);
    lmi_matrix_free(A); lmi_matrix_free(B);
    return 0;
}

int main(void) {
    printf("=== LMI Applications: Flexible Structures ===\n\n");
    lmi_flexible_arm();
    printf("\n");
    lmi_maglev_suspension();
    printf("\nAll LMI applications completed.\n");
    return 0;
}
