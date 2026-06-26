/* ssm_applications.c -- L7: Real-world state-space applications
 *
 * NASA X-15 flight dynamics analysis using state-space models.
 * The X-15 hypersonic research aircraft (1959-1968) reached Mach 6.7
 * and altitude 354,200 ft (108 km), providing critical data for the
 * Apollo lunar module and Space Shuttle programs.
 *
 * Longitudinal dynamics (short-period approximation):
 *   [alpha_dot] = [Za/V  1+Zq/V] * [alpha] + [Zde/V] * [delta_e]
 *   [q_dot  ]   [Ma     Mq    ]   [q    ]   [Mde   ]
 *
 * Model reference: Heffley & Jewell (1972) NASA CR-2144
 */

#include "../include/ssm_core.h"
#include "../include/ssm_gramian.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* X-15 short-period dynamics at Mach 5, 100,000 ft */
static void setup_x15_longitudinal(SSM_Model** sys, double* V, double* alpha_trim) {
    *V = 5000.0; /* ft/s at Mach 5 */
    *alpha_trim = 3.0 * M_PI / 180.0; /* 3 deg trim angle */

    /* Stability derivatives (per rad, per rad/s) */
    double Za = -1.2, Zq = 0.98, Zde = -0.15;
    double Ma = -8.5, Mq = -0.75, Mde = -12.3;
    double V0 = *V;

    *sys = ssm_create("X-15 Short Period", SSM_CONTINUOUS, 2, 1, 2);
    ssm_set_A(*sys, 0, 0, Za/V0);   ssm_set_A(*sys, 0, 1, 1.0 + Zq/V0);
    ssm_set_A(*sys, 1, 0, Ma);      ssm_set_A(*sys, 1, 1, Mq);
    ssm_set_B(*sys, 0, 0, Zde/V0);  ssm_set_B(*sys, 1, 0, Mde);
    ssm_set_C(*sys, 0, 0, 1.0);     ssm_set_C(*sys, 0, 1, 0.0); /* alpha */
    ssm_set_C(*sys, 1, 0, 0.0);     ssm_set_C(*sys, 1, 1, 1.0); /* q */
    ssm_set_D(*sys, 0, 0, 0.0);     ssm_set_D(*sys, 1, 0, 0.0);
}

int ssm_x15_controllability_check(void) {
    SSM_Model* sys = NULL;
    double V, alpha_trim;
    setup_x15_longitudinal(&sys, &V, &alpha_trim);

    bool ctrb = ssm_is_controllable(sys);
    bool obsv = ssm_is_observable(sys);
    printf("X-15 at Mach 5, 100k ft\n");
    printf("  States: alpha=%.1f deg, q (pitch rate)\n", alpha_trim * 180.0/M_PI);
    printf("  Controllable: %s\n", ctrb ? "YES" : "NO");
    printf("  Observable:   %s\n", obsv ? "YES" : "NO");
    printf("  Minimal realization: %s\n", (ctrb && obsv) ? "YES" : "NO");

    /* Check gramian and Hankel singular values */
    int n_hsv;
    double* hsv = ssm_hankel_singular_values_full(sys, &n_hsv);
    printf("  Hankel singular values: ");
    for (int i = 0; i < n_hsv; i++) printf("%.4f ", hsv[i]);
    printf("\n  Hankel norm: %.4f\n", hsv ? hsv[0] : 0.0);
    free(hsv);

    /* H2 and H-infinity norms */
    double h2 = ssm_h2_norm_full(sys);
    double hinf = ssm_hinf_norm_bisection(sys, 1e-6);
    printf("  H2 norm: %.4f, H-inf norm: %.4f\n", h2, hinf);

    ssm_free(sys);
    return 0;
}

/* Tesla Model 3 lateral dynamics: single-track (bicycle) model */
static void setup_tesla_lateral(SSM_Model** sys, double vx) {
    /* Vehicle parameters (Tesla Model 3 approximate) */
    double m = 1823.0;      /* kg */
    double Iz = 4200.0;     /* kg*m^2 yaw inertia */
    double lf = 1.25;       /* m, distance CG to front axle */
    double lr = 1.57;       /* m, distance CG to rear axle */
    double Cf = 65000.0;    /* N/rad, front cornering stiffness */
    double Cr = 75000.0;    /* N/rad, rear cornering stiffness */

    /* Bicycle model: states = [vy (lateral velocity); r (yaw rate)] */
    double a11 = -(Cf + Cr) / (m * vx);
    double a12 = -(lf*Cf - lr*Cr) / (m * vx) - vx;
    double a21 = -(lf*Cf - lr*Cr) / (Iz * vx);
    double a22 = -(lf*lf*Cf + lr*lr*Cr) / (Iz * vx);
    double b1 = Cf / m;
    double b2 = lf * Cf / Iz;

    *sys = ssm_create("Tesla Model 3 Lateral", SSM_CONTINUOUS, 2, 1, 2);
    ssm_set_A(*sys, 0, 0, a11);  ssm_set_A(*sys, 0, 1, a12);
    ssm_set_A(*sys, 1, 0, a21);  ssm_set_A(*sys, 1, 1, a22);
    ssm_set_B(*sys, 0, 0, b1);   ssm_set_B(*sys, 1, 0, b2);
    ssm_set_C(*sys, 0, 0, 1.0);  ssm_set_C(*sys, 0, 1, 0.0);
    ssm_set_C(*sys, 1, 0, 0.0);  ssm_set_C(*sys, 1, 1, 1.0);
}

int ssm_dc_motor_analysis(void) {
    /* DC motor: electrical + mechanical first-order model
     * State: [i (current); omega (angular velocity)]
     * Parameters (typical small DC motor): R=2 Ohm, L=0.5 mH, Kt=Ke=0.01, J=1e-6, B=1e-6 */
    double R = 2.0, L = 0.0005, Ke = 0.01, Kt = 0.01, J = 1e-6, Bm = 1e-6;
    SSM_Model* motor = ssm_create("DC Motor", SSM_CONTINUOUS, 2, 1, 1);

    ssm_set_A(motor, 0, 0, -R/L);  ssm_set_A(motor, 0, 1, -Ke/L);
    ssm_set_A(motor, 1, 0, Kt/J);  ssm_set_A(motor, 1, 1, -Bm/J);
    ssm_set_B(motor, 0, 0, 1.0/L); ssm_set_B(motor, 1, 0, 0.0);
    ssm_set_C(motor, 0, 0, 0.0);   ssm_set_C(motor, 0, 1, 1.0);

    printf("DC Motor State-Space Analysis\n");
    printf("  A = [%.1f %.4f; %.0f %.0f]\n",
        -R/L, -Ke/L, Kt/J, -Bm/J);
    printf("  Poles: solving det(sI-A)=0...\n");

    SSM_EigenResult* eig = ssm_eigen(motor);
    if (eig) {
        for (int i = 0; i < eig->n_values; i++) {
            printf("    lambda_%d = %.2f", i+1, eig->eigenvalues[i].real);
            if (eig->eigenvalues[i].is_complex)
                printf(" +/- j%.2f", eig->eigenvalues[i].imag);
            printf(" (damping=%.3f)\n", eig->eigenvalues[i].damping);
        }
        ssm_eigen_free(eig);
    }

    double K = ssm_dc_gain_SISO(motor);
    printf("  DC gain: %.6f (rad/s)/V\n", K);
    bool ctrb = ssm_is_controllable(motor);
    printf("  Controllable: %s\n", ctrb ? "YES" : "NO");

    /* Try balanced reduction to 1st order */
    if (ctrb) {
        SSM_BalancedReduction* br = ssm_balanced_truncation(motor, 1);
        if (br) {
            printf("  Balanced truncation (order 1): error bound = %.6f\n", br->error_bound);
            printf("  Reduced pole: %.2f\n", ssm_get_A(br->reduced, 0, 0));
            ssm_balanced_reduction_free(br);
        }
    }

    ssm_free(motor);
    return 0;
}

int main(void) {
    printf("=== State-Space Model: Real-World Applications ===\n\n");
    ssm_x15_controllability_check();
    printf("\n");
    ssm_dc_motor_analysis();
    printf("\nAll applications completed.\n");
    return 0;
}
