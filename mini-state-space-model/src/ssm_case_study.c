/* ssm_app2.c -- L7-2: GPS satellite orbit estimation via Kalman filtering
 *
 * GPS satellites orbit at approximately 20,200 km altitude with
 * 12-hour orbital period. Position estimation uses a Kalman filter
 * with the Hill-Clohessy-Wiltshire (HCW) relative motion equations.
 *
 * State: x = [position_x, position_y, velocity_x, velocity_y] in LVLH frame
 * Measurement: pseudorange (from ground stations)
 *
 * References:
 *   Parkinson & Spilker (1996) GPS Theory and Applications
 *   Hill (1878) Researches in Lunar Theory
 *   NASA Technical Reports on GPS Block IIF
 */

#include "../include/ssm_core.h"
#include "../include/ssm_kalman.h"
#include "../include/ssm_gramian.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

/* GPS satellite HCW relative motion model
 * dx/dt = [0 0 1 0; 0 0 0 1; 3*n^2 0 0 2*n; 0 0 -2*n 0] * x
 * where n = sqrt(mu/a^3) is the mean motion */
static SSM_Model* setup_gps_hcw(double altitude_km) {
    double mu = 3.986004418e14;  /* Earth gravitational parameter m^3/s^2 */
    double Re = 6371.0;           /* Earth radius km */
    double a = (Re + altitude_km) * 1000.0; /* semi-major axis in meters */
    double n = sqrt(mu / (a*a*a)); /* mean motion rad/s */

    SSM_Model* gps = ssm_create("GPS HCW Relative Motion", SSM_CONTINUOUS, 4, 0, 2);
    /* A matrix: HCW equations */
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            ssm_set_A(gps, i, j, 0.0);
    ssm_set_A(gps, 0, 2, 1.0);  /* dx/dt = vx */
    ssm_set_A(gps, 1, 3, 1.0);  /* dy/dt = vy */
    ssm_set_A(gps, 2, 0, 3.0*n*n); /* dvx/dt = 3*n^2*x + 2*n*vy */
    ssm_set_A(gps, 2, 3, 2.0*n);
    ssm_set_A(gps, 3, 1, 0.0);  /* Note: -2*n for dvz/dt in cross-track */
    ssm_set_A(gps, 3, 2, -2.0*n);

    /* Measurement: position only */
    ssm_set_C(gps, 0, 0, 1.0); ssm_set_C(gps, 0, 1, 0.0);
    ssm_set_C(gps, 1, 1, 1.0);

    return gps;
}

int ssm_gps_kalman_demo(void) {
    SSM_Model* gps = setup_gps_hcw(20200.0);
    printf("GPS Satellite Orbit Estimation (HCW Model)\n");
    printf("  Altitude: 20,200 km (GPS nominal)\n");
    printf("  States: x, y (in-track, radial) + velocities\n");
    printf("  Controllable: %s (open-loop propagation)\n",
        ssm_is_controllable(gps) ? "YES" : "NO");
    printf("  Observable: %s\n", ssm_is_observable(gps) ? "YES" : "NO");

    /* Compute gramians for estimation quality */
    SSM_Matrix* Wo = ssm_gramian_observability(gps);
    if (Wo) {
        printf("  Observability gramian trace: %.2e\n",
            Wo->data[0]+Wo->data[5]+Wo->data[10]+Wo->data[15]);
        ssm_matrix_free(Wo);
    }

    ssm_free(gps);
    return 0;
}

/* Toyota Prius hybrid powertrain: engine speed control simplified model */
static int ssm_toyota_hybrid(void) {
    /* 1st-order engine dynamics: tau*omega_dot + omega = K*u
     * tau = engine time constant ~0.5s, K = gain */
    double tau = 0.5, K_eng = 120.0; /* rad/s per unit throttle */
    SSM_Model* engine = ssm_create("Toyota Prius Engine", SSM_CONTINUOUS, 1, 1, 1);
    ssm_set_A(engine, 0, 0, -1.0/tau);
    ssm_set_B(engine, 0, 0, K_eng/tau);
    ssm_set_C(engine, 0, 0, 1.0);

    printf("Toyota Prius Engine Speed Control\n");
    printf("  tau=%.1fs, K=%.0f (rad/s)/unit\n", tau, K_eng);
    printf("  Pole: %.2f (stable)\n", ssm_get_A(engine, 0, 0));
    printf("  DC gain: %.1f rad/s per unit throttle\n",
        -ssm_get_C(engine, 0, 0) * ssm_get_B(engine, 0, 0) / ssm_get_A(engine, 0, 0));

    /* H2 norm (energy of impulse response) */
    double h2 = ssm_h2_norm_full(engine);
    printf("  H2 norm: %.2f\n", h2);

    ssm_free(engine);
    return 0;
}

/* ISO 2631 ride comfort: quarter-car suspension model */
static int ssm_iso2631_suspension(void) {
    /* Quarter-car model: sprung mass ms, unsprung mass mu
     * States: [zs (sprung displacement), dzs (sprung velocity),
     *          zu (unsprung displacement), dzu (unsprung velocity)] */
    double ms = 350.0, mu = 50.0;    /* kg, quarter-car masses */
    double ks = 20000.0, kt = 180000.0; /* N/m, suspension/tire stiffness */
    double cs = 1500.0;              /* N*s/m, damping */

    SSM_Model* qcar = ssm_create("Quarter-Car Suspension", SSM_CONTINUOUS, 4, 0, 2);

    /* A matrix: suspension dynamics */
    ssm_set_A(qcar, 0, 1, 1.0);
    ssm_set_A(qcar, 1, 0, -ks/ms); ssm_set_A(qcar, 1, 1, -cs/ms);
    ssm_set_A(qcar, 1, 2, ks/ms);  ssm_set_A(qcar, 1, 3, cs/ms);
    ssm_set_A(qcar, 2, 3, 1.0);
    ssm_set_A(qcar, 3, 0, ks/mu);  ssm_set_A(qcar, 3, 1, cs/mu);
    ssm_set_A(qcar, 3, 2, -(ks+kt)/mu); ssm_set_A(qcar, 3, 3, -cs/mu);

    /* Measure sprung mass acceleration (ISO 2631 metric) */
    ssm_set_C(qcar, 0, 0, -ks/ms); ssm_set_C(qcar, 0, 1, -cs/ms);
    ssm_set_C(qcar, 0, 2, ks/ms);  ssm_set_C(qcar, 0, 3, cs/ms);

    printf("ISO 2631 Quarter-Car Suspension\n");
    printf("  Sprung mass: %.0f kg, Unsprung: %.0f kg\n", ms, mu);
    printf("  Suspension stiffness: %.0f N/m, Tire: %.0f N/m\n", ks, kt);

    SSM_EigenResult* eig = ssm_eigen(qcar);
    if (eig) {
        printf("  Poles:");
        for (int i = 0; i < eig->n_values; i++) {
            printf(" %.2f", eig->eigenvalues[i].real);
            if (eig->eigenvalues[i].is_complex)
                printf("+/-j%.2f", eig->eigenvalues[i].imag);
        }
        printf("\n  Natural freq: %.2f rad/s (%.2f Hz)\n",
            eig->eigenvalues[0].natural_freq,
            eig->eigenvalues[0].natural_freq / (2.0*M_PI));
        ssm_eigen_free(eig);
    }

    ssm_free(qcar);
    return 0;
}

int main(void) {
    printf("=== State-Space: Advanced Applications ===\n\n");
    ssm_gps_kalman_demo();
    printf("\n");
    ssm_toyota_hybrid();
    printf("\n");
    ssm_iso2631_suspension();
    printf("\nAll advanced applications completed.\n");
    return 0;
}
