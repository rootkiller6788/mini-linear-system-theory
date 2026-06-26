#include "kd_core.h"
#include "kd_decomposition.h"
#include "kd_controllability.h"
#include "kd_observability.h"
#include "kd_minreal.h"
#include <stdio.h>

int main(void) {
    printf("============================================\n");
    printf("  Kalman Decomposition Demo\n");
    printf("============================================\n\n");

    /* Create a 3rd-order SISO system */
    KDSystem* sys = kd_system_create(3, 1, 1);
    kd_system_set_A(sys, 0, 0, 0.0); kd_system_set_A(sys, 0, 1, 1.0); kd_system_set_A(sys, 0, 2, 0.0);
    kd_system_set_A(sys, 1, 0, 0.0); kd_system_set_A(sys, 1, 1, 0.0); kd_system_set_A(sys, 1, 2, 1.0);
    kd_system_set_A(sys, 2, 0, -6.0); kd_system_set_A(sys, 2, 1, -11.0); kd_system_set_A(sys, 2, 2, -6.0);
    kd_system_set_B(sys, 0, 0, 0.0); kd_system_set_B(sys, 1, 0, 0.0); kd_system_set_B(sys, 2, 0, 1.0);
    kd_system_set_C(sys, 0, 0, 1.0); kd_system_set_C(sys, 0, 1, 0.0); kd_system_set_C(sys, 0, 2, 0.0);

    printf("--- Original System ---\n");
    kd_system_print(sys);

    /* Controllability check */
    KDControllabilityResult* cr = kd_check_controllability(sys);
    printf("--- Controllability ---\n");
    kd_ctrb_print(cr);
    kd_ctrb_free(cr);

    /* Observability check */
    KDObservabilityResult* or_ = kd_check_observability(sys);
    printf("--- Observability ---\n");
    kd_obs_print(or_);
    kd_obs_free(or_);

    /* Kalman decomposition */
    printf("--- Kalman Decomposition ---\n");
    KalmanDecomposition* kd = kd_decompose(sys);
    kd_decomp_print(kd);

    /* Extract minimal realization */
    KDSystem* minreal = kd_extract_co(kd);
    printf("--- Minimal Realization (CO subsystem) ---\n");
    kd_system_print(minreal);

    /* System properties */
    KDProperties* kp = kd_system_properties(sys);
    kd_properties_print(kp);

    kd_properties_free(kp);
    kd_system_free(minreal);
    kd_decomp_free(kd);
    kd_system_free(sys);

    printf("============================================\n");
    return 0;
}
