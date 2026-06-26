#include "kd_core.h"
#include "kd_decomposition.h"
#include "kd_gramian.h"
#include "kd_canonical.h"
#include <stdio.h>

int main(void) {
    printf("============================================\n");
    printf("  Kalman Decomposition: 4th-Order System\n");
    printf("============================================\n\n");

    KDSystem* sys = kd_system_create(4, 1, 1);
    /* System with both controllable and observable parts */
    kd_system_set_A(sys, 0, 0, -1); kd_system_set_A(sys, 0, 1, 0); kd_system_set_A(sys, 0, 2, 0); kd_system_set_A(sys, 0, 3, 0);
    kd_system_set_A(sys, 1, 0, 0); kd_system_set_A(sys, 1, 1, -2); kd_system_set_A(sys, 1, 2, 0); kd_system_set_A(sys, 1, 3, 0);
    kd_system_set_A(sys, 2, 0, 0); kd_system_set_A(sys, 2, 1, 0); kd_system_set_A(sys, 2, 2, -3); kd_system_set_A(sys, 2, 3, 0);
    kd_system_set_A(sys, 3, 0, 0); kd_system_set_A(sys, 3, 1, 0); kd_system_set_A(sys, 3, 2, 0); kd_system_set_A(sys, 3, 3, -4);
    kd_system_set_B(sys, 0, 0, 1); kd_system_set_B(sys, 1, 0, 1); kd_system_set_B(sys, 2, 0, 0); kd_system_set_B(sys, 3, 0, 0);
    kd_system_set_C(sys, 0, 0, 1); kd_system_set_C(sys, 0, 1, 0); kd_system_set_C(sys, 0, 2, 1); kd_system_set_C(sys, 0, 3, 0);

    printf("System: 4th-order diagonal\n");
    KDProperties* kp = kd_system_properties(sys);
    kd_properties_print(kp);

    KalmanDecomposition* kd = kd_decompose(sys);
    kd_decomp_print(kd);

    printf("\nCharacteristic polynomial:\n");
    int deg; double* cp = kd_char_poly(sys->A, &deg);
    printf("  deg=%d, coeffs:", deg);
    for (int i = 0; i <= deg; i++) printf(" %.2f", cp[i]);
    printf("\n");

    /* Hankel singular values */
    int nsv; double* hsv = kd_hankel_singular_values(sys, &nsv);
    printf("\nHankel singular values (%d):\n", nsv);
    for (int i = 0; i < nsv; i++) printf("  sigma_%d = %.4f\n", i+1, hsv[i]);

    kd_char_poly_free(cp); kd_hsv_free(hsv);
    kd_properties_free(kp); kd_decomp_free(kd); kd_system_free(sys);
    return 0;
}
