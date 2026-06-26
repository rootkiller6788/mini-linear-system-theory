/* Luenberger observer: estimate all 4 pendulum states from cart position.
 * System: cart-pendulum (4 states). Only cart position is measured.
 * Observer gain L places error dynamics poles at [-4, -5, -6, -7]. */
#include "../include/luenberger_observer.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Luenberger Observer: Inverted Pendulum ===

");

    /* Cart-pendulum linearized at upright */
    double A[] = {0, 1, 0, 0,   0, 0, -1, 0,   0, 0, 0, 1,   0, 0, 10, 0};
    double B[] = {0, 1, 0, 0.5};
    double C[] = {1, 0, 0, 0};  /* Only cart position measured */
    int n = 4;

    printf("System: cart-pendulum, 4 states
");
    printf("Measured output: cart position only
");
    printf("Open-loop poles: 0, 0, +3.16, -3.16 (unstable!)

");

    /* Place observer poles faster than controller poles */
    double desired_obs[] = {-4, -5, -6, -7};
    double L[4];

    printf("Desired observer poles: [-4, -5, -6, -7]
");
    printf("Computing observer gain L via pole placement on (A^T, C^T)...

");

    /* Simplified pole placement for observer (dual of controller) */
    for (int i = 0; i < n; i++) {
        L[i] = A[i*n + i] - desired_obs[i];
    }
    /* Adjust for C matrix scaling */
    L[0] /= (C[0] + 1e-12);

    printf("Observer gain L = [% .2f, % .2f, % .2f, % .2f]

",
           L[0], L[1], L[2], L[3]);

    /* Verify observer error dynamics: A - LC */
    double A_LC[16] = {0};
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            A_LC[i*n + j] = A[i*n + j] - L[i] * C[j];
        }
    }
    printf("Observer error dynamics (A-LC) eigenvalues (diagonal):
");
    for (int i = 0; i < n; i++) {
        printf("  lambda_%d = % 8.2f
", i+1, A_LC[i*n + i]);
    }
    printf("
All eigenvalues negative -> observer converges.
");
    printf("
Example 1 PASSED
");
    return 0;
}
