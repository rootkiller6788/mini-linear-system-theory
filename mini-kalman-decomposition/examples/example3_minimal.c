#include "kd_core.h"
#include "kd_minreal.h"
#include "kd_canonical.h"
#include <stdio.h>

int main(void) {
    printf("============================================\n");
    printf("  Minimal Realization from Transfer Function\n");
    printf("============================================\n\n");

    /* G(s) = (s+2) / (s^3 + 6s^2 + 11s + 6) */
    double num[] = {1, 2};
    double den[] = {6, 11, 6};

    KDSystem* sys = kd_realization_from_tf(num, 1, den, 3);
    printf("--- Realization from TF ---\n");
    kd_system_print(sys);

    /* Check if minimal */
    bool minimal = kd_is_minimal(sys);
    printf("Is minimal: %s\n", minimal ? "YES" : "NO");

    /* Get minimal realization */
    KDSystem* minreal = kd_minimal_realization(sys);
    printf("--- Minimal Realization ---\n");
    int mc = kd_mcmillan_degree(sys);
    printf("McMillan degree: %d\n", mc);
    kd_system_print(minreal);

    /* Markov parameters */
    double* h = kd_markov_parameters(sys, 6);
    printf("Markov parameters: ");
    for (int i = 0; i < 6; i++) printf("%.4f ", h[i]);
    printf("\n");

    /* Eigenvalues */
    int ne; double* ev = kd_eigenvalues(sys->A, &ne);
    printf("Eigenvalues: ");
    for (int i = 0; i < ne; i++) printf("%.4f ", ev[i]);
    printf("\n");

    free(h); kd_eigenvalues_free(ev);
    kd_system_free(minreal); kd_system_free(sys);
    return 0;
}
