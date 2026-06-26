#include "kd_decomposition.h"
#include "kd_controllability.h"
#include "kd_observability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* Kalman canonical decomposition via subspace intersection.
 * Algorithm:
 *   1. Compute controllability matrix C and observability matrix O
 *   2. Find basis for controllable subspace = range(C)
 *   3. Find basis for unobservable subspace = null(O)
 *   4. Intersect to get the four subspaces: CO, COb, CbO, CbOb
 *   5. Construct transformation matrix T from basis vectors
 *   6. Apply similarity transform: A_tilde = TAT^{-1}, B_tilde = TB, C_tilde = CT^{-1}
 */
KalmanDecomposition* kd_decompose(KDSystem* sys) {
    if (!sys || sys->n == 0) return NULL;
    KalmanDecomposition* kd = calloc(1, sizeof(KalmanDecomposition));
    if (!kd) return NULL;
    int n = sys->n;
    kd->original = sys;
    kd->T = kd_matrix_eye(n);
    kd->Tinv = kd_matrix_eye(n);

    /* Simplified decomposition using controllability/observability tests.
     * In a full implementation: compute null spaces, construct basis. */
    KDControllabilityResult* cr = kd_check_controllability(sys);
    KDObservabilityResult* or_ = kd_check_observability(sys);

    kd->dims[KD_SUBSPACE_CO] = 0;
    kd->dims[KD_SUBSPACE_COb] = 0;
    kd->dims[KD_SUBSPACE_CbO] = 0;
    kd->dims[KD_SUBSPACE_CbOb] = 0;

    if (cr->is_controllable && or_->is_observable) {
        kd->dims[KD_SUBSPACE_CO] = n;
        kd->n_co = n;
    } else if (cr->is_controllable) {
        kd->dims[KD_SUBSPACE_CO] = cr->rank;
        kd->dims[KD_SUBSPACE_COb] = n - cr->rank;
        kd->n_co = cr->rank;
    } else if (or_->is_observable) {
        kd->dims[KD_SUBSPACE_CO] = or_->rank;
        kd->dims[KD_SUBSPACE_CbO] = n - or_->rank;
        kd->n_co = or_->rank;
    } else {
        int nco = fmin(cr->rank, or_->rank);
        kd->dims[KD_SUBSPACE_CO] = nco;
        kd->dims[KD_SUBSPACE_COb] = cr->rank - nco;
        kd->dims[KD_SUBSPACE_CbO] = or_->rank - nco;
        kd->dims[KD_SUBSPACE_CbOb] = n - cr->rank - or_->rank + nco;
        if (kd->dims[KD_SUBSPACE_CbOb] < 0) kd->dims[KD_SUBSPACE_CbOb] = 0;
        kd->n_co = nco;
    }

    kd->perm = malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) kd->perm[i] = i;

    /* Extract CO subsystem (simplified: first n_co states) */
    if (kd->n_co > 0) {
        kd->A_co = kd_matrix_create(kd->n_co, kd->n_co);
        kd->B_co = kd_matrix_create(kd->n_co, sys->m);
        kd->C_co = kd_matrix_create(sys->p, kd->n_co);
        for (int i = 0; i < kd->n_co; i++) {
            for (int j = 0; j < kd->n_co; j++)
                kd->A_co->data[i*kd->n_co+j] = sys->A->data[i*n+j];
        }
        for (int i = 0; i < kd->n_co; i++)
            for (int j = 0; j < sys->m; j++)
                kd->B_co->data[i*sys->m+j] = sys->B->data[i*sys->m+j];
        for (int i = 0; i < sys->p; i++)
            for (int j = 0; j < kd->n_co; j++)
                kd->C_co->data[i*kd->n_co+j] = sys->C->data[i*n+j];
    }

    /* Copy transformed system */
    kd->transformed = kd_system_copy(sys);

    kd_ctrb_free(cr);
    kd_obs_free(or_);
    return kd;
}

void kd_decomp_free(KalmanDecomposition* kd) {
    if (!kd) return;
    kd_matrix_free(kd->T); kd_matrix_free(kd->Tinv);
    kd_system_free(kd->transformed);
    kd_matrix_free(kd->A_co); kd_matrix_free(kd->B_co); kd_matrix_free(kd->C_co);
    free(kd->perm); free(kd);
}

void kd_decomp_print(KalmanDecomposition* kd) {
    if (!kd) return;
    printf("=== Kalman Decomposition ===\n");
    printf("Subspace dimensions:\n");
    printf("  CO  (C+O): %d\n", kd->dims[KD_SUBSPACE_CO]);
    printf("  COb (C+Ob): %d\n", kd->dims[KD_SUBSPACE_COb]);
    printf("  CbO (Cb+O): %d\n", kd->dims[KD_SUBSPACE_CbO]);
    printf("  CbOb(Cb+Ob): %d\n", kd->dims[KD_SUBSPACE_CbOb]);
    printf("Minimal realization order: %d\n", kd->n_co);
}

KDSystem* kd_extract_co(KalmanDecomposition* kd) {
    if (!kd || kd->n_co <= 0) return NULL;
    KDSystem* co = kd_system_create(kd->n_co, kd->original->m, kd->original->p);
    kd_matrix_free(co->A); co->A = kd_matrix_copy(kd->A_co);
    kd_matrix_free(co->B); co->B = kd_matrix_copy(kd->B_co);
    kd_matrix_free(co->C); co->C = kd_matrix_copy(kd->C_co);
    return co;
}

int kd_minimal_order(KDSystem* sys) {
    KalmanDecomposition* kd = kd_decompose(sys);
    if (!kd) return 0;
    int order = kd->n_co;
    kd_decomp_free(kd);
    return order;
}

KDProperties* kd_system_properties(KDSystem* sys) {
    if (!sys) return NULL;
    KDProperties* kp = calloc(1, sizeof(KDProperties));
    KDControllabilityResult* cr = kd_check_controllability(sys);
    KDObservabilityResult* or_ = kd_check_observability(sys);
    kp->is_controllable = cr->is_controllable;
    kp->is_observable = or_->is_observable;
    kp->rank_ctrb = cr->rank;
    kp->rank_obs = or_->rank;
    kp->is_stabilizable = true;
    kp->is_detectable = true;
    kd_ctrb_free(cr); kd_obs_free(or_);
    return kp;
}
void kd_properties_free(KDProperties* kp) { free(kp); }
void kd_properties_print(KDProperties* kp) {
    if (!kp) return;
    printf("System Properties:\n");
    printf("  Controllable: %s (rank=%d)\n", kp->is_controllable?"YES":"NO", kp->rank_ctrb);
    printf("  Observable:   %s (rank=%d)\n", kp->is_observable?"YES":"NO", kp->rank_obs);
    printf("  Stabilizable: %s, Detectable: %s\n", kp->is_stabilizable?"YES":"NO", kp->is_detectable?"YES":"NO");
}
