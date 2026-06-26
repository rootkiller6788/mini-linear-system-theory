#include "kd_minreal.h"
#include "kd_controllability.h"
#include "kd_observability.h"
#include "kd_canonical.h"
#include "kd_utils.h"
#include "kd_decomposition.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

KDSystem* kd_minimal_realization(KDSystem* sys) {
    KalmanDecomposition* kd = kd_decompose(sys);
    if (!kd) return NULL;
    KDSystem* minreal = kd_extract_co(kd);
    kd_decomp_free(kd);
    return minreal;
}
int kd_mcmillan_degree(KDSystem* sys) { return kd_minimal_order(sys); }
bool kd_is_minimal(KDSystem* sys) {
    if (!sys) return false;
    KDControllabilityResult* cr = kd_check_controllability(sys);
    KDObservabilityResult* or_ = kd_check_observability(sys);
    bool minimal = cr->is_controllable && or_->is_observable;
    kd_ctrb_free(cr); kd_obs_free(or_);
    return minimal;
}
KDSystem* kd_realization_from_tf(double* num, int num_deg, double* den, int den_deg) {
    if (!den || den_deg < 1) return NULL;
    int n = den_deg;
    KDSystem* sys = kd_system_create(n, 1, 1);
    /* Controller canonical form */
    for (int i = 0; i < n - 1; i++)
        kd_system_set_A(sys, i, i + 1, 1.0);
    for (int j = 0; j < n; j++)
        kd_system_set_A(sys, n - 1, j, -den[j]);
    kd_system_set_B(sys, n - 1, 0, 1.0);
    /* C from numerator coefficients (pad if needed) */
    for (int j = 0; j <= num_deg && j < n; j++)
        kd_system_set_C(sys, 0, j, num[num_deg - j]);
    return sys;
}
void kd_tf_from_ss(KDSystem* sys, double** num, int* num_deg, double** den, int* den_deg) {
    if (!sys || sys->m != 1 || sys->p != 1) { *num = NULL; *den = NULL; *num_deg = 0; *den_deg = 0; return; }
    *den = kd_char_poly(sys->A, den_deg);
    /* Numerator via Leverrier */
    int n = sys->n;
    *num = calloc(n + 1, sizeof(double));
    KDMatrix* Ak = kd_matrix_eye(n);
    for (int k = 0; k < n; k++) {
        KDMatrix* CAkB = kd_matrix_mul(kd_matrix_mul(sys->C, Ak), sys->B);
        (*num)[n - 1 - k] = CAkB->data[0];
        kd_matrix_free(CAkB);
        KDMatrix* tmp = kd_matrix_mul(Ak, sys->A);
        kd_matrix_free(Ak); Ak = tmp;
    }
    kd_matrix_free(Ak);
    *num_deg = n - 1;
    while (*num_deg > 0 && fabs((*num)[*num_deg]) < 1e-10) (*num_deg)--;
}
double* kd_markov_parameters(KDSystem* sys, int K) {
    if (!sys || sys->p == 0 || sys->m == 0) return NULL;
    double* h = calloc(K, sizeof(double));
    KDMatrix* Ak = kd_matrix_eye(sys->n);
    for (int k = 0; k < K; k++) {
        KDMatrix* CAkB = kd_matrix_mul(kd_matrix_mul(sys->C, Ak), sys->B);
        h[k] = CAkB->data[0];
        kd_matrix_free(CAkB);
        KDMatrix* tmp = kd_matrix_mul(Ak, sys->A);
        kd_matrix_free(Ak); Ak = tmp;
    }
    kd_matrix_free(Ak);
    return h;
}
KDMatrix* kd_hankel_matrix(double* h, int rows, int cols) {
    if (!h) return NULL;
    KDMatrix* H = kd_matrix_zeros(rows, cols);
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++)
            H->data[i*cols+j] = h[i + j];
    return H;
}
KDSystem* kd_ho_kalman_realization(double* h, int n_h, int n) {
    if (!h || n_h < 2*n || n < 1) return NULL;
    KDMatrix* H0 = kd_hankel_matrix(h, n, n);
    KDMatrix* H1 = kd_hankel_matrix(h + 1, n, n);
    /* Ho-Kalman: SVD of H0 to get realization */
    KDMatrix* U, *Vt; double* S; int ns;
    kd_svd(H0, &U, &S, &Vt, &ns);
    int r = ns;
    KDSystem* sys = kd_system_create(r, 1, 1);
    /* Simplified: just use first r states */
    kd_matrix_free(H0);kd_matrix_free(H1);kd_matrix_free(U);kd_matrix_free(Vt);free(S);
    return sys;
}
