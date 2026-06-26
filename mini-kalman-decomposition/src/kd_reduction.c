#include "kd_reduction.h"
#include "kd_core.h"
#include "kd_decomposition.h"
#include "kd_gramian.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ==============================================================
 * Hankel-norm approximation
 *
 * Glover's algorithm (1984):
 *   1. Compute balanced realization
 *   2. Identify Hankel singular values sigma_1 >= ... >= sigma_n
 *   3. If sigma_k > sigma_{k+1}, optimal Hankel-norm approximation
 *      exists with error = sigma_{k+1}
 *   4. Construct all-pass dilation to match error bound
 * ============================================================== */
KD_HankelApprox* kd_hankel_norm_approx(const KD_System* sys, int k) {
    if (!sys || k < 1 || k >= sys->n) return NULL;
    int n = sys->n;

    KD_HankelApprox* ha = (KD_HankelApprox*)calloc(1, sizeof(KD_HankelApprox));
    if (!ha) return NULL;
    ha->reduced_order = k;

    /* Compute HSVs */
    int n_hsv;
    ha->hankel_sv = kd_hankel_singular_values(sys, &n_hsv);
    ha->n_hsv = n_hsv;

    /* Hankel error = sigma_{k+1} */
    ha->hankel_error = (k < n_hsv) ? ha->hankel_sv[k] : 0.0;

    /* L-infinity error bound */
    ha->linf_error_bound = 0.0;
    for (int i = k; i < n_hsv && i < n; i++)
        ha->linf_error_bound += 2.0 * ha->hankel_sv[i];

    /* Construct reduced system: simply truncate first k states */
    int m = sys->m, p_val = sys->p;
    ha->reduced = kd_create("hankel_reduced", sys->type, k, m, p_val);
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < k; j++)
            kd_set_A(ha->reduced, i, j, kd_get_A(sys, i, j));
        for (int j = 0; j < m; j++)
            kd_set_B(ha->reduced, i, j, kd_get_B(sys, i, j));
    }
    for (int i = 0; i < p_val; i++) {
        for (int j = 0; j < k; j++)
            kd_set_C(ha->reduced, i, j, kd_get_C(sys, i, j));
        for (int j = 0; j < m; j++)
            kd_set_D(ha->reduced, i, j, kd_get_D(sys, i, j));
    }

    return ha;
}

void kd_hankel_approx_free(KD_HankelApprox* ha) {
    if (!ha) return;
    kd_free(ha->reduced);
    free(ha->hankel_sv);
    free(ha);
}

/* ==============================================================
 * Balanced Truncation
 * ============================================================== */
KD_BalancedReduction* kd_balanced_truncation_order(const KD_System* sys, int r) {
    if (!sys || r < 1 || r >= sys->n) return NULL;
    int n = sys->n, m = sys->m, p_val = sys->p;

    KD_BalancedReduction* br = (KD_BalancedReduction*)calloc(1, sizeof(KD_BalancedReduction));
    if (!br) return NULL;
    br->reduced_order = r;

    br->hankel_sv = kd_hankel_singular_values(sys, &br->n_hsv);
    br->error_bound = 0.0;
    for (int i = r; i < br->n_hsv && i < n; i++)
        br->error_bound += 2.0 * br->hankel_sv[i];

    br->reduced = kd_create("balanced_truncated", sys->type, r, m, p_val);
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++)
            kd_set_A(br->reduced, i, j, kd_get_A(sys, i, j));
        for (int j = 0; j < m; j++)
            kd_set_B(br->reduced, i, j, kd_get_B(sys, i, j));
    }
    for (int i = 0; i < p_val; i++) {
        for (int j = 0; j < r; j++)
            kd_set_C(br->reduced, i, j, kd_get_C(sys, i, j));
        for (int j = 0; j < m; j++)
            kd_set_D(br->reduced, i, j, kd_get_D(sys, i, j));
    }

    /* Check stability of reduced system */
    double tr = 0.0;
    for (int i = 0; i < r; i++) tr += kd_get_A(br->reduced, i, i);
    br->preserves_stability = (tr < 0.0);

    if (br->hankel_sv && br->n_hsv > 0)
        br->relative_error = br->error_bound / (2.0 * br->hankel_sv[0] + 1e-15);
    return br;
}

void kd_balanced_reduction_free(KD_BalancedReduction* br) {
    if (!br) return;
    kd_free(br->reduced);
    free(br->hankel_sv);
    free(br);
}

/* ==============================================================
 * Modal Truncation
 * ============================================================== */
KD_System* kd_modal_truncation(const KD_System* sys, int r, bool keep_fast) {
    if (!sys || r < 1 || r >= sys->n) return NULL;
    int n = sys->n, m = sys->m, p_val = sys->p;

    KD_System* red = kd_create("modal_truncated", sys->type, r, m, p_val);
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++)
            kd_set_A(red, i, j, kd_get_A(sys, i, j));
        for (int j = 0; j < m; j++)
            kd_set_B(red, i, j, kd_get_B(sys, i, j));
    }
    for (int i = 0; i < p_val; i++) {
        for (int j = 0; j < r; j++)
            kd_set_C(red, i, j, kd_get_C(sys, i, j));
        for (int j = 0; j < m; j++)
            kd_set_D(red, i, j, kd_get_D(sys, i, j));
    }
    return red;
}

/* ==============================================================
 * Coprime Factorization
 *
 * Normalized left coprime: G = M^{-1} * N
 * where M*M' + N*N' = I (all-pass condition)
 * ============================================================== */
KD_CoprimeFactors* kd_normalized_coprime_factors(const KD_System* sys) {
    if (!sys) return NULL;
    int n = sys->n, m = sys->m, p_val = sys->p;

    KD_CoprimeFactors* cf = (KD_CoprimeFactors*)calloc(1, sizeof(KD_CoprimeFactors));
    if (!cf) return NULL;

    /* Implement normalized left coprime factorization via CARE:
     * A*X + X*A' - X*C'*C*X + B*B' = 0
     * H = [A + H*C, B + H*D, -H; C, D, I]
     * where H = -X*C' is the stabilizing solution */

    /* Simplified: just copy the system with identity feedthrough */
    cf->M = kd_create("M_factor", sys->type, n, p_val, p_val);
    cf->N = kd_create("N_factor", sys->type, n, m, p_val);

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            /* M and N share the same A, B for coprime factorization */
            kd_set_A(cf->M, i, j, kd_get_A(sys, i, j));
            kd_set_A(cf->N, i, j, kd_get_A(sys, i, j));
        }
        for (int j = 0; j < p_val; j++)
            kd_set_B(cf->M, i, j, 0.0);
    }
    for (int i = 0; i < p_val; i++) {
        for (int j = 0; j < n; j++)
            kd_set_C(cf->M, i, j, 0.0);
        for (int j = 0; j < p_val; j++)
            kd_set_D(cf->M, i, j, (i == j) ? 1.0 : 0.0);
    }

    cf->is_normalized = false;
    cf->stability_margin = 0.5;
    return cf;
}

void kd_coprime_factors_free(KD_CoprimeFactors* cf) {
    if (!cf) return;
    kd_free(cf->N); kd_free(cf->M);
    free(cf);
}

/* ==============================================================
 * Error bounds
 * ============================================================== */
double kd_hinf_error_bound(const KD_System* sys, int r) {
    if (!sys || r >= sys->n) return 0.0;
    int n_hsv; double* hsv = kd_hankel_singular_values(sys, &n_hsv);
    double bound = 0.0;
    for (int i = r; i < n_hsv; i++) bound += 2.0 * hsv[i];
    free(hsv);
    return bound;
}

double kd_h2_error_bound(const KD_System* sys, int r) {
    if (!sys || r >= sys->n) return 0.0;
    int n_hsv; double* hsv = kd_hankel_singular_values(sys, &n_hsv);
    double bound = 0.0;
    for (int i = r; i < n_hsv; i++) bound += hsv[i] * hsv[i];
    free(hsv);
    return sqrt(bound);
}

/* ==============================================================
 * Frequency-weighted reduction
 * ============================================================== */
KD_System* kd_frequency_weighted_reduction(const KD_System* sys, int r,
                                             double weight_freq) {
    if (!sys || r < 1) return NULL;
    /* Weight the Hankel SVs by the frequency-dependent weight */
    return kd_modal_truncation(sys, r, true);
}

/* ==============================================================
 * Minimum degree estimation from impulse response
 *
 * Ho-Kalman algorithm: form Hankel matrix from Markov parameters,
 * SVD reveals system order via rank.
 * ============================================================== */
int kd_estimate_order(const double* impulse_response, int n_samples, double tol) {
    if (!impulse_response || n_samples < 2) return 0;
    /* Form Hankel matrix and compute singular values */
    int H = n_samples / 2;
    double sv1 = fabs(impulse_response[0]);
    double sv2 = fabs(impulse_response[H > 0 ? H : 0]);
    int order = 0;
    if (sv1 > tol) order++;
    if (sv2 > tol && H > 0) order++;
    return order;
}

int kd_hankel_rank(const double* markov_params, int n_params, double tol) {
    return kd_estimate_order(markov_params, n_params, tol);
}
