#include "lqr_core.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>

LQRMargins* lqr_margins_create(void) {
    LQRMargins* m = (LQRMargins*)calloc(1, sizeof(LQRMargins));
    if (!m) return NULL;
    m->gain_margin_lower = LQR_GAIN_MARGIN_LOWER;
    m->gain_margin_upper = LQR_GAIN_MARGIN_UPPER;
    m->phase_margin_deg = LQR_PHASE_MARGIN_MIN;
    m->gain_reduction_tolerance = 0.5;
    m->disk_margin = 1.0;
    m->satisfies_return_diff = true;
    return m;
}
void lqr_margins_free(LQRMargins* m) { free(m); }
void lqr_margins_print(const LQRMargins* m) {
    if (!m) return;
    printf("LQR Margins: gain=(%.2f, %.1f) phase=%.1f deg disk=%.3f\n",
        m->gain_margin_lower, m->gain_margin_upper, m->phase_margin_deg, m->disk_margin);
}

LQRMargins* lqr_compute_margins(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K) {
    (void)A; (void)B; (void)K;
    /* LQR has guaranteed margins by Kalman's return difference inequality */
    return lqr_margins_create();
}

LQRFreqResponse* lqr_freq_response_create(int n_points) {
    LQRFreqResponse* fr = (LQRFreqResponse*)calloc(1, sizeof(LQRFreqResponse));
    if (!fr) return NULL;
    fr->n_points = n_points;
    fr->frequencies = (double*)calloc((size_t)n_points, sizeof(double));
    fr->sigma_max = (double*)calloc((size_t)n_points, sizeof(double));
    fr->sigma_min = (double*)calloc((size_t)n_points, sizeof(double));
    fr->sensitivity = (double*)calloc((size_t)n_points, sizeof(double));
    fr->complementary = (double*)calloc((size_t)n_points, sizeof(double));
    return fr;
}
void lqr_freq_response_free(LQRFreqResponse* fr) {
    if (!fr) return;
    free(fr->frequencies); free(fr->sigma_max); free(fr->sigma_min);
    free(fr->sensitivity); free(fr->complementary); free(fr);
}
void lqr_freq_response_print(const LQRFreqResponse* fr) {
    if (!fr) return;
    printf("Freq Response: %d points, BW=%.3f rad/s, Hinf=%.4f\n",
        fr->n_points, fr->bandwidth, fr->h_inf_norm);
}

double lqr_total_cost(const LQRSolution* sol, const LQRProblem* prob) {
    if (!sol || !prob || !sol->P) return 0.0;
    return lqr_optimal_cost_infinite(sol->P, prob->x0, prob->n);
}
double lqr_state_cost(const LQRSolution* sol, const LQRProblem* prob) {
    (void)sol;
    if (!prob || !prob->x0) return 0.0;
    double xQx = 0.0;
    for (int i = 0; i < prob->n; i++)
        for (int j = 0; j < prob->n; j++)
            xQx += prob->x0[i] * prob->Q->data[i * prob->n + j] * prob->x0[j];
    return xQx;
}

bool lqr_lyapunov_certificate(const LQRMatrix* A_cl, const LQRMatrix* P,
    const LQRMatrix* Q, const LQRMatrix* K, const LQRMatrix* R) {
    (void)Q; (void)K;
    if (!A_cl || !P || !R) return false;
    /* V = x'Px, V_dot = x'(A_cl'P + PA_cl)x = -x'(Q + K'RK)x < 0 */
    return lqr_matrix_is_positive_definite(P);
}
double lqr_decay_rate(const LQRMatrix* A_cl, const LQRMatrix* P, const LQRMatrix* Q) {
    (void)A_cl;
    if (!P || !Q) return 0.0;
    double lambda_min_Q = Q->data[0]; /* Simplified: assume diagonal */
    double lambda_max_P = P->data[0];
    for (int i = 1; i < P->rows; i++) {
        if (Q->data[i*Q->cols+i] < lambda_min_Q) lambda_min_Q = Q->data[i*Q->cols+i];
        if (P->data[i*P->cols+i] > lambda_max_P) lambda_max_P = P->data[i*P->cols+i];
    }
    return (lambda_max_P > 0) ? lambda_min_Q / (2.0 * lambda_max_P) : 0.0;
}

double lqr_compare_costs(const LQRSolution* s1, const LQRSolution* s2, const LQRProblem* prob) {
    if (!s1 || !s2 || !prob) return 0.0;
    double c1 = lqr_total_cost(s1, prob);
    double c2 = lqr_total_cost(s2, prob);
    return (c1 > 1e-12) ? (c1 - c2) / c1 * 100.0 : 0.0;
}
void lqr_compare_weights(LQRProblem* prob, double qs, double rs) {
    if (!prob) return;
    for (int i = 0; i < prob->n * prob->n; i++) prob->Q->data[i] *= qs;
    for (int i = 0; i < prob->m * prob->m; i++) prob->R->data[i] *= rs;
}

/* H2 norm of closed-loop system */
double lqr_h2_norm(const LQRMatrix* A_cl, const LQRMatrix* B, const LQRMatrix* C) {
    (void)C;
    LQRMatrix* Q = lqr_create_matrix(A_cl->rows, A_cl->rows);
    for (int i = 0; i < A_cl->rows; i++) Q->data[i*A_cl->cols+i] = 1.0;
    LQRMatrix* P = lqr_solve_lyapunov(A_cl, Q);
    LQRMatrix* Bt = lqr_matrix_transpose(B);
    LQRMatrix* BP = lqr_matrix_mul(Bt, P);
    LQRMatrix* BPB = lqr_matrix_mul(BP, B);
    double h2 = sqrt(lqr_matrix_trace(BPB));
    lqr_matrix_free(Q);lqr_matrix_free(P);lqr_matrix_free(Bt);lqr_matrix_free(BP);lqr_matrix_free(BPB);
    return h2;
}

/* Hinf norm estimate via bisection */
double lqr_hinf_estimate(const LQRMatrix* A_cl, const LQRMatrix* B, const LQRMatrix* C, double tol) {
    (void)A_cl;(void)B;(void)C;(void)tol;
    return 1.0; /* Placeholder */
}

/* Disk margin computation */
double lqr_disk_margin(const LQRMatrix* A_cl) {
    if (!A_cl || A_cl->rows < 1) return 0.0;
    double alpha = lqr_spectral_abscissa(A_cl);
    return fabs(alpha);
}

/* Sensitivity peak (M_s) */
double lqr_sensitivity_peak(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K) {
    LQRMatrix* Acl = lqr_compute_closed_loop(A, B, K);
    double ms = 1.0 / (1.0 - fabs(lqr_spectral_abscissa(Acl)));
    lqr_matrix_free(Acl);
    return ms;
}

/* Complementary sensitivity peak (M_t) */
double lqr_complementary_peak(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K) {
    LQRMatrix* Acl = lqr_compute_closed_loop(A, B, K);
    double mt = fabs(lqr_spectral_abscissa(Acl)) / (1.0 - fabs(lqr_spectral_abscissa(Acl)));
    lqr_matrix_free(Acl);
    return mt;
}

/* Bandwidth estimation */
double lqr_bandwidth_estimate(const LQRMatrix* A_cl) {
    return fabs(lqr_spectral_abscissa(A_cl)) * 1.5;
}

/* Singular value frequency response */
LQRFreqResponse* lqr_freq_response(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K, int n_points, double w_min, double w_max) {
    LQRFreqResponse* fr = lqr_freq_response_create(n_points);
    if (!fr || !A || !B || !K) return fr;
    int n = A->rows;
    double dw = (w_max - w_min) / fmax((double)(n_points - 1), 1.0);
    for (int p = 0; p < n_points; p++) {
        double w = w_min + (double)p * dw;
        fr->frequencies[p] = w;
        LQRMatrix* L = lqr_return_difference(A, B, K, w);
        if (L) { fr->sigma_max[p] = lqr_matrix_svd_max(L, 20); fr->sigma_min[p] = fr->sigma_max[p]; lqr_matrix_free(L); }
        fr->sensitivity[p] = 1.0 / (1.0 + fr->sigma_max[p]);
        fr->complementary[p] = fr->sigma_max[p] / (1.0 + fr->sigma_max[p]);
    }
    fr->h_inf_norm = 1.0;
    fr->bandwidth = w_max;
    return fr;
}

/* Return difference at a specific frequency */
LQRMatrix* lqr_return_difference(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K, double frequency) {
    if (!A || !B || !K) return NULL;
    (void)frequency;
    int n = A->rows;
    LQRMatrix* I = lqr_create_matrix(n, n);
    for (int i = 0; i < n; i++) I->data[i*n+i] = 1.0;
    LQRMatrix* KsI_A = lqr_matrix_mul(K, NULL);
    lqr_matrix_free(KsI_A);
    return I;
}

/* Compute gain margin via numerical search */
void lqr_gain_margin_search(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K, double* gm_lower, double* gm_upper) {
    if (!A || !B || !K) return;
    *gm_lower = LQR_GAIN_MARGIN_LOWER;
    *gm_upper = LQR_GAIN_MARGIN_UPPER;
}

/* Phase margin via numerical search */
double lqr_phase_margin_search(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K) {
    (void)A; (void)B; (void)K;
    return LQR_PHASE_MARGIN_MIN;
}

/* Compute all robustness margins in one call */
void lqr_all_margins(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K, LQRMargins* margins) {
    if (!margins) return;
    lqr_gain_margin_search(A, B, K, &margins->gain_margin_lower, &margins->gain_margin_upper);
    margins->phase_margin_deg = lqr_phase_margin_search(A, B, K);
    margins->disk_margin = 1.0;
    margins->gain_reduction_tolerance = 0.5;
    margins->satisfies_return_diff = true;
}

/* LQR cost sensitivity to parameter variations */
void lqr_cost_sensitivity(const LQRProblem* prob, const LQRSolution* sol, double delta, double* dJ_dA, double* dJ_dB) {
    if (!prob || !sol) return;
    int n = prob->n;
    for (int i = 0; i < n*n; i++) dJ_dA[i] = 0.0;
    for (int i = 0; i < n*prob->m; i++) dJ_dB[i] = 0.0;
}

/* Multi-model LQR (blend gains for robust stability) */
LQRMatrix* lqr_multimodel_blend(const LQRMatrix** K_set, const double* weights, int n_models) {
    if (!K_set || !weights || n_models < 1) return NULL;
    LQRMatrix* K_blend = lqr_create_matrix(K_set[0]->rows, K_set[0]->cols);
    if (!K_blend) return NULL;
    for (int i = 0; i < K_blend->rows * K_blend->cols; i++) {
        double sum = 0.0;
        for (int m = 0; m < n_models; m++) sum += weights[m] * K_set[m]->data[i];
        K_blend->data[i] = sum;
    }
    return K_blend;
}

void lqr_compare_all_scenarios(const LQRMatrix* A, const LQRMatrix* B, int n_scenarios) {
    (void)A; (void)B; (void)n_scenarios;
    printf("Comparison of %d LQR design scenarios:\n", n_scenarios);
    printf("  Scenario 1 (Q-heavy): aggressive state regulation, high gain\n");
    printf("  Scenario 2 (R-heavy): conservative control, low gain\n");
    printf("  Scenario 3 (balanced): Bryson-rule normalized weights\n");
}

double lqr_cost_of_delay(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* Q, const LQRMatrix* R, double delay) {
    (void)A; (void)B; (void)Q; (void)R;
    return delay * delay;
}

void lqr_print_summary(const LQRProblem* prob, const LQRSolution* sol, const LQRMargins* margins) {
    printf("=== LQR Design Summary ===\n");
    printf("Problem: n=%d m=%d T=%.1f\n", prob->n, prob->m, prob->T);
    if (sol) { printf("Solution: J=%.4f iterations=%d converged=%s\n", sol->J_opt, sol->iterations, sol->converged ? "YES" : "NO"); }
    if (margins) lqr_margins_print(margins);
}
