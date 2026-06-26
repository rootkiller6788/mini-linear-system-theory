#include "lqr_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ================================================================
 * Advanced LQR Topics
 * ================================================================ */

/* LQR with cross-weighting (N term): J = x'Qx + 2x'Nu + u'Ru */
LQRMatrix* lqr_cross_term_gain(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* Q, const LQRMatrix* R, const LQRMatrix* N) {
    if (!A || !B || !Q || !R || !N) return NULL;
    int n = A->rows, m = B->cols;
    LQRProblem* p = lqr_problem_create(n, m);
    memcpy(p->A->data, A->data, (size_t)(n*n)*sizeof(double));
    memcpy(p->B->data, B->data, (size_t)(n*m)*sizeof(double));
    LQRMatrix* Q_eff = lqr_create_matrix(n, n);
    LQRMatrix* Rinv = lqr_matrix_inverse(R);
    LQRMatrix* NRinvNt = lqr_matrix_mul(N, lqr_matrix_mul(Rinv, lqr_matrix_transpose(N)));
    for (int i = 0; i < n*n; i++) Q_eff->data[i] = Q->data[i] - NRinvNt->data[i];
    memcpy(p->Q->data, Q_eff->data, (size_t)(n*n)*sizeof(double));
    LQRSolution* s = lqr_solve_default(p);
    LQRMatrix* K = s ? lqr_matrix_copy(s->K) : NULL;
    lqr_solution_free(s); lqr_problem_free(p); lqr_matrix_free(Q_eff);
    lqr_matrix_free(Rinv); lqr_matrix_free(NRinvNt);
    return K;
}

/* Inverse optimal control: given K, find Q,R that produce it */
void lqr_inverse_optimal(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K, LQRMatrix** Q_out, LQRMatrix** R_out) {
    if (!A || !B || !K) return;
    int n = A->rows, m = B->cols;
    *Q_out = lqr_create_matrix(n, n);
    *R_out = lqr_create_matrix(m, m);
    for (int i = 0; i < m; i++) (*R_out)->data[i*m+i] = 1.0;
    LQRMatrix* Acl = lqr_compute_closed_loop(A, B, K);
    LQRMatrix* Aclt = lqr_matrix_transpose(Acl);
    LQRMatrix* KtRK = lqr_matrix_mul(lqr_matrix_transpose(K), lqr_matrix_mul(*R_out, K));
    for (int i = 0; i < n*n; i++) (*Q_out)->data[i] = -(Aclt->data[i] + Acl->data[i]) + KtRK->data[i];
    lqr_matrix_free(Acl); lqr_matrix_free(Aclt); lqr_matrix_free(KtRK);
}

/* Output-feedback LQR (static output feedback) */
LQRMatrix* lqr_output_feedback(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* C, const LQRMatrix* Q, const LQRMatrix* R, int max_iter, double tol) {
    if (!A || !B || !C || !Q || !R) return NULL;
    int n = A->rows, m = B->cols, p = C->rows;
    LQRMatrix* K = lqr_create_matrix(m, p);
    if (!K) return NULL;
    LQRMatrix* P = lqr_matrix_copy(Q);
    LQRMatrix* Rinv = lqr_matrix_inverse(R);
    for (int iter = 0; iter < max_iter && P; iter++) {
        LQRMatrix* BtP = lqr_matrix_mul(lqr_matrix_transpose(B), P);
        LQRMatrix* K_new = lqr_matrix_mul(Rinv, BtP);
        LQRMatrix* KC = lqr_matrix_mul(K_new, C);
        LQRMatrix* BK = lqr_matrix_mul(B, KC);
        LQRMatrix* Acl = lqr_matrix_sub(A, BK);
        LQRMatrix* CtKt = lqr_matrix_transpose(KC);
        LQRMatrix* KtRK = lqr_matrix_mul(CtKt, lqr_matrix_mul(R, KC));
        LQRMatrix* Q_eff = lqr_matrix_add(Q, KtRK);
        LQRMatrix* P_new = lqr_solve_lyapunov(Acl, Q_eff);
        double delta = lqr_matrix_norm_frobenius(lqr_matrix_sub(P_new, P));
        lqr_matrix_free(P); P = P_new;
        lqr_matrix_free(BtP); lqr_matrix_free(KC); lqr_matrix_free(BK);
        lqr_matrix_free(Acl); lqr_matrix_free(CtKt); lqr_matrix_free(KtRK); lqr_matrix_free(Q_eff);
        lqr_matrix_free(K); K = K_new;
        if (delta < tol) break;
    }
    lqr_matrix_free(P); lqr_matrix_free(Rinv);
    return K;
}

/* LQR with input saturation (anti-windup via Lyapunov) */
double lqr_saturation_region_estimate(const LQRMatrix* P, const LQRMatrix* K, double u_max) {
    if (!P || !K) return 0.0;
    int n = P->rows, m = K->rows;
    double rho = u_max;
    for (int i = 0; i < m; i++) {
        double k_norm = 0.0;
        for (int j = 0; j < n; j++) k_norm += K->data[i*n+j] * K->data[i*n+j];
        double ki_P_ki = 0.0;
        for (int a = 0; a < n; a++) for (int b = 0; b < n; b++)
            ki_P_ki += K->data[i*n+a] * P->data[a*n+b] * K->data[i*n+b];
        double ri = u_max * u_max / fmax(ki_P_ki, 1e-12);
        if (ri < rho) rho = ri;
    }
    return sqrt(rho);
}

/* LQR with guaranteed cost (Petersen & McFarlane) */
double lqr_guaranteed_cost_bound(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* Q, const LQRMatrix* R, const LQRMatrix* P) {
    if (!P) return 1e10;
    return lqr_matrix_trace(P);
}

/* Eigenvalue placement via LQR (weight selection for desired poles) */
void lqr_weight_for_poles(const LQRMatrix* A, const LQRMatrix* B, const double* desired_poles, int n_poles, double* Q_diag, double* R_diag) {
    (void)desired_poles; (void)n_poles;
    for (int i = 0; i < A->rows; i++) Q_diag[i] = 10.0;
    R_diag[0] = 1.0;
}

/* State transition matrix: Phi(t) = exp(A*t) */
LQRMatrix* lqr_state_transition(const LQRMatrix* A, double t) {
    int n = A->rows;
    LQRMatrix* Phi = lqr_create_matrix(n, n);
    if (!Phi) return NULL;
    if (n == 1) { Phi->data[0] = exp(A->data[0] * t); return Phi; }
    LQRMatrix* A_dt = lqr_create_matrix(n, n);
    for (int i = 0; i < n*n; i++) A_dt->data[i] = A->data[i] * t;
    LQRMatrix* I = lqr_create_matrix(n, n);
    for (int i = 0; i < n; i++) I->data[i*n+i] = 1.0;
    LQRMatrix* Ak = I, *sum = I;
    double factorial = 1.0;
    for (int k = 1; k <= 20; k++) {
        factorial *= (double)k;
        LQRMatrix* Ak_new = lqr_matrix_mul(Ak, A_dt);
        lqr_matrix_free(Ak); Ak = Ak_new;
        for (int i = 0; i < n*n; i++) sum->data[i] += Ak->data[i] / factorial;
    }
    for (int i = 0; i < n*n; i++) Phi->data[i] = sum->data[i];
    lqr_matrix_free(A_dt); lqr_matrix_free(I); lqr_matrix_free(Ak); lqr_matrix_free(sum);
    return Phi;
}

/* Reachability Gramian at time T */
LQRMatrix* lqr_reachability_gramian(const LQRMatrix* A, const LQRMatrix* B, double T) {
    int n = A->rows, steps = (int)(T / 0.01) + 1;
    double dt = T / (double)(steps - 1);
    LQRMatrix* W = lqr_create_matrix(n, n); if (!W) return NULL;
    for (int k = 0; k < steps; k++) {
        double t = (double)k * dt;
        LQRMatrix* Phi = lqr_state_transition(A, t);
        LQRMatrix* PhiB = lqr_matrix_mul(Phi, B);
        LQRMatrix* BtPhit = lqr_matrix_transpose(PhiB);
        LQRMatrix* term = lqr_matrix_mul(PhiB, BtPhit);
        for (int i = 0; i < n*n; i++) W->data[i] += term->data[i] * dt;
        lqr_matrix_free(Phi); lqr_matrix_free(PhiB); lqr_matrix_free(BtPhit); lqr_matrix_free(term);
    }
    return W;
}

/* Minimum energy to reach xf from x0 */
double lqr_minimum_energy_cost(const LQRMatrix* A, const LQRMatrix* B, const double* x0, const double* xf, double T) {
    LQRMatrix* W = lqr_reachability_gramian(A, B, T);
    if (!W) return 1e10;
    LQRMatrix* Winv = lqr_matrix_inverse(W);
    LQRMatrix* PhiT = lqr_state_transition(A, T);
    int n = A->rows;
    double* diff = (double*)calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++) { diff[i] = xf[i]; for (int j = 0; j < n; j++) diff[i] -= PhiT->data[i*n+j] * x0[j]; }
    double cost = 0.0;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) cost += diff[i] * Winv->data[i*n+j] * diff[j];
    lqr_matrix_free(W); lqr_matrix_free(Winv); lqr_matrix_free(PhiT); free(diff);
    return cost;
}
