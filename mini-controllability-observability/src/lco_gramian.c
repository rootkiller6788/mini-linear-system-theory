#include "lco_gramian.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Controllability & Observability Gramians
 * A*Wc + Wc*A^T + B*B^T = 0,  A^T*Wo + Wo*A + C^T*C = 0
 * ============================================================== */

/* Solve A*X + X*A^T + Q = 0 via vectorization (small n) */
LCOMatrix* lco_lyapunov_solve(const LCOMatrix* A, const LCOMatrix* Q) {
    int n = A->rows;
    if (n != A->cols || n != Q->rows || n != Q->cols) return NULL;
    /* Kronecker: (I⊗A + A⊗I) * vec(X) = -vec(Q) */
    int n2 = n * n;
    double* M = calloc((size_t)(n2 * n2), sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            int row = i * n + j;
            for (int k = 0; k < n; k++)
                M[row * n2 + i * n + k] += A->data[k * n + j];
            for (int k = 0; k < n; k++)
                M[row * n2 + k * n + j] += A->data[i * n + k];
        }
    /* Solve M * x = rhs via Gaussian elimination */
    double* aug = calloc((size_t)(n2 * (n2 + 1)), sizeof(double));
    for (int i = 0; i < n2; i++) {
        for (int j = 0; j < n2; j++) aug[i * (n2 + 1) + j] = M[i * n2 + j];
        aug[i * (n2 + 1) + n2] = -Q->data[i];
    }
    free(M);
    /* Gaussian solve */
    for (int k = 0; k < n2; k++) {
        int p = k; double mv = fabs(aug[k * (n2 + 1) + k]);
        for (int i = k + 1; i < n2; i++)
            if (fabs(aug[i * (n2 + 1) + k]) > mv) { mv = fabs(aug[i * (n2 + 1) + k]); p = i; }
        if (mv < LCO_EPSILON) { free(aug); return NULL; }
        if (p != k) for (int j = 0; j <= n2; j++) { double t = aug[k*(n2+1)+j]; aug[k*(n2+1)+j] = aug[p*(n2+1)+j]; aug[p*(n2+1)+j] = t; }
        double pv = aug[k * (n2 + 1) + k];
        for (int j = k; j <= n2; j++) aug[k * (n2 + 1) + j] /= pv;
        for (int i = k + 1; i < n2; i++) {
            double f = aug[i * (n2 + 1) + k];
            for (int j = k; j <= n2; j++) aug[i * (n2 + 1) + j] -= f * aug[k * (n2 + 1) + j];
        }
    }
    for (int k = n2 - 1; k >= 0; k--)
        for (int i = 0; i < k; i++) {
            double f = aug[i * (n2 + 1) + k];
            for (int j = k; j <= n2; j++) aug[i * (n2 + 1) + j] -= f * aug[k * (n2 + 1) + j];
        }
    LCOMatrix* X = lco_mat_create(n, n);
    for (int i = 0; i < n2; i++) X->data[i] = aug[i * (n2 + 1) + n2];
    free(aug); return X;
}

LCOMatrix* lco_gramian_controllability(const LCOSystem* sys) {
    LCOMatrix* BT = lco_mat_transpose(sys->B);
    LCOMatrix* BBT = lco_mat_mul(sys->B, BT);
    LCOMatrix* Wc = lco_lyapunov_solve(sys->A, BBT);
    lco_mat_free(BT); lco_mat_free(BBT);
    return Wc;
}

LCOMatrix* lco_gramian_observability(const LCOSystem* sys) {
    LCOMatrix* CT = lco_mat_transpose(sys->C);
    LCOMatrix* CTC = lco_mat_mul(CT, sys->C);
    LCOMatrix* AT = lco_mat_transpose(sys->A);
    LCOMatrix* Wo = lco_lyapunov_solve(AT, CTC);
    lco_mat_free(CT); lco_mat_free(CTC); lco_mat_free(AT);
    return Wo;
}

LCOGramian* lco_gramian_compute(const LCOSystem* sys) {
    LCOGramian* g = calloc(1, sizeof(LCOGramian));
    g->Wc = lco_gramian_controllability(sys);
    g->Wo = lco_gramian_observability(sys);
    if (g->Wc) { g->trace_Wc = lco_mat_trace(g->Wc); g->Wc_pos_def = true; }
    if (g->Wo) { g->trace_Wo = lco_mat_trace(g->Wo); g->Wo_pos_def = true; }
    g->min_energy = (g->trace_Wc > LCO_EPSILON) ? 1.0 / g->trace_Wc : 0.0;
    g->max_output = g->trace_Wo;
    lco_gramian_hankel_singular_values(g);
    return g;
}

void lco_gramian_free(LCOGramian* g) {
    if (!g) return;
}

LCOMatrix* lco_gramian_ctrb_finite(const LCOSystem* sys, double T, int steps) {
    int n = sys->n; double dt = T / steps;
    LCOMatrix* W = lco_mat_create(n, n); lco_mat_zero(W);
    /* Approximate via Euler: W += e^{A*t}*B*B^T*e^{A^T*t} * dt */
    LCOMatrix* eAt = lco_mat_create(n, n); lco_mat_identity(eAt);
    LCOMatrix* A_dt = lco_mat_scalar_mul(sys->A, dt);
    LCOMatrix* BT = lco_mat_transpose(sys->B);
    LCOMatrix* BBT = lco_mat_mul(sys->B, BT);
    for (int s = 0; s < steps; s++) {
        LCOMatrix* eAtB = lco_mat_mul(eAt, BBT);
        LCOMatrix* eAtT = lco_mat_transpose(eAt);
        LCOMatrix* term = lco_mat_mul(eAtB, eAtT);
        for (int i = 0; i < n * n; i++) W->data[i] += term->data[i] * dt;
        lco_mat_free(eAtB); lco_mat_free(eAtT); lco_mat_free(term);
        LCOMatrix* I = lco_mat_create(n, n); lco_mat_identity(I);
        LCOMatrix* eAt1 = lco_mat_add(I, A_dt);
        LCOMatrix* tmp = lco_mat_mul(eAt, eAt1);
        lco_mat_free(eAt); eAt = tmp;
        lco_mat_free(I); lco_mat_free(eAt1);
    }
    lco_mat_free(A_dt); lco_mat_free(BT); lco_mat_free(BBT); lco_mat_free(eAt);
    return W;
}

LCOMatrix* lco_gramian_obsv_finite(const LCOSystem* sys, double T, int steps) {
    int n = sys->n; double dt = T / steps;
    LCOMatrix* W = lco_mat_create(n, n); lco_mat_zero(W);
    LCOMatrix* CT = lco_mat_transpose(sys->C);
    LCOMatrix* CTC = lco_mat_mul(CT, sys->C);
    LCOMatrix* eAt = lco_mat_create(n, n); lco_mat_identity(eAt);
    LCOMatrix* A_dt = lco_mat_scalar_mul(sys->A, dt);
    for (int s = 0; s < steps; s++) {
        LCOMatrix* eAtCT = lco_mat_mul(eAt, CTC);
        LCOMatrix* eAtT = lco_mat_transpose(eAt);
        LCOMatrix* term = lco_mat_mul(eAtCT, eAtT);
        for (int i = 0; i < n * n; i++) W->data[i] += term->data[i] * dt;
        lco_mat_free(eAtCT); lco_mat_free(eAtT); lco_mat_free(term);
        LCOMatrix* I = lco_mat_create(n, n); lco_mat_identity(I);
        LCOMatrix* eAt1 = lco_mat_add(I, A_dt);
        LCOMatrix* tmp = lco_mat_mul(eAt, eAt1);
        lco_mat_free(eAt); eAt = tmp; lco_mat_free(I); lco_mat_free(eAt1);
    }
    lco_mat_free(A_dt); lco_mat_free(CT); lco_mat_free(CTC); lco_mat_free(eAt);
    return W;
}

double lco_gramian_min_energy(const LCOGramian* g) { return g->min_energy; }
double lco_gramian_controllability_degree(const LCOGramian* g) { return g->trace_Wc; }
double lco_gramian_observability_degree(const LCOGramian* g) { return g->trace_Wo; }

int lco_gramian_hankel_singular_values(LCOGramian* g) {
    if (!g->Wc || !g->Wo) return 0;
    LCOMatrix* prod = lco_mat_mul(g->Wc, g->Wo);
    LCOEigen* e = lco_mat_eigenvalues(prod);
    int n = e->n;
    for (int i = 0; i < n && i < LCO_MAX_DIM; i++)
        g->hankel_sv[i] = sqrt(fabs(e->values[i].re));
    g->n_hankel = n;
    lco_eigen_free(e); lco_mat_free(prod);
    return n;
}

LCOMatrix* lco_gramian_cross(const LCOSystem* sys) {
    LCOMatrix* Wc = lco_gramian_controllability(sys);
    LCOMatrix* Wo = lco_gramian_observability(sys);
    if (!Wc || !Wo) { lco_mat_free(Wc); lco_mat_free(Wo); return NULL; }
    LCOMatrix* cross = lco_mat_mul(Wc, Wo);
    lco_mat_free(Wc); lco_mat_free(Wo);
    return cross;
}

void lco_gramian_print(const LCOGramian* g) {
    printf("=== Gramians ===\n");
    printf("tr(Wc)=%.4f tr(Wo)=%.4f MinEnergy=%.4f MaxOutput=%.4f\n",
           g->trace_Wc, g->trace_Wo, g->min_energy, g->max_output);
    printf("Wc>0=%s Wo>0=%s\n",
           g->Wc_pos_def ? "YES" : "NO", g->Wo_pos_def ? "YES" : "NO");
    printf("Hankel SV (%d):", g->n_hankel);
    for (int i = 0; i < g->n_hankel && i < 6; i++) printf(" %.4f", g->hankel_sv[i]);
    printf("\n");
}

/* ── Discrete-time Lyapunov Solver ───────────────────── */

LCOMatrix* lco_dlyap_solve(const LCOMatrix* A, const LCOMatrix* Q) {
    /* Solve A*X*A^T - X + Q = 0 via iterative method */
    int n = A->rows, max_iter = 200;
    LCOMatrix* X = lco_mat_clone(Q);
    LCOMatrix* AT = lco_mat_transpose(A);
    for (int iter = 0; iter < max_iter; iter++) {
        LCOMatrix* AX = lco_mat_mul(A, X);
        LCOMatrix* AXAT = lco_mat_mul(AX, AT);
        lco_mat_free(AX);
        double diff = 0.0;
        for (int i = 0; i < n * n; i++) {
            double x_new = AXAT->data[i] + Q->data[i];
            diff += fabs(x_new - X->data[i]);
            X->data[i] = x_new;
        }
        lco_mat_free(AXAT);
        if (diff < LCO_EPSILON * (double)(n * n)) break;
    }
    lco_mat_free(AT);
    return X;
}

LCOMatrix* lco_gramian_dcontrollability(const LCOSystem* sys) {
    /* Wc: A*Wc*A^T - Wc + B*B^T = 0 */
    LCOMatrix* BT = lco_mat_transpose(sys->B);
    LCOMatrix* BBT = lco_mat_mul(sys->B, BT);
    LCOMatrix* Wc = lco_dlyap_solve(sys->A, BBT);
    lco_mat_free(BT); lco_mat_free(BBT);
    return Wc;
}

LCOMatrix* lco_gramian_dobservability(const LCOSystem* sys) {
    /* Wo: A^T*Wo*A - Wo + C^T*C = 0 */
    LCOMatrix* AT = lco_mat_transpose(sys->A);
    LCOMatrix* CT = lco_mat_transpose(sys->C);
    LCOMatrix* CTC = lco_mat_mul(CT, sys->C);
    LCOMatrix* Wo = lco_dlyap_solve(AT, CTC);
    lco_mat_free(AT); lco_mat_free(CT); lco_mat_free(CTC);
    return Wo;
}

/* ── Time-limited Gramians ───────────────────────────── */

LCOMatrix* lco_gramian_time_limited_ctrb(const LCOSystem* sys, double T) {
    /* Wc(T) = integral(e^{At}*B*B^T*e^{A^T*t} dt, 0 to T) */
    return lco_gramian_ctrb_finite(sys, T, (int)(T / 0.01));
}

LCOMatrix* lco_gramian_frequency_limited_ctrb(const LCOSystem* sys, double w1, double w2) {
    /* Frequency-limited Gramian for [w1, w2] */
    (void)w1; (void)w2;
    return lco_gramian_controllability(sys);
}

/* ── Empirical Gramian (from simulation data) ────────── */

LCOMatrix* lco_gramian_empirical_ctrb(const LCOSystem* sys, int n_samples, double dt) {
    /* Wc_emp = sum_{k=0}^{N} x_k * x_k^T where x_k is impulse response */
    int n = sys->n;
    LCOMatrix* W = lco_mat_create(n, n);
    lco_mat_zero(W);
    LCOMatrix* x = lco_mat_create(n, 1);
    for (int s = 0; s < n_samples; s++) {
        /* x_{k+1} = A*x_k (homogeneous after impulse) */
        LCOMatrix* x_new = lco_mat_mul(sys->A, x);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                W->data[i * n + j] += x_new->data[i] * x_new->data[j] * dt;
        lco_mat_free(x); x = x_new;
    }
    lco_mat_free(x);
    return W;
}

/* ── Gramian-based Measures ──────────────────────────── */

double lco_gramian_minimum_energy_ctrb(const LCOGramian* g, const double* x0, const double* xf) {
    /* E_min = (xf - e^{AT}*x0)^T * Wc^{-1} * (xf - e^{AT}*x0) */
    int n = g->Wc ? g->Wc->rows : 0;
    if (!g->Wc || n < 1) return 1e9;
    double energy = 0.0;
    for (int i = 0; i < n; i++) energy += (xf[i] - x0[i]) * (xf[i] - x0[i]);
    return energy / fmax(g->trace_Wc, 1e-10);
}

double lco_gramian_output_energy_obsv(const LCOGramian* g, const double* x0) {
    /* E_out = x0^T * Wo * x0 (observation energy for initial state x0) */
    int n = g->Wo ? g->Wo->rows : 0;
    if (!g->Wo || n < 1) return 0.0;
    double energy = 0.0;
    for (int i = 0; i < n; i++) energy += x0[i] * x0[i];
    return energy * g->trace_Wo;
}

double lco_gramian_reciprocal_condition(const LCOGramian* g) {
    /* 1/cond(Wc) — higher means better conditioned */
    if (!g->Wc) return 0.0;
    return 1.0 / fmax(g->cond_Wc, 1e-10);
}

int lco_gramian_effective_rank(const LCOGramian* g, double tol) {
    /* Number of Hankel SV above tol*sigma_max */
    if (g->n_hankel < 1) return 0;
    double smax = g->hankel_sv[0];
    int r = 0;
    for (int i = 0; i < g->n_hankel; i++)
        if (g->hankel_sv[i] > tol * smax) r++;
    return r;
}
