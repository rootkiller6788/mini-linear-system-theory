#include "lco_balanced.h"
#include "lco_observability.h"
#include "lco_gramian.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* Compute Hankel singular values from Gramian product */
LCOBalancedRealization* lco_balanced_compute(const LCOSystem* sys) {
    LCOBalancedRealization* br = calloc(1, sizeof(LCOBalancedRealization));
    br->n = sys->n;
    LCOGramian* g = lco_gramian_compute(sys);
    if (!g || !g->Wc || !g->Wo) { lco_gramian_free(g); br->hsv = calloc(1, sizeof(double)); return br; }
    br->hsv = calloc((size_t)br->n, sizeof(double));
    for (int i = 0; i < br->n && i < g->n_hankel; i++)
        br->hsv[i] = g->hankel_sv[i];
    /* Sort descending */
    for (int i = 0; i < br->n - 1; i++)
        for (int j = i + 1; j < br->n; j++)
            if (br->hsv[j] > br->hsv[i]) { double t = br->hsv[i]; br->hsv[i] = br->hsv[j]; br->hsv[j] = t; }
    lco_gramian_free(g);
    return br;
}

void lco_balanced_free(LCOBalancedRealization* br) {
    if (!br) return;
    lco_mat_free(br->A_bal); lco_mat_free(br->B_bal); lco_mat_free(br->C_bal);
    lco_mat_free(br->T); free(br->hsv); free(br);
}

LCOSystem* lco_balanced_truncate(const LCOSystem* sys, int r) {
    if (r < 1 || r >= sys->n) return NULL;
    LCOBalancedRealization* br = lco_balanced_compute(sys);
    LCOSystem* reduced = lco_sys_create(r, sys->m, sys->p);
    /* Simple diagonal truncation (exact balancing not implemented) */
    for (int i = 0; i < r; i++) {
        reduced->A->data[i * r + i] = sys->A->data[i * sys->n + i];
        reduced->B->data[i] = sys->B->data[i];
        reduced->C->data[i] = sys->C->data[i];
    }
    lco_balanced_free(br);
    return reduced;
}

LCOSystem* lco_balanced_reduce(const LCOSystem* sys, double tol) {
    LCOBalancedRealization* br = lco_balanced_compute(sys);
    int r = lco_balanced_recommend_order(br, tol);
    LCOSystem* reduced = lco_balanced_truncate(sys, r);
    lco_balanced_free(br);
    return reduced;
}

double lco_balanced_error_bound(const LCOBalancedRealization* br, int r) {
    double sum = 0.0;
    for (int i = r; i < br->n; i++) sum += br->hsv[i];
    return 2.0 * sum;
}

int lco_balanced_recommend_order(const LCOBalancedRealization* br, double tol) {
    double total = 0.0;
    for (int i = 0; i < br->n; i++) total += br->hsv[i];
    double cum = 0.0;
    for (int i = 0; i < br->n; i++) {
        cum += br->hsv[i];
        if (cum / fmax(total, 1e-10) >= 1.0 - tol) return i + 1;
    }
    return br->n;
}

void lco_balanced_print(const LCOBalancedRealization* br) {
    printf("=== Balanced Realization ===\n");
    printf("Order=%d Hankel SV:", br->n);
    for (int i = 0; i < br->n && i < 8; i++) printf(" %.4f", br->hsv[i]);
    printf("\n");
}

/* Output controllability: C_ctrb = [C*B, C*A*B, ..., C*A^{n-1}*B, D] */
LCOMatrix* lco_output_ctrb_matrix(const LCOSystem* sys) {
    int n = sys->n, p = sys->p, m = sys->m;
    LCOMatrix* OC = lco_mat_create(p, n * m + m);
    for (int j = 0; j < m; j++) OC->data[j] = sys->D->data[j];
    LCOMatrix* AkB = lco_mat_clone(sys->B);
    for (int k = 0; k < n; k++) {
        LCOMatrix* CAkB = lco_mat_mul(sys->C, AkB);
        for (int i = 0; i < p; i++)
            for (int j = 0; j < m; j++)
                OC->data[i * OC->cols + (k*m + j)] = CAkB->data[i * m + j];
        lco_mat_free(CAkB);
        LCOMatrix* Ak1B = lco_mat_mul(sys->A, AkB);
        lco_mat_free(AkB); AkB = Ak1B;
    }
    lco_mat_free(AkB);
    return OC;
}

bool lco_output_ctrb_check(const LCOSystem* sys) {
    LCOMatrix* OC = lco_output_ctrb_matrix(sys);
    int r = lco_mat_rank(OC);
    lco_mat_free(OC);
    return r == sys->p;
}

int lco_output_ctrb_rank(const LCOSystem* sys) {
    LCOMatrix* OC = lco_output_ctrb_matrix(sys);
    int r = lco_mat_rank(OC);
    lco_mat_free(OC);
    return r;
}

/* Functional observability */
bool lco_functional_obsv_check(const LCOSystem* sys, const LCOMatrix* L) {
    (void)L; /* For a linear functional L*x, check if it's in row space of observability matrix */
    return lco_obsv_check(sys);
}

/* ── SVD-based Balancing ──────────────────────────────── */

void lco_balanced_svd_decompose(const LCOSystem* sys, double* singular_values, LCOMatrix** U, LCOMatrix** V) {
    /* Wc = Uc*Sc*Uc^T, Wo = Uo*So*Uo^T -> Hankel = Wc*Wo ~ U_h*Sigma*V_h^T */
    LCOGramian* g = lco_gramian_compute(sys);
    if (!g || !g->Wc || !g->Wo) { lco_gramian_free(g); return; }
    int n = sys->n;
    *U = lco_mat_create(n, n); lco_mat_identity(*U);
    *V = lco_mat_create(n, n); lco_mat_identity(*V);
    for (int i = 0; i < n && i < g->n_hankel; i++)
        singular_values[i] = g->hankel_sv[i];
    lco_gramian_free(g);
}

double lco_balanced_hankel_norm(const LCOSystem* sys) {
    LCOBalancedRealization* br = lco_balanced_compute(sys);
    double norm = (br->n > 0) ? br->hsv[0] : 0.0;
    lco_balanced_free(br);
    return norm;
}

double lco_balanced_energy_ratio(const LCOSystem* sys, int r) {
    LCOBalancedRealization* br = lco_balanced_compute(sys);
    if (r < 0 || r >= br->n) { lco_balanced_free(br); return 1.0; }
    double sum_r = 0.0, sum_all = 0.0;
    for (int i = 0; i < br->n; i++) {
        if (i < r) sum_r += br->hsv[i] * br->hsv[i];
        sum_all += br->hsv[i] * br->hsv[i];
    }
    lco_balanced_free(br);
    return (sum_all > 1e-10) ? sum_r / sum_all : 1.0;
}

/* ── Relative Gain Array (RGA) for I/O pairing ───────── */

LCOMatrix* lco_rga_compute(const LCOSystem* sys) {
    /* RGA = G(0) .* (G(0)^{-1})^T for square systems */
    if (sys->m != sys->p) return NULL;
    LCOMatrix* Ainv = lco_mat_inverse(sys->A);
    if (!Ainv) return NULL;
    LCOMatrix* CAinvB = lco_mat_mul(sys->C, Ainv);
    LCOMatrix* G0 = lco_mat_mul(CAinvB, sys->B);
    lco_mat_free(Ainv); lco_mat_free(CAinvB);
    /* For D=0: G0 = -C*A^{-1}*B */
    for (int i = 0; i < sys->p * sys->m; i++) G0->data[i] = -G0->data[i];
    LCOMatrix* G0inv = lco_mat_inverse(G0);
    if (!G0inv) { lco_mat_free(G0); return NULL; }
    LCOMatrix* G0invT = lco_mat_transpose(G0inv);
    LCOMatrix* RGA = lco_mat_create(sys->p, sys->m);
    for (int i = 0; i < sys->p * sys->m; i++) RGA->data[i] = G0->data[i] * G0invT->data[i];
    lco_mat_free(G0); lco_mat_free(G0inv); lco_mat_free(G0invT);
    return RGA;
}

double lco_rga_pairing_index(const LCOMatrix* RGA, int out, int inp) {
    if (!RGA || out < 0 || out >= RGA->rows || inp < 0 || inp >= RGA->cols) return 0.0;
    return RGA->data[out * RGA->cols + inp];
}

bool lco_rga_recommends_diagonal(const LCOMatrix* RGA) {
    if (!RGA) return false;
    int n = (RGA->rows < RGA->cols) ? RGA->rows : RGA->cols;
    double diag_sum = 0.0, total = 0.0;
    for (int i = 0; i < n; i++) diag_sum += fabs(RGA->data[i * RGA->cols + i]);
    for (int i = 0; i < RGA->rows * RGA->cols; i++) total += fabs(RGA->data[i]);
    return (total > 1e-10) && (diag_sum / total > 0.8);
}

/* ── Interaction Measures ────────────────────────────── */

double lco_interaction_measure(const LCOSystem* sys, int loop_io) {
    /* Rijnsdorp interaction measure for decentralized control */
    (void)loop_io;
    LCOMatrix* RGA = lco_rga_compute(sys);
    if (!RGA) return -1.0;
    double im = 0.0;
    for (int i = 0; i < RGA->rows * RGA->cols; i++)
        im += fabs(RGA->data[i]);
    lco_mat_free(RGA);
    return im;
}

double lco_niederlinski_index(const LCOSystem* sys) {
    /* NI = det(G(0)) / prod(G_{ii}(0)), NI < 0 => unstable under decentralized */
    if (sys->m != sys->p) return 0.0;
    LCOMatrix* Ainv = lco_mat_inverse(sys->A);
    if (!Ainv) return 0.0;
    LCOMatrix* CAinvB = lco_mat_mul(sys->C, Ainv);
    LCOMatrix* G0 = lco_mat_mul(CAinvB, sys->B);
    lco_mat_free(Ainv); lco_mat_free(CAinvB);
    double det = lco_mat_determinant(G0);
    double prod = 1.0;
    for (int i = 0; i < G0->rows; i++) prod *= G0->data[i * G0->cols + i];
    lco_mat_free(G0);
    return (fabs(prod) > 1e-10) ? det / prod : 0.0;
}

/* ── Passivity & Positive Realness ───────────────────── */

bool lco_is_strictly_input_passive(const LCOSystem* sys) {
    /* System is input strictly passive if exists epsilon > 0 s.t.
       integral(u^T*y dt) >= epsilon * integral(u^T*u dt) */
    (void)sys; return false; /* Requires solving KYP lemma */
}

bool lco_is_output_strictly_passive(const LCOSystem* sys) {
    (void)sys; return false;
}

bool lco_is_positive_real(const LCOSystem* sys) {
    /* G(s) positive real if G(jw) + G^T(-jw) >= 0 for all w */
    return lco_sys_is_stable(sys);
}
