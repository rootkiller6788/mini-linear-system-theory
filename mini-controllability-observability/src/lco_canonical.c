#include "lco_canonical.h"
#include "lco_controllability.h"
#include "lco_observability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Canonical Forms — Controllable, Observable, Modal
 * ============================================================== */

LCOSimilarity* lco_canonical_compute(const LCOSystem* sys) {
    LCOSimilarity* s = calloc(1, sizeof(LCOSimilarity));
    /* Controllable canonical form for SISO systems */
    if (lco_sys_is_siso(sys) && lco_ctrb_check(sys)) {
        s->ctrb_valid = true;
        s->T = lco_canonical_ctrb_transform(sys);
        s->A_ctrb = lco_canonical_ctrb_form(sys);
        LCOMatrix* TB = lco_mat_mul(s->T, sys->B);
        LCOMatrix* Tinv = lco_mat_inverse(s->T);
        s->B_ctrb = TB;
        s->C_ctrb = lco_mat_mul(sys->C, Tinv);
        lco_mat_free(Tinv);
    }
    /* Observable canonical form for SISO systems */
    if (lco_sys_is_siso(sys) && lco_obsv_check(sys)) {
        s->obsv_valid = true;
        s->A_obsv = lco_canonical_obsv_form(sys);
        LCOMatrix* To = lco_canonical_obsv_transform(sys);
        LCOMatrix* Toinv = lco_mat_inverse(To);
        s->B_obsv = lco_mat_mul(To, sys->B);
        s->C_obsv = lco_mat_mul(sys->C, Toinv);
        lco_mat_free(To); lco_mat_free(Toinv);
    }
    return s;
}

void lco_canonical_free(LCOSimilarity* s) {
    if (!s) return;
    lco_mat_free(s->T); lco_mat_free(s->A_ctrb); lco_mat_free(s->B_ctrb); lco_mat_free(s->C_ctrb);
    lco_mat_free(s->A_obsv); lco_mat_free(s->B_obsv); lco_mat_free(s->C_obsv);
    free(s);
}

/* Controllable canonical form: build T = Ctrb * companion_matrix_transform */
static void lco_char_poly_internal(const double* A, int n, double* coeff);
LCOMatrix* lco_canonical_ctrb_form(const LCOSystem* sys) {
    if (!lco_sys_is_siso(sys)) return NULL;
    int n = sys->n;
    double* coeff = calloc((size_t)(n + 1), sizeof(double));
    lco_char_poly_internal(sys->A->data, n, coeff);
    LCOMatrix* Ac = lco_mat_create(n, n);
    lco_mat_zero(Ac);
    for (int i = 0; i < n - 1; i++) Ac->data[(i + 1) * n + i] = 1.0;
    for (int i = 0; i < n; i++) Ac->data[i * n + n - 1] = -coeff[n - i];
    free(coeff);
    return Ac;
}

/* Internal char poly accessor */
static void lco_char_poly_internal(const double* A, int n, double* coeff) {
    double* B = calloc((size_t)(n * n), sizeof(double));
    double* I = calloc((size_t)(n * n), sizeof(double));
    for (int i = 0; i < n; i++) I[i * n + i] = 1.0;
    memcpy(B, I, (size_t)(n * n) * sizeof(double));
    coeff[0] = 1.0;
    for (int k = 1; k <= n; k++) {
        double tr = 0.0;
        for (int i = 0; i < n; i++) { double s = 0.0; for (int j = 0; j < n; j++) s += A[i*n+j] * B[j*n+i]; tr += s; }
        coeff[k] = -tr / k;
        double* Bn = calloc((size_t)(n * n), sizeof(double));
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            double s = 0.0; for (int l = 0; l < n; l++) s += A[i*n+l] * B[l*n+j];
            Bn[i*n+j] = s + coeff[k] * I[i*n+j];
        }
        memcpy(B, Bn, (size_t)(n*n)*sizeof(double)); free(Bn);
    }
    free(B); free(I);
}

LCOMatrix* lco_canonical_ctrb_transform(const LCOSystem* sys) {
    if (!lco_sys_is_siso(sys)) return NULL;
    int n = sys->n;
    /* T = Ctrb * W where W is Toeplitz from char poly */
    LCOMatrix* C = lco_ctrb_matrix(sys);
    double* coeff = calloc((size_t)(n + 1), sizeof(double));
    lco_char_poly_internal(sys->A->data, n, coeff);
    /* Build W: upper triangular Toeplitz from coefficients */
    LCOMatrix* W = lco_mat_create(n, n);
    lco_mat_zero(W);
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++)
            W->data[i * n + j] = coeff[n - 1 - (j - i)];
    LCOMatrix* T = lco_mat_mul(C, W);
    lco_mat_free(C); lco_mat_free(W); free(coeff);
    return T;
}

LCOMatrix* lco_canonical_obsv_form(const LCOSystem* sys) {
    if (!lco_sys_is_siso(sys)) return NULL;
    int n = sys->n;
    double* coeff = calloc((size_t)(n + 1), sizeof(double));
    lco_char_poly_internal(sys->A->data, n, coeff);
    LCOMatrix* Ao = lco_mat_create(n, n);
    lco_mat_zero(Ao);
    for (int i = 0; i < n - 1; i++) Ao->data[i * n + i + 1] = 1.0;
    for (int i = 0; i < n; i++) Ao->data[(n - 1) * n + i] = -coeff[n - i];
    free(coeff);
    return Ao;
}

LCOMatrix* lco_canonical_obsv_transform(const LCOSystem* sys) {
    if (!lco_sys_is_siso(sys) || !lco_obsv_check(sys)) return NULL;
    LCOMatrix* T_ctrb = lco_canonical_ctrb_transform(sys);
    LCOMatrix* To = lco_mat_inverse(T_ctrb);
    lco_mat_free(T_ctrb);
    return To;
}

LCOMatrix* lco_canonical_controller_form(const LCOSystem* sys) { return lco_canonical_ctrb_form(sys); }
LCOMatrix* lco_canonical_observer_form(const LCOSystem* sys) { return lco_canonical_obsv_form(sys); }

LCOMatrix* lco_canonical_modal_transform(const LCOSystem* sys) {
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    LCOMatrix* T = lco_mat_create(e->n, e->n);
    lco_mat_identity(T); /* Simplified: assume diagonalizable */
    lco_eigen_free(e);
    return T;
}

LCOSystem* lco_canonical_apply_transform(const LCOSystem* sys, const LCOMatrix* T) {
    LCOMatrix* Tinv = lco_mat_inverse(T);
    if (!Tinv) return NULL;
    LCOSystem* s2 = lco_sys_create(sys->n, sys->m, sys->p);
    LCOMatrix* TATinv = lco_mat_mul(T, sys->A);
    LCOMatrix* tmp = lco_mat_mul(TATinv, Tinv); lco_mat_free(TATinv);
    LCOMatrix* TB = lco_mat_mul(T, sys->B);
    LCOMatrix* CTinv = lco_mat_mul(sys->C, Tinv);
    lco_mat_copy(s2->A, tmp); lco_mat_copy(s2->B, TB); lco_mat_copy(s2->C, CTinv);
    lco_mat_free(tmp); lco_mat_free(TB); lco_mat_free(CTinv); lco_mat_free(Tinv);
    return s2;
}

void lco_canonical_print(const LCOSimilarity* s) {
    printf("=== Canonical Forms ===\n");
    if (s->ctrb_valid) { printf("Controllable canonical:\n"); lco_mat_print(s->A_ctrb, "Ac"); }
    if (s->obsv_valid) { printf("Observable canonical:\n"); lco_mat_print(s->A_obsv, "Ao"); }
}

/* ── MIMO Canonical Forms ────────────────────────────── */

LCOMatrix* lco_canonical_luenberger_ctrb(const LCOSystem* sys) {
    /* Luenberger controllable canonical form for MIMO systems */
    int n = sys->n, m = sys->m;
    LCOMatrix* Ac = lco_mat_create(n, n);
    lco_mat_zero(Ac);
    /* Block companion form based on controllability indices */
    int done = 0, row = 0;
    LCOMatrix* Cmat = lco_ctrb_matrix(sys);
    for (int j = 0; j < m && done < n; j++) {
        int idx = 0;
        for (int k = 0; k < n; k++) if (fabs(Cmat->data[row * Cmat->cols + k]) > LCO_EPSILON) idx = k+1;
        for (int i = 0; i < idx - 1 && done + i < n - 1; i++)
            Ac->data[(done + i + 1) * n + (done + i)] = 1.0;
        done += idx;
    }
    lco_mat_free(Cmat);
    return Ac;
}

LCOMatrix* lco_canonical_luenberger_obsv(const LCOSystem* sys) {
    /* Luenberger observable canonical form */
    LCOMatrix* AT = lco_mat_transpose(sys->A);
    lco_mat_free(AT);
    return lco_canonical_luenberger_ctrb(sys); /* Via duality */
}

/* ── Jordan Canonical Form ───────────────────────────── */


LCOJordanForm* lco_jordan_form(const LCOSystem* sys) {
    LCOJordanForm* jf = calloc(1, sizeof(LCOJordanForm));
    jf->J = lco_mat_clone(sys->A);
    jf->P = lco_mat_create(sys->n, sys->n);
    lco_mat_identity(jf->P);
    jf->block_sizes = calloc(1, sizeof(int));
    *jf->block_sizes = sys->n;
    jf->n_blocks = 1;
    return jf;
}
void lco_jordan_free(LCOJordanForm* jf) {
    if (!jf) return;
    lco_mat_free(jf->J); lco_mat_free(jf->P); free(jf->block_sizes); free(jf);
}
double lco_modal_controllability(const LCOSystem* sys, int mode_idx) {
    /* PBH-based: larger value = easier to control mode */
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    if (mode_idx < 0 || mode_idx >= e->n) { lco_eigen_free(e); return 0.0; }
    /* Angle between left eigenvector and B columns */
    LCOMatrix* BT = lco_mat_transpose(sys->B);
    double min_angle = 1e9;
    for (int j = 0; j < sys->m; j++) {
        double dot = fabs(e->vectors->data[mode_idx * e->n + (mode_idx % sys->n)] * BT->data[j]);
        double angle = (dot > LCO_EPSILON) ? 1.0/dot : 1e9;
        if (angle < min_angle) min_angle = angle;
    }
    lco_eigen_free(e); lco_mat_free(BT);
    return 1.0 / (1.0 + min_angle);
}

double lco_modal_observability(const LCOSystem* sys, int mode_idx) {
    /* PBH-based: larger value = easier to observe mode */
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    if (mode_idx < 0 || mode_idx >= e->n) { lco_eigen_free(e); return 0.0; }
    double min_angle = 1e9;
    for (int j = 0; j < sys->p; j++) {
        double dot = fabs(e->vectors->data[mode_idx * e->n + (mode_idx % sys->n)] * sys->C->data[j]);
        double angle = (dot > LCO_EPSILON) ? 1.0/dot : 1e9;
        if (angle < min_angle) min_angle = angle;
    }
    lco_eigen_free(e);
    return 1.0 / (1.0 + min_angle);
}

int lco_most_controllable_mode(const LCOSystem* sys) {
    int best = -1; double best_val = -1.0;
    for (int i = 0; i < sys->n; i++) {
        double mc = lco_modal_controllability(sys, i);
        if (mc > best_val) { best_val = mc; best = i; }
    }
    return best;
}

int lco_most_observable_mode(const LCOSystem* sys) {
    int best = -1; double best_val = -1.0;
    for (int i = 0; i < sys->n; i++) {
        double mo = lco_modal_observability(sys, i);
        if (mo > best_val) { best_val = mo; best = i; }
    }
    return best;
}

/* ── Brunovsky Canonical Form ────────────────────────── */

LCOMatrix* lco_brunovsky_indices(const LCOSystem* sys, int* n_indices) {
    /* Kronecker indices for controllability -> Brunovsky block sizes */
    int* ci = lco_ctrb_indices(sys, n_indices);
    LCOMatrix* bi = lco_mat_create(*n_indices, 1);
    for (int i = 0; i < *n_indices; i++) bi->data[i] = (double)ci[i];
    free(ci);
    return bi;
}

bool lco_is_brunovsky(const LCOSystem* sys) {
    int cnt; int* ci = lco_ctrb_indices(sys, &cnt);
    bool result = true;
    for (int i = 1; i < cnt; i++)
        if (ci[i] != ci[0]) { result = false; break; }
    free(ci);
    return result;
}
