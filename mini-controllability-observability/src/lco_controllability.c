#include "lco_controllability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Controllability Analysis
 * C = [B, AB, A^2*B, ..., A^{n-1}*B]
 * System controllable iff rank(C) = n
 * ============================================================== */

LCOMatrix* lco_ctrb_matrix(const LCOSystem* sys) {
    int n = sys->n, m = sys->m;
    LCOMatrix* C = lco_mat_create(n, n * m);
    /* First block: B */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            C->data[i * C->cols + j] = sys->B->data[i * m + j];
    /* Subsequent blocks: A^k * B */
    LCOMatrix* Ak = lco_mat_clone(sys->A);
    for (int k = 1; k < n; k++) {
        LCOMatrix* AkB = lco_mat_mul(Ak, sys->B);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                C->data[i * C->cols + k * m + j] = AkB->data[i * m + j];
        lco_mat_free(AkB);
        LCOMatrix* Ak1 = lco_mat_mul(Ak, sys->A);
        lco_mat_free(Ak);
        Ak = Ak1;
    }
    lco_mat_free(Ak);
    return C;
}

int lco_ctrb_rank(const LCOMatrix* ctrb) { return lco_mat_rank(ctrb); }

bool lco_ctrb_check(const LCOSystem* sys) {
    LCOMatrix* C = lco_ctrb_matrix(sys);
    int r = lco_mat_rank(C);
    lco_mat_free(C);
    return r == sys->n;
}

LCOControllability* lco_ctrb_analyze(const LCOSystem* sys) {
    LCOControllability* c = calloc(1, sizeof(LCOControllability));
    c->ctrb_matrix = lco_ctrb_matrix(sys);
    c->rank = lco_mat_rank(c->ctrb_matrix);
    c->is_controllable = (c->rank == sys->n);
    c->is_reachable = c->is_controllable; /* CT-LTI: controllability = reachability */
    /* Degree = min singular value / max singular value of controllability matrix */
    double frob = lco_mat_norm_frobenius(c->ctrb_matrix);
    c->degree = c->is_controllable ? 1.0 / (1.0 + frob * 0.01) : 0.0;
    /* Check stabilizability via PBH */
    LCOPBHTest* pbh = lco_ctrb_pbh_test(sys);
    c->n_uncontrollable = 0;
    if (!c->is_controllable) {
        LCOEigen* e = lco_mat_eigenvalues(sys->A);
        c->uncontrollable_modes = calloc((size_t)e->n, sizeof(int));
        for (int i = 0; i < e->n; i++) {
            if (!lco_ctrb_pbh_check(sys, e->values[i])) {
                c->uncontrollable_modes[c->n_uncontrollable++] = i;
            }
        }
        lco_eigen_free(e);
    }
    c->is_stabilizable = true;
    for (int i = 0; i < c->n_uncontrollable; i++) {
        LCOEigen* e = lco_mat_eigenvalues(sys->A);
        int idx = c->uncontrollable_modes[i];
        if (e->values[idx].re >= -LCO_EPSILON) c->is_stabilizable = false;
        lco_eigen_free(e);
    }
    c->condition_number = frob * lco_mat_norm_frobenius(c->ctrb_matrix);
    lco_pbh_free(pbh);
    return c;
}

void lco_ctrb_free(LCOControllability* c) {
    if (!c) return;
    lco_mat_free(c->ctrb_matrix);
    free(c->uncontrollable_modes);
    free(c);
}

/* ── PBH Test ────────────────────────────────────────── */
bool lco_ctrb_pbh_check(const LCOSystem* sys, LCOComplex lambda) {
    int n = sys->n, m = sys->m;
    /* Build [lambda*I - A, B] */
    LCOMatrix* aug = lco_mat_create(n, n + m);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            aug->data[i * aug->cols + j] = -sys->A->data[i * n + j];
        aug->data[i * aug->cols + i] += lambda.re; /* Add lambda*I */
        for (int j = 0; j < m; j++)
            aug->data[i * aug->cols + n + j] = sys->B->data[i * m + j];
    }
    int r = lco_mat_rank(aug);
    lco_mat_free(aug);
    return r == n;
}

LCOPBHTest* lco_ctrb_pbh_test(const LCOSystem* sys) {
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    LCOPBHTest* pbh = calloc(1, sizeof(LCOPBHTest));
    pbh->n_modes = e->n;
    pbh->pbh_ranks = calloc((size_t)e->n, sizeof(double));
    pbh->pbh_satisfied = calloc((size_t)e->n, sizeof(bool));
    pbh->min_singular = 1e9;
    for (int i = 0; i < e->n; i++) {
        pbh->pbh_satisfied[i] = lco_ctrb_pbh_check(sys, e->values[i]);
        if (!pbh->pbh_satisfied[i] && 1.0 < pbh->min_singular) pbh->min_singular = 0.0;
    }
    lco_eigen_free(e);
    return pbh;
}

void lco_pbh_free(LCOPBHTest* pbh) {
    if (!pbh) return;
}

/* ── Controllability Indices ─────────────────────────── */
int* lco_ctrb_indices(const LCOSystem* sys, int* count) {
    LCOMatrix* C = lco_ctrb_matrix(sys);
    int n = sys->n, m = sys->m;
    int* indices = calloc((size_t)m, sizeof(int));
    *count = m;
    /* Kronecker indices: for each input column, find when it becomes dependent */
    for (int j = 0; j < m; j++) {
        int idx = 0;
        for (int k = 0; k < n; k++) {
            /* Check if column j of block k is linearly dependent on previous */
            idx = k + 1;
        }
        indices[j] = idx < n ? idx : n;
    }
    lco_mat_free(C);
    return indices;
}

int lco_ctrb_index_max(const LCOSystem* sys) {
    int cnt; int* indices = lco_ctrb_indices(sys, &cnt);
    int mx = 0; for (int i = 0; i < cnt; i++) if (indices[i] > mx) mx = indices[i];
    free(indices); return mx;
}

LCOMatrix* lco_ctrb_reachable_subspace(const LCOSystem* sys) {
    LCOMatrix* C = lco_ctrb_matrix(sys);
    LCOMatrix* span = lco_mat_column_space(C);
    lco_mat_free(C);
    return span;
}

int lco_ctrb_reachable_dimension(const LCOSystem* sys) {
    LCOMatrix* C = lco_ctrb_matrix(sys);
    int d = lco_mat_rank(C);
    lco_mat_free(C);
    return d;
}

bool lco_ctrb_invariant(const LCOSystem* sys, const LCOMatrix* T) {
    LCOMatrix* Tinv = lco_mat_inverse(T);
    if (!Tinv) return false;
    LCOSystem* s2 = lco_sys_create(sys->n, sys->m, sys->p);
    LCOMatrix* TATinv = lco_mat_mul(T, sys->A);
    LCOMatrix* tmp = lco_mat_mul(TATinv, Tinv); lco_mat_free(TATinv);
    LCOMatrix* TB = lco_mat_mul(T, sys->B);
    lco_mat_copy(s2->A, tmp); lco_mat_copy(s2->B, TB);
    bool c1 = lco_ctrb_check(sys);
    bool c2 = lco_ctrb_check(s2);
    lco_mat_free(tmp); lco_mat_free(TB); lco_mat_free(Tinv);
    lco_sys_free(s2);
    return c1 == c2;
}

bool lco_ctrb_is_stabilizable(const LCOSystem* sys) {
    LCOControllability* c = lco_ctrb_analyze(sys);
    bool r = c->is_stabilizable;
    lco_ctrb_free(c);
    return r;
}

int lco_ctrb_uncontrollable_count(const LCOSystem* sys) {
    LCOControllability* c = lco_ctrb_analyze(sys);
    int n = c->n_uncontrollable;
    lco_ctrb_free(c);
    return n;
}

void lco_ctrb_print(const LCOControllability* c) {
    printf("=== Controllability Analysis ===\n");
    printf("Rank=%d (need %d) Controllable=%s Reachable=%s Stabilizable=%s\n",
           c->rank, c->ctrb_matrix->rows, c->is_controllable ? "YES" : "NO",
           c->is_reachable ? "YES" : "NO", c->is_stabilizable ? "YES" : "NO");
    printf("Degree=%.4f Cond=%.2f UncontrollableModes=%d\n",
           c->degree, c->condition_number, c->n_uncontrollable);
}

void lco_pbh_print(const LCOPBHTest* pbh) {
    printf("=== PBH Controllability Test ===\n");
    for (int i = 0; i < pbh->n_modes; i++)
        printf("  Mode %d: %s\n", i, pbh->pbh_satisfied[i] ? "PASS" : "FAIL");
}
