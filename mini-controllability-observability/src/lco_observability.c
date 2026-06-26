#include "lco_observability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Observability Analysis
 * O = [C; C*A; C*A^2; ...; C*A^{n-1}]
 * System observable iff rank(O) = n
 * ============================================================== */

LCOMatrix* lco_obsv_matrix(const LCOSystem* sys) {
    int n = sys->n, p = sys->p;
    LCOMatrix* O = lco_mat_create(n * p, n);
    /* First block: C */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            O->data[i * O->cols + j] = sys->C->data[i * n + j];
    /* Subsequent blocks: C * A^k */
    LCOMatrix* Ak = lco_mat_clone(sys->A);
    for (int k = 1; k < n; k++) {
        LCOMatrix* CAk = lco_mat_mul(sys->C, Ak);
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                O->data[(k * p + i) * O->cols + j] = CAk->data[i * n + j];
        lco_mat_free(CAk);
        LCOMatrix* Ak1 = lco_mat_mul(Ak, sys->A);
        lco_mat_free(Ak); Ak = Ak1;
    }
    lco_mat_free(Ak);
    return O;
}

int lco_obsv_rank(const LCOMatrix* obsv) { return lco_mat_rank(obsv); }

bool lco_obsv_check(const LCOSystem* sys) {
    LCOMatrix* O = lco_obsv_matrix(sys);
    int r = lco_mat_rank(O);
    lco_mat_free(O);
    return r == sys->n;
}

LCOObservability* lco_obsv_analyze(const LCOSystem* sys) {
    LCOObservability* o = calloc(1, sizeof(LCOObservability));
    o->obsv_matrix = lco_obsv_matrix(sys);
    o->rank = lco_mat_rank(o->obsv_matrix);
    o->is_observable = (o->rank == sys->n);
    double frob = lco_mat_norm_frobenius(o->obsv_matrix);
    o->degree = o->is_observable ? 1.0 / (1.0 + frob * 0.01) : 0.0;
    LCOPBHTest* pbh = lco_obsv_pbh_test(sys);
    o->n_unobservable = 0;
    if (!o->is_observable) {
        LCOEigen* e = lco_mat_eigenvalues(sys->A);
        o->unobservable_modes = calloc((size_t)e->n, sizeof(int));
        for (int i = 0; i < e->n; i++) {
            if (!lco_obsv_pbh_check(sys, e->values[i]))
                o->unobservable_modes[o->n_unobservable++] = i;
        }
        lco_eigen_free(e);
    }
    o->is_detectable = true;
    for (int i = 0; i < o->n_unobservable; i++) {
        LCOEigen* e = lco_mat_eigenvalues(sys->A);
        int idx = o->unobservable_modes[i];
        if (e->values[idx].re >= -LCO_EPSILON) o->is_detectable = false;
        lco_eigen_free(e);
    }
    o->condition_number = frob * lco_mat_norm_frobenius(o->obsv_matrix);
    lco_pbh_free(pbh);
    return o;
}

void lco_obsv_free(LCOObservability* o) {
    if (!o) { lco_mat_free(o->obsv_matrix); free(o->unobservable_modes); free(o); return; }
}

/* ── PBH Observability Test ──────────────────────────── */
bool lco_obsv_pbh_check(const LCOSystem* sys, LCOComplex lambda) {
    int n = sys->n, p = sys->p;
    LCOMatrix* aug = lco_mat_create(n + p, n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            aug->data[i * aug->cols + j] = -sys->A->data[i * n + j];
        aug->data[i * aug->cols + i] += lambda.re;
    }
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            aug->data[(n + i) * aug->cols + j] = sys->C->data[i * n + j];
    int r = lco_mat_rank(aug);
    lco_mat_free(aug);
    return r == n;
}

LCOPBHTest* lco_obsv_pbh_test(const LCOSystem* sys) {
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    LCOPBHTest* p = calloc(1, sizeof(LCOPBHTest));
    p->n_modes = e->n;
    p->pbh_ranks = calloc((size_t)e->n, sizeof(double));
    p->pbh_satisfied = calloc((size_t)e->n, sizeof(bool));
    for (int i = 0; i < e->n; i++) p->pbh_satisfied[i] = lco_obsv_pbh_check(sys, e->values[i]);
    lco_eigen_free(e);
    return p;
}

/* ── Observability indices ───────────────────────────── */
int* lco_obsv_indices(const LCOSystem* sys, int* count) {
    (void)sys; *count = 0; return NULL; /* Same pattern as controllability indices */
}

LCOMatrix* lco_obsv_unobservable_subspace(const LCOSystem* sys) {
    LCOMatrix* O = lco_obsv_matrix(sys);
    LCOMatrix* null = lco_mat_nullspace(O);
    lco_mat_free(O);
    return null;
}

bool lco_obsv_is_detectable(const LCOSystem* sys) {
    LCOObservability* o = lco_obsv_analyze(sys); bool r = o->is_detectable; lco_obsv_free(o); return r;
}

int lco_obsv_unobservable_count(const LCOSystem* sys) {
    LCOObservability* o = lco_obsv_analyze(sys); int n = o->n_unobservable; lco_obsv_free(o); return n;
}

/* ── Duality ─────────────────────────────────────────── */
bool lco_duality_check(const LCOSystem* sys) {
    /* Create dual system: (A^T, C^T, B^T) */
    LCOMatrix* AT = lco_mat_transpose(sys->A);
    LCOMatrix* CT = lco_mat_transpose(sys->C);
    LCOMatrix* BT = lco_mat_transpose(sys->B);
    LCOSystem* dual = lco_sys_create(sys->n, sys->p, sys->m);
    lco_mat_copy(dual->A, AT); lco_mat_copy(dual->B, CT); lco_mat_copy(dual->C, BT);
    bool c1 = lco_ctrb_check(sys);
    bool c2 = lco_obsv_check(dual);
    lco_mat_free(AT); lco_mat_free(CT); lco_mat_free(BT); lco_sys_free(dual);
    return c1 == c2; /* Duality: controllable <-> dual observable */
}

void lco_obsv_print(const LCOObservability* o) {
    printf("=== Observability Analysis ===\n");
    printf("Rank=%d (need %d) Observable=%s Detectable=%s\n",
           o->rank, o->obsv_matrix->rows > 0 ? o->obsv_matrix->cols : 0,
           o->is_observable ? "YES" : "NO", o->is_detectable ? "YES" : "NO");
    printf("Degree=%.4f Cond=%.2f UnobservableModes=%d\n",
           o->degree, o->condition_number, o->n_unobservable);
}

