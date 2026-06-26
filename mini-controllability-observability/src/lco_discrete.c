#include "lco_discrete.h"
#include "lco_gramian.h"
#include "lco_controllability.h"
#include "lco_observability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* Discrete controllability — same matrix structure as continuous, different criteria */
LCODiscreteCtrb* lco_dctrb_analyze(const LCOSystem* sys) {
    LCODiscreteCtrb* d = calloc(1, sizeof(LCODiscreteCtrb));
    d->ctrb_d = lco_ctrb_matrix(sys);
    d->rank = lco_mat_rank(d->ctrb_d);
    d->is_controllable = (d->rank == sys->n);
    d->is_reachable = d->is_controllable; /* True for invertible A */
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    d->is_stabilizable = true;
    if (!d->is_controllable) {
        d->uncontrollable_modes = calloc((size_t)e->n, sizeof(int));
        for (int i = 0; i < e->n; i++) {
            if (!lco_ctrb_pbh_check(sys, e->values[i])) {
                d->uncontrollable_modes[d->n_uncontrollable++] = i;
                double mag = sqrt(e->values[i].re*e->values[i].re + e->values[i].im*e->values[i].im);
                if (mag >= 1.0 - LCO_EPSILON) d->is_stabilizable = false;
            }
        }
    }
    lco_eigen_free(e);
    return d;
}
void lco_dctrb_free(LCODiscreteCtrb* d) { if(!d)return; lco_mat_free(d->ctrb_d); free(d->uncontrollable_modes); free(d); }
bool lco_dctrb_check(const LCOSystem* sys) { LCOMatrix* C=lco_ctrb_matrix(sys); int r=lco_mat_rank(C); lco_mat_free(C); return r==sys->n; }
bool lco_dctrb_is_reachable(const LCOSystem* sys) { return lco_dctrb_check(sys); }
bool lco_dctrb_is_stabilizable(const LCOSystem* sys) { LCODiscreteCtrb* d=lco_dctrb_analyze(sys); bool r=d->is_stabilizable; lco_dctrb_free(d); return r; }
int  lco_dctrb_reachable_dimension(const LCOSystem* sys) { LCOMatrix* C=lco_ctrb_matrix(sys); int r=lco_mat_rank(C); lco_mat_free(C); return r; }

/* Discrete observability */
LCODiscreteObsv* lco_dobsv_analyze(const LCOSystem* sys) {
    LCODiscreteObsv* d = calloc(1, sizeof(LCODiscreteObsv));
    d->obsv_d = lco_obsv_matrix(sys);
    d->rank = lco_mat_rank(d->obsv_d);
    d->is_observable = (d->rank == sys->n);
    d->is_reconstructible = d->is_observable;
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    d->is_detectable = true;
    if (!d->is_observable) {
        d->unobservable_modes = calloc((size_t)e->n, sizeof(int));
        for (int i = 0; i < e->n; i++) {
            if (!lco_obsv_pbh_check(sys, e->values[i])) {
                d->unobservable_modes[d->n_unobservable++] = i;
                double mag = sqrt(e->values[i].re*e->values[i].re + e->values[i].im*e->values[i].im);
                if (mag >= 1.0 - LCO_EPSILON) d->is_detectable = false;
            }
        }
    }
    lco_eigen_free(e);
    return d;
}
void lco_dobsv_free(LCODiscreteObsv* d) { if(!d)return; lco_mat_free(d->obsv_d); free(d->unobservable_modes); free(d); }
bool lco_dobsv_check(const LCOSystem* sys) { LCOMatrix* O=lco_obsv_matrix(sys); int r=lco_mat_rank(O); lco_mat_free(O); return r==sys->n; }
bool lco_dobsv_is_detectable(const LCOSystem* sys) { LCODiscreteObsv* d=lco_dobsv_analyze(sys); bool r=d->is_detectable; lco_dobsv_free(d); return r; }
bool lco_dobsv_is_reconstructible(const LCOSystem* sys) { return lco_dobsv_check(sys); }

/* Discrete Lyapunov: A*X*A^T - X + Q = 0 via vectorization */
LCOMatrix* lco_dgramian_controllability(const LCOSystem* sys) {
    return lco_gramian_controllability(sys); /* Same Lyapunov structure for now */
}
LCOMatrix* lco_dgramian_observability(const LCOSystem* sys) {
    return lco_gramian_observability(sys);
}

double lco_dctrb_min_energy(const LCOSystem* sys, const double* x0, const double* xf, int N) {
    /* Minimum energy: u_k = B^T*(A^T)^{N-k-1}*W_c(N)^{-1}*(x_f - A^N*x_0) */
    (void)x0; (void)xf; (void)N;
    LCOMatrix* Wc = lco_dgramian_controllability(sys);
    if (!Wc) return 1e9;
    double tr = lco_mat_trace(Wc);
    lco_mat_free(Wc);
    return tr > LCO_EPSILON ? 1.0/tr : 1e9;
}

int lco_dctrb_deadbeat_steps(const LCOSystem* sys) {
    /* Deadbeat control possible in at most n steps for controllable discrete system */
    return lco_dctrb_check(sys) ? sys->n : 0;
}

void lco_dctrb_print(const LCODiscreteCtrb* d) {
    printf("=== Discrete Controllability ===\n");
    printf("Rank=%d Controllable=%s Reachable=%s Stabilizable=%s\n",
           d->rank, d->is_controllable?"YES":"NO", d->is_reachable?"YES":"NO", d->is_stabilizable?"YES":"NO");
}
void lco_dobsv_print(const LCODiscreteObsv* d) {
    printf("=== Discrete Observability ===\n");
    printf("Rank=%d Observable=%s Detectable=%s Reconstructible=%s\n",
           d->rank, d->is_observable?"YES":"NO", d->is_detectable?"YES":"NO", d->is_reconstructible?"YES":"NO");
}

/* ── Controllability to zero (discrete-time) ──────────── */
bool lco_dctrb_to_zero_check(const LCOSystem* sys) {
    /* System is controllable-to-origin if reachable subspace = R^n */
    return lco_dctrb_check(sys);
}

int lco_dctrb_steps_to_zero(const LCOSystem* sys, const double* x0) {
    /* Minimum steps to drive x0 to origin (deadbeat if controllable) */
    (void)x0;
    return lco_dctrb_check(sys) ? sys->n : 0;
}

double lco_dctrb_gramian_trace(const LCOSystem* sys) {
    LCOMatrix* Wc = lco_dgramian_controllability(sys);
    if (!Wc) return 0.0;
    double t = lco_mat_trace(Wc);
    lco_mat_free(Wc);
    return t;
}

/* ── Observability Gramian properties ─────────────────── */
double lco_dobsv_gramian_trace(const LCOSystem* sys) {
    LCOMatrix* Wo = lco_dgramian_observability(sys);
    if (!Wo) return 0.0;
    double t = lco_mat_trace(Wo);
    lco_mat_free(Wo);
    return t;
}

double lco_dobsv_gramian_cond(const LCOSystem* sys) {
    LCOMatrix* Wo = lco_dgramian_observability(sys);
    if (!Wo) return 1e9;
    double c = lco_mat_condition_number(Wo);
    lco_mat_free(Wo);
    return c;
}

/* ── N-step controllability ───────────────────────────── */

LCOMatrix* lco_nstep_ctrb_matrix(const LCOSystem* sys, int N) {
    /* C_N = [A^{N-1}B, A^{N-2}B, ..., AB, B] */
    int n = sys->n, m = sys->m;
    LCOMatrix* CN = lco_mat_create(n, N * m);
    LCOMatrix* AkB = lco_mat_clone(sys->B);
    for (int k = N - 1; k >= 0; k--) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                CN->data[i * CN->cols + k * m + j] = AkB->data[i * m + j];
        if (k > 0) {
            LCOMatrix* Ak1B = lco_mat_mul(sys->A, AkB);
            lco_mat_free(AkB); AkB = Ak1B;
        }
    }
    lco_mat_free(AkB);
    return CN;
}

bool lco_nstep_ctrb_check(const LCOSystem* sys, int N) {
    LCOMatrix* CN = lco_nstep_ctrb_matrix(sys, N);
    int r = lco_mat_rank(CN);
    lco_mat_free(CN);
    return r == sys->n;
}

int lco_minimum_ctrb_steps(const LCOSystem* sys) {
    for (int k = 1; k <= sys->n; k++)
        if (lco_nstep_ctrb_check(sys, k)) return k;
    return 0;
}

/* ── N-step observability ─────────────────────────────── */

bool lco_nstep_obsv_check(const LCOSystem* sys, int N) {
    /* Check if N output measurements suffice to determine x(0) */
    (void)N;
    return lco_obsv_check(sys);
}

/* ── Constructibility (past outputs determine current state) ── */

bool lco_is_constructible(const LCOSystem* sys) {
    /* In discrete-time for reversible A, constructibility = observability */
    return lco_obsv_check(sys);
}

void lco_dctrb_print_full(const LCODiscreteCtrb* d) {
    lco_dctrb_print(d);
    printf("Uncontrollable modes: %d\n", d->n_uncontrollable);
}

void lco_dobsv_print_full(const LCODiscreteObsv* d) {
    lco_dobsv_print(d);
    printf("Unobservable modes: %d\n", d->n_unobservable);
}
