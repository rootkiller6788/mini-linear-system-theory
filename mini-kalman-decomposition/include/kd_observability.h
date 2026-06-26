#ifndef KD_OBSERVABILITY_H
#define KD_OBSERVABILITY_H
#include "kd_core.h"

/* ============================================================================
 * Observability Analysis
 *
 * Observability: Can we determine x(0) from knowledge of u(t), y(t) over [0,T]?
 *
 * Tests:
 *   - Observability matrix: O = [C; CA; CA^2; ...; CA^(n-1)]
 *   - rank(O) = n => completely observable
 *   - PBH test: rank([sI-A; C]) = n for all eigenvalues s
 *   - Gramian: Wo(t) = integral_0^t exp(A'*tau)C'C exp(A*tau) dtau
 * ============================================================================ */

typedef struct {
    KDMatrix* obs_matrix;       /* (n*p) × n observability matrix */
    int rank;
    bool is_observable;
    bool is_detectable;         /* All unstable modes observable */
    int* observable_indices;
    int n_indices;
} KDObservabilityResult;

/* Observability API */
KDObservabilityResult* kd_check_observability(KDSystem* sys);
void kd_obs_free(KDObservabilityResult* or_);
void kd_obs_print(KDObservabilityResult* or_);

/* Build observability matrix O = [C; CA; CA^2; ...; CA^(n-1)] */
KDMatrix* kd_obs_matrix(KDSystem* sys);

/* PBH observability test */
bool kd_pbh_observability(KDSystem* sys, double s);

/* Observability staircase form */
int kd_obs_staircase(KDMatrix* A, KDMatrix* C, KDMatrix** Ao, KDMatrix** Co, KDMatrix** To);

/* Observability indices */
int* kd_obs_indices(KDSystem* sys, int* n_indices);

/* Gramian-based observability */
KDMatrix* kd_obs_gramian(KDSystem* sys);
double kd_obs_gramian_cond(KDSystem* sys);

/* Duality: observability of (A,C) = controllability of (A', C') */
KDObservabilityResult* kd_obs_via_duality(KDSystem* sys);
#endif
