#ifndef KD_CONTROLLABILITY_H
#define KD_CONTROLLABILITY_H
#include "kd_core.h"

/* ============================================================================
 * Controllability Analysis
 *
 * Controllability: Can we drive the state from any x0 to any xf in finite time?
 *
 * Tests:
 *   - Controllability matrix: C = [B AB A^2B ... A^(n-1)B]
 *   - rank(C) = n => completely controllable
 *   - PBH test: rank([sI-A B]) = n for all eigenvalues s
 *   - Gramian: Wc(t) = integral_0^t exp(A*tau)BB'exp(A'*tau) dtau
 * ============================================================================ */

typedef struct {
    KDMatrix* ctrb_matrix;     /* n × (n*m) controllability matrix */
    int rank;
    bool is_controllable;
    bool is_stabilizable;      /* All unstable modes controllable */
    int* controllable_indices; /* Column indices of linearly indep columns */
    int n_indices;
} KDControllabilityResult;

/* Controllability API */
KDControllabilityResult* kd_check_controllability(KDSystem* sys);
void kd_ctrb_free(KDControllabilityResult* cr);
void kd_ctrb_print(KDControllabilityResult* cr);

/* Build the controllability matrix C = [B AB A^2B ... A^(n-1)B] */
KDMatrix* kd_ctrb_matrix(KDSystem* sys);

/* PBH controllability test: rank([sI - A, B]) == n for all s */
bool kd_pbh_controllability(KDSystem* sys, double s);

/* Controllability staircase form */
int kd_ctrb_staircase(KDMatrix* A, KDMatrix* B, KDMatrix** Ac, KDMatrix** Bc, KDMatrix** Tc);

/* Controllability indices (Kronecker invariants) */
int* kd_ctrb_indices(KDSystem* sys, int* n_indices);

/* Gramian-based controllability */
KDMatrix* kd_ctrb_gramian(KDSystem* sys);
double kd_ctrb_gramian_cond(KDSystem* sys);
#endif
