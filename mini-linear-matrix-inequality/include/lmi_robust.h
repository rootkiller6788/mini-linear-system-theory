#ifndef LMI_ROBUST_H
#define LMI_ROBUST_H
#include "lmi_core.h"

/* ===================================================================
 * Robust Control via LMI
 *
 * Key problems:
 *   - Quadratic stability under polytopic uncertainty
 *   - H-infinity norm minimization via Bounded Real Lemma
 *   - Mixed H2/Hinf synthesis
 *
 * The Bounded Real Lemma states: ||G(s)||_inf < gamma iff
 * there exists P > 0 such that:
 *   [A'P + PA + C'C    PB + C'D   ]
 *   [B'P + D'C         D'D - gamma^2*I] < 0
 * =================================================================== */

typedef struct {
    Matrix* A; Matrix* B; Matrix* C; Matrix* D;
    int     n; int    m; int    p;
} StateSpaceSystem;

typedef struct {
    double  gamma_opt;
    Matrix* P;
    bool    feasible;
} HinfResult;

typedef struct {
    int     n_vertices;
    Matrix** A_vertices; /* polytopic uncertainty: A = sum alpha_i*A_i */
    Matrix*  P_common;   /* common Lyapunov matrix */
    bool     quadratically_stable;
} PolytopicResult;

/* --- H-infinity --- */
HinfResult*  lmi_robust_hinf_bounded_real(StateSpaceSystem* sys);
void         lmi_robust_hinf_free(HinfResult* hr);
double       lmi_robust_hinf_norm(StateSpaceSystem* sys);
bool         lmi_robust_hinf_feasible(StateSpaceSystem* sys, double gamma);

/* --- Quadratic Stability --- */
PolytopicResult* lmi_robust_polytopic_check(Matrix** A_verts, int n_verts, int n);
void             lmi_robust_polytopic_free(PolytopicResult* pr);
bool             lmi_robust_quad_stable(Matrix** A_verts, int n_verts, int n);

/* --- Uncertainty bounds --- */
double       lmi_robust_stability_margin(StateSpaceSystem* sys);
double       lmi_robust_gain_margin(StateSpaceSystem* sys);

#endif

bool    lmi_robust_check_vertex(Matrix* A_vert, Matrix* P);
double  lmi_robust_decay_rate(Matrix* A);
HinfResult* lmi_robust_hinf_full(StateSpaceSystem* sys);
double lmi_robust_structured_svd(Matrix* M, Matrix* Delta_block, double tol);

bool lmi_robust_d_stability(Matrix* A, double alpha);
double lmi_robust_h2_norm(StateSpaceSystem* sys);
double lmi_robust_mixed_h2_hinf(StateSpaceSystem* sys, double alpha);
bool lmi_robust_pole_placement_lmi(Matrix* A, Matrix* B, double* poles, int n_poles);
