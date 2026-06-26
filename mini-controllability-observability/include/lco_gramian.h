#ifndef LCO_GRAMIAN_H
#define LCO_GRAMIAN_H
#include "lco_core.h"

/* Controllability & Observability Gramians
 * Wc = integral(e^{At} B B^T e^{A^T t} dt, 0 to inf)
 * Wo = integral(e^{A^T t} C^T C e^{At} dt, 0 to inf)
 * AWc + Wc A^T + B B^T = 0  (Lyapunov equation)
 * A^T Wo + Wo A + C^T C = 0  (Lyapunov equation) */

typedef struct {
    LCOMatrix* Wc;            /* n x n controllability Gramian */
    LCOMatrix* Wo;            /* n x n observability Gramian */
    double     trace_Wc;      /* tr(Wc) — total input energy */
    double     trace_Wo;      /* tr(Wo) — total output energy */
    double     cond_Wc;       /* Condition number of Wc */
    double     cond_Wo;       /* Condition number of Wo */
    bool       Wc_pos_def;    /* True if Wc > 0 (positive definite) */
    bool       Wo_pos_def;    /* True if Wo > 0 */
    double     min_energy;    /* Minimum control energy */
    double     max_output;    /* Maximum observation energy */
    double     hankel_sv[LCO_MAX_DIM]; /* Hankel singular values */
    int        n_hankel;
} LCOGramian;

LCOGramian* lco_gramian_compute(const LCOSystem* sys);
void lco_gramian_free(LCOGramian* g);

/* Lyapunov equation solver: A*X + X*A^T + Q = 0 */
LCOMatrix* lco_lyapunov_solve(const LCOMatrix* A, const LCOMatrix* Q);

/* Controllability Gramian */
LCOMatrix* lco_gramian_controllability(const LCOSystem* sys);

/* Observability Gramian */
LCOMatrix* lco_gramian_observability(const LCOSystem* sys);

/* Finite-horizon Gramians */
LCOMatrix* lco_gramian_ctrb_finite(const LCOSystem* sys, double T, int steps);
LCOMatrix* lco_gramian_obsv_finite(const LCOSystem* sys, double T, int steps);

/* Gramian-based measures */
double lco_gramian_min_energy(const LCOGramian* g);
double lco_gramian_controllability_degree(const LCOGramian* g);
double lco_gramian_observability_degree(const LCOGramian* g);

/* Hankel singular values */
int lco_gramian_hankel_singular_values(LCOGramian* g);

/* Balanced truncation Gramian (not full balancing, just cross-Gramian) */
LCOMatrix* lco_gramian_cross(const LCOSystem* sys);

void lco_gramian_print(const LCOGramian* g);
#endif
LCOMatrix* lco_dlyap_solve(const LCOMatrix* A, const LCOMatrix* Q);
LCOMatrix* lco_gramian_dcontrollability(const LCOSystem* sys);
LCOMatrix* lco_gramian_dobservability(const LCOSystem* sys);
LCOMatrix* lco_gramian_time_limited_ctrb(const LCOSystem* sys, double T);
LCOMatrix* lco_gramian_frequency_limited_ctrb(const LCOSystem* sys, double w1, double w2);
LCOMatrix* lco_gramian_empirical_ctrb(const LCOSystem* sys, int n_samples, double dt);
double lco_gramian_minimum_energy_ctrb(const LCOGramian* g, const double* x0, const double* xf);
double lco_gramian_output_energy_obsv(const LCOGramian* g, const double* x0);
double lco_gramian_reciprocal_condition(const LCOGramian* g);
int lco_gramian_effective_rank(const LCOGramian* g, double tol);
