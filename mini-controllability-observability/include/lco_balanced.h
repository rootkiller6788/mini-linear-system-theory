#ifndef LCO_BALANCED_H
#define LCO_BALANCED_H
#include "lco_gramian.h"

/* Balanced realization & model reduction
 * Balanced: Wc = Wo = diag(sigma1, sigma2, ..., sigma_n) */

typedef struct {
    LCOMatrix* A_bal, *B_bal, *C_bal;
    LCOMatrix* T;         /* Balancing transformation */
    double* hsv;          /* Hankel singular values */
    int n, r;             /* Original/reduced order */
    double error_bound;   /* 2*sum(sigma_{r+1}..sigma_n) */
} LCOBalancedRealization;

LCOBalancedRealization* lco_balanced_compute(const LCOSystem* sys);
void lco_balanced_free(LCOBalancedRealization* br);
LCOSystem* lco_balanced_truncate(const LCOSystem* sys, int r);
LCOSystem* lco_balanced_reduce(const LCOSystem* sys, double tol);
double lco_balanced_error_bound(const LCOBalancedRealization* br, int r);
int  lco_balanced_recommend_order(const LCOBalancedRealization* br, double tol);
void lco_balanced_print(const LCOBalancedRealization* br);

/* Output controllability: Can we drive y(t) to any value? */
LCOMatrix* lco_output_ctrb_matrix(const LCOSystem* sys);
bool lco_output_ctrb_check(const LCOSystem* sys);
int  lco_output_ctrb_rank(const LCOSystem* sys);

/* Functional observability: Can we estimate a linear functional of state? */
bool lco_functional_obsv_check(const LCOSystem* sys, const LCOMatrix* L);
#endif
void lco_balanced_svd_decompose(const LCOSystem* sys, double* sv, LCOMatrix** U, LCOMatrix** V);
double lco_balanced_hankel_norm(const LCOSystem* sys);
double lco_balanced_energy_ratio(const LCOSystem* sys, int r);
LCOMatrix* lco_rga_compute(const LCOSystem* sys);
double lco_rga_pairing_index(const LCOMatrix* RGA, int out, int inp);
bool lco_rga_recommends_diagonal(const LCOMatrix* RGA);
double lco_interaction_measure(const LCOSystem* sys, int loop);
double lco_niederlinski_index(const LCOSystem* sys);
bool lco_is_strictly_input_passive(const LCOSystem* sys);
bool lco_is_output_strictly_passive(const LCOSystem* sys);
bool lco_is_positive_real(const LCOSystem* sys);
