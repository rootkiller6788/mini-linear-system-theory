#ifndef SSM_GRAMIAN_H
#define SSM_GRAMIAN_H

#include "ssm_core.h"
#include <stdbool.h>

/* ==============================================================
 * ssm_gramian.h - Lyapunov Equations, Gramians & Balanced Reduction
 *
 * The controllability gramian Wc and observability gramian Wo
 * are fundamental to model reduction and system analysis:
 *
 * Continuous-time Lyapunov:   A*Wc + Wc*A' + B*B' = 0
 *                             A'*Wo + Wo*A + C'*C = 0
 *
 * Balanced realization: T such that Wc_bar = Wo_bar = diag(sigma_i)
 *
 * References:
 *   Moore (1981) "Principal component analysis in linear systems"
 *   Laub et al. (1987) "Computation of system balancing transformations"
 *   Bartels & Stewart (1972) "Solution of AX + XB = C"
 *   Glover (1984) "All optimal Hankel-norm approximations"
 * ============================================================== */

typedef enum {
    SSM_GRAMIAN_CONTROLLABILITY = 0,
    SSM_GRAMIAN_OBSERVABILITY  = 1,
    SSM_GRAMIAN_CROSS          = 2
} SSM_GramianType;

typedef struct {
    SSM_Model* reduced;
    double* hankel_sv;
    int n_hsv;
    double error_bound;
    double relative_error;
    int reduced_order;
    bool is_stable;
} SSM_BalancedReduction;

/* Lyapunov: A*P + P*A' + Q = 0 (continuous) or A*P*A' - P + Q = 0 (discrete) */
SSM_Matrix* ssm_lyapunov_solve_full(const SSM_Matrix* A, const SSM_Matrix* Q, bool is_discrete);

/* Sylvester: A*X + X*B + C = 0 */
SSM_Matrix* ssm_sylvester_solve_full(const SSM_Matrix* A, const SSM_Matrix* B, const SSM_Matrix* C);

/* Gramians */
SSM_Matrix* ssm_gramian_controllability(const SSM_Model* sys);
SSM_Matrix* ssm_gramian_observability(const SSM_Model* sys);
SSM_Matrix* ssm_gramian_cross(const SSM_Model* sys);
SSM_Matrix* ssm_gramian_ctrb_finite(const SSM_Model* sys, double T, int N);
SSM_Matrix* ssm_gramian_obsv_finite(const SSM_Model* sys, double T, int N);
SSM_Matrix* ssm_gramian_ctrb_discrete(const SSM_Model* sys);
SSM_Matrix* ssm_gramian_obsv_discrete(const SSM_Model* sys);

/* Hankel Singular Values: sorted descending */
double* ssm_hankel_singular_values_full(const SSM_Model* sys, int* n);
double ssm_hankel_norm_full(const SSM_Model* sys);
double* ssm_hsv_from_gramians(const SSM_Matrix* Wc, const SSM_Matrix* Wo, int* n);

/* Balanced realization */
SSM_TransformResult* ssm_balanced_realization_full(const SSM_Model* sys);

/* Model order reduction */
SSM_BalancedReduction* ssm_balanced_truncation(const SSM_Model* sys, int r);
void ssm_balanced_reduction_free(SSM_BalancedReduction* br);
SSM_Model* ssm_modal_truncation(const SSM_Model* sys, int r, bool keep_fast);
SSM_Model* ssm_singular_perturbation_reduce(const SSM_Model* sys, int r);

/* System norms */
double ssm_h2_norm_full(const SSM_Model* sys);
double ssm_hinf_norm_bisection(const SSM_Model* sys, double tol);
double ssm_energy_to_peak_norm(const SSM_Model* sys);

/* Passivity */
bool ssm_is_strictly_positive_real(const SSM_Model* sys);
double ssm_passivity_index(const SSM_Model* sys);

/* Gramian-based measures */
double ssm_minimum_energy_2norm(const SSM_Model* sys, const double* xf);
double ssm_output_energy_2norm(const SSM_Model* sys, const double* x0);
double ssm_degree_of_controllability(const SSM_Model* sys);
double ssm_degree_of_observability(const SSM_Model* sys);

#endif
