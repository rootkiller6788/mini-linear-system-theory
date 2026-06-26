#ifndef KD_GRAMIAN_H
#define KD_GRAMIAN_H
#include "kd_core.h"

/* ============================================================================
 * Gramian Analysis — Controllability and Observability Gramians
 *
 * Controllability Gramian: Wc = integral_0^inf exp(At)BB'exp(A't) dt
 *   Solution of Lyapunov equation: A*Wc + Wc*A' + BB' = 0
 *
 * Observability Gramian: Wo = integral_0^inf exp(A't)C'C exp(At) dt
 *   Solution of Lyapunov equation: A'*Wo + Wo*A + C'C = 0
 *
 * Gramians quantify "how much" controllability/observability the system has.
 *
 * Hankel singular values: sigma_i = sqrt(lambda_i(Wc * Wo))
 *   These are similarity-invariant and determine balanced realizations.
 * ============================================================================ */

/* Lyapunov equation solver: AX + XA' + Q = 0 */
KDMatrix* kd_lyapunov(KDMatrix* A, KDMatrix* Q);

/* Controllability Gramian: Wc = integral exp(At)BB'exp(A't) dt */
KDMatrix* kd_ctrb_gramian(KDSystem* sys);

/* Observability Gramian: Wo = integral exp(A't)C'C exp(At) dt */
KDMatrix* kd_obs_gramian(KDSystem* sys);

/* Gramian properties */
double kd_gramian_condition(KDMatrix* W);
double kd_gramian_trace(KDMatrix* W);
double kd_gramian_det(KDMatrix* W);
int kd_gramian_rank(KDMatrix* W, double tol);

/* Hankel singular values (for balanced realization) */
double* kd_hankel_singular_values(KDSystem* sys, int* n_sv);
void kd_hsv_free(double* hsv);

/* Balanced realization via Gramian balancing */
KDSystem* kd_balanced_realization(KDSystem* sys);

/* Model reduction via balanced truncation */
KDSystem* kd_balanced_truncation(KDSystem* sys, int r);
#endif
