#ifndef KD_MINREAL_H
#define KD_MINREAL_H
#include "kd_core.h"

/* ============================================================================
 * Minimal Realization
 *
 * A realization (A,B,C,D) is minimal iff it is both controllable and observable.
 * The minimal realization is the CO subsystem of the Kalman decomposition.
 *
 * Minimal realization has the smallest state dimension among all realizations
 * with the same transfer function G(s) = C(sI-A)^{-1}B + D.
 *
 * McMillan degree = order of minimal realization = rank of Hankel matrix.
 * ============================================================================ */

/* Compute minimal realization via Kalman decomposition */
KDSystem* kd_minimal_realization(KDSystem* sys);

/* Compute McMillan degree (order of minimal realization) */
int kd_mcmillan_degree(KDSystem* sys);

/* Check if a realization is minimal */
bool kd_is_minimal(KDSystem* sys);

/* Pole-zero cancellation detection */
int kd_pole_zero_cancellations(KDSystem* sys);
double* kd_unobservable_poles(KDSystem* sys, int* n);
double* kd_uncontrollable_poles(KDSystem* sys, int* n);

/* Minimal realization from transfer function coefficients
 * (SISO only: num(s)/den(s) where den is monic) */
KDSystem* kd_realization_from_tf(double* num, int num_deg,
                                   double* den, int den_deg);

/* Compute transfer function numerator/denominator from state-space
 * (SISO only) */
void kd_tf_from_ss(KDSystem* sys, double** num, int* num_deg,
                    double** den, int* den_deg);

/* Markov parameters: h_k = C*A^(k-1)*B for k=1,2,... */
double* kd_markov_parameters(KDSystem* sys, int K);

/* Hankel matrix from Markov parameters */
KDMatrix* kd_hankel_matrix(double* h, int rows, int cols);

/* Ho-Kalman realization algorithm */
KDSystem* kd_ho_kalman_realization(double* h, int n_h, int n);
#endif
