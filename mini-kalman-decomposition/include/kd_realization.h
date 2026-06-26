#ifndef KD_REALIZATION_H
#define KD_REALIZATION_H

#include "kd_core.h"
#include <stdbool.h>

/* ==============================================================
 * kd_realization.h - System Realization from I/O Data
 *
 * Eigensystem Realization Algorithm (ERA):
 *   Juang & Pappa (1985) "An eigensystem realization algorithm
 *   for modal parameter identification and model reduction"
 *
 * Ho-Kalman realization:
 *   From Markov parameters (impulse response), construct a
 *   minimal state-space realization via Hankel matrix SVD.
 *
 * Subspace Identification (N4SID):
 *   Van Overschee & De Moor (1994) "N4SID: Subspace algorithms
 *   for the identification of combined deterministic-stochastic systems"
 *
 * References:
 *   Ho & Kalman (1966) "Effective construction of linear state-variable
 *     models from input/output data"
 *   Kung (1978) "A new identification and model reduction algorithm
 *     via singular value decomposition"
 * ============================================================== */

/* --- Realization from Markov parameters --- */
typedef struct {
    KDSystem* sys;           /* realized state-space system */
    double* hankel_sv;       /* singular values of Hankel matrix */
    int order;               /* identified system order */
    double fit_error;        /* ||G_data - G_model||_2 */
} KD_Realization;

/* --- ERA algorithm --- */
KD_Realization* kd_era_realize(const double* markov_params, int n_params,
                                 int n_outputs, int n_inputs, int desired_order);
void kd_realization_free(KD_Realization* r);

/* --- Ho-Kalman algorithm --- */
KD_Realization* kd_ho_kalman(const double* markov_params, int n_params,
                               int n_outputs, int n_inputs);
/* --- Minimum realization from Hankel matrix --- */
int kd_estimate_order_hankel(const double* markov_params, int n_params,
                               int n_outputs, int n_inputs, double tol);

/* --- Balanced realization of identified system --- */
KD_Realization* kd_balanced_realization_id(const double* markov_params,
                                             int n_params, int n_outputs,
                                             int n_inputs, int r);

/* --- Impulse response reconstruction --- */
double* kd_reconstruct_markov(const KDSystem* sys, int N);

/* --- Subspace identification (deterministic) --- */
KD_Realization* kd_subspace_id(const double* u, const double* y,
                                int n_samples, int n_inputs, int n_outputs,
                                int block_rows, int desired_order);

/* --- Prediction error --- */
double kd_prediction_error(const KDSystem* sys, const double* u,
                            const double* y, int n_samples);

/* --- Model validation metrics --- */
double kd_variance_accounted_for(const double* y_true, const double* y_pred, int n);
double kd_aic_criterion(double prediction_error, int n_params, int n_data);

#endif
