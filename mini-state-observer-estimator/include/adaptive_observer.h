#ifndef ADAPTIVE_OBSERVER_H
#define ADAPTIVE_OBSERVER_H
#include "gst_core.h"
#include <stdbool.h>
/* Adaptive Observer: estimates unknown parameters jointly with states.
 * Augmented state [x; theta]. Uses gradient-based parameter adaptation.
 * Requires persistent excitation for parameter convergence.
 * Forgetting factor lambda in (0,1] handles time-varying parameters. */
typedef struct { Matrix* A_aug; Matrix* B_aug; Matrix* C_aug; Matrix* L; Matrix* P; Matrix* Gamma; Vector* x_hat; Vector* theta_hat; StateSpace* ss; int n_states; int n_params; int n_outputs; double adaptation_gain; double forgetting_factor; double* param_history; int hist_len; int hist_cap; } AdaptiveObserver;
AdaptiveObserver* adp_create(StateSpace* ss, int n_params);
void adp_free(AdaptiveObserver* ao);
void adp_set_gain(AdaptiveObserver* ao, double gain);
void adp_set_deadzone(AdaptiveObserver* ao, double deadzone);
void adp_set_forgetting_factor(AdaptiveObserver* ao, double lambda);
void adp_update(AdaptiveObserver* ao, const Vector* u, const Vector* y, double dt);
Vector* adp_get_state(const AdaptiveObserver* ao);
Vector* adp_get_parameters(const AdaptiveObserver* ao);
bool adp_has_converged(const AdaptiveObserver* ao, double tol);
bool adp_is_persistently_excited(const AdaptiveObserver* ao, double threshold);
void adp_reset(AdaptiveObserver* ao);
void adp_print(const AdaptiveObserver* ao);
#endif