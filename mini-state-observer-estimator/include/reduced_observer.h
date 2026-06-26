#ifndef REDUCED_OBSERVER_H
#define REDUCED_OBSERVER_H
#include "gst_core.h"

/* ==============================================================
 * Reduced-Order Observer (Luenberger 1971)
 *
 * Estimates only the unmeasured states, reducing order from n
 * to (n-p) where p outputs are directly measured.
 *
 * Partition state: x = [x1; x2] where x2 = y (measured)
 * Estimate z = x1_hat + T*x2, then recover x1_hat = z - T*y
 * ============================================================== */

typedef struct {
    Matrix* T;              /* transformation matrix */
    Matrix* F;              /* reduced-order observer dynamics */
    Matrix* G;              /* input term */
    Matrix* H;              /* output correction term */
    Vector* z;              /* observer state */
    Vector* x1_hat;         /* estimate of unmeasured states */
    int n_total;            /* total system order */
    int n_measured;         /* number of measured outputs */
    int n_unmeasured;       /* order of reduced observer */
    StateSpace* ss;
} ReducedObserver;

/* API */
ReducedObserver* rob_create(StateSpace* ss);
void rob_free(ReducedObserver* rob);
int rob_design(ReducedObserver* rob, const double* desired_poles, int n_poles);
void rob_update(ReducedObserver* rob, const Vector* u, const Vector* y);
Vector* rob_get_full_estimate(const ReducedObserver* rob, const Vector* y);
Vector* rob_estimation_error(const ReducedObserver* rob,
                              const Vector* x_true, const Vector* y);
double rob_error_norm(const ReducedObserver* rob,
                       const Vector* x_true, const Vector* y);
bool rob_is_convergent(const ReducedObserver* rob);
void rob_print(const ReducedObserver* rob);

#endif
