#ifndef SEPARATION_PRINCIPLE_H
#define SEPARATION_PRINCIPLE_H
#include "gst_core.h"
#include "luenberger_observer.h"

/* ==============================================================
 * Separation Principle
 *
 * For linear systems, the observer and state feedback controller
 * can be designed independently. The closed-loop eigenvalues are
 * the union of controller and observer eigenvalues.
 *
 * Combined system:
 *   dx/dt = A*x + B*u
 *   u = -K*x_hat  (estimated state feedback)
 *   dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat)
 *
 * Closed-loop dynamics [x; e]:
 *   [A-B*K    B*K    ] [x]
 *   [0        A-L*C  ] [e]
 * ============================================================== */

typedef struct {
    Matrix* A_cl;          /* closed-loop A matrix [2n x 2n] */
    Matrix* K;             /* state feedback gain */
    Matrix* L;             /* observer gain */
    Vector* x;             /* true state */
    Vector* x_hat;         /* estimated state */
    Vector* u;             /* control input */
    LuenbergerObserver* obs;
    int n_states;
    double dt;
} ObserverController;

/* API */
ObserverController* oc_create(StateSpace* ss, const Matrix* K);
void oc_free(ObserverController* oc);
void oc_set_observer(ObserverController* oc, LuenbergerObserver* obs);
void oc_update(ObserverController* oc, const Vector* y);
void oc_simulate(ObserverController* oc, const Vector* x0,
                  const Vector* x0_hat, const double* y_data,
                  int n_steps, double dt,
                  double* x_out, double* x_hat_out, double* u_out);
Matrix* oc_closed_loop_matrix(const ObserverController* oc);
bool oc_is_stable(const ObserverController* oc);
bool oc_separation_holds(const ObserverController* oc);
void oc_print(const ObserverController* oc);

#endif
