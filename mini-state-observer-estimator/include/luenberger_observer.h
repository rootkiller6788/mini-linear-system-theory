#ifndef LUENBERGER_OBSERVER_H
#define LUENBERGER_OBSERVER_H
#include "gst_core.h"

/* ==============================================================
 * Luenberger Observer (1964, 1971)
 *
 * Full-order state observer for deterministic linear systems:
 *   dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat)
 *   Estimation error: e = x - x_hat
 *   Error dynamics: de/dt = (A - L*C)*e
 *
 * L is designed so (A - L*C) has desired eigenvalues,
 * typically faster than controller poles (2-10x faster).
 * ============================================================== */

typedef struct {
    Matrix* L;            /* observer gain matrix [n x p] */
    Matrix* A_minus_LC;   /* error dynamics matrix */
    Vector* x_hat;        /* estimated state */
    Vector* y_hat;        /* estimated output */
    StateSpace* ss;       /* original system */
    double dt;             /* time step for discrete-time update */
    bool is_continuous;
} LuenbergerObserver;

/* Design methods */
LuenbergerObserver* luenberger_create(StateSpace* ss);
void luenberger_free(LuenbergerObserver* obs);
int luenberger_design_pole_placement(LuenbergerObserver* obs,
                                      const double* desired_poles, int n_poles);
int luenberger_design_ackermann(LuenbergerObserver* obs, const double* desired_poles);
int luenberger_design_scalar(LuenbergerObserver* obs, double observer_speed);
Matrix* luenberger_compute_gain_dual(LuenbergerObserver* obs,
                                      const double* desired_poles);
void luenberger_set_gain(LuenbergerObserver* obs, const Matrix* L);

/* Simulation */
void luenberger_reset(LuenbergerObserver* obs);
void luenberger_update_continuous(LuenbergerObserver* obs,
                                   const Vector* u, const Vector* y, double dt);
void luenberger_update_discrete(LuenbergerObserver* obs,
                                 const Vector* u, const Vector* y);
void luenberger_simulate(LuenbergerObserver* obs, const Vector* x0_est,
                          const double* u_data, const double* y_data,
                          int n_steps, double dt);

/* Analysis */
Vector* luenberger_estimation_error(LuenbergerObserver* obs, const Vector* x_true);
double luenberger_error_norm(LuenbergerObserver* obs, const Vector* x_true);
bool luenberger_is_convergent(LuenbergerObserver* obs);
double luenberger_convergence_rate(LuenbergerObserver* obs);
void luenberger_print(LuenbergerObserver* obs);

#endif
