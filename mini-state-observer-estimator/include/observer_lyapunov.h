#ifndef OBSERVER_LYAPUNOV_H
#define OBSERVER_LYAPUNOV_H
#include "gst_core.h"
#include <stdbool.h>
/* Lyapunov-based observer: V(e) = e'*P*e, dV/dt < 0 ensures convergence.
   Solve A'*P + P*A = -Q for P, then L = P^(-1)*C' */

typedef struct {
    Matrix* P; Matrix* Q; Matrix* L; Matrix* A_minus_LC;
    Vector* x_hat; StateSpace* ss; bool converged;
    double lyapunov_decrease; double convergence_certificate;
} LyapunovObserver;

LyapunovObserver* lyap_create(StateSpace* ss);
void lyap_free(LyapunovObserver* lo);
int lyap_design(LyapunovObserver* lo, const Matrix* Q_desired);
int lyap_design_scalar(LyapunovObserver* lo, double q_diag);
void lyap_update(LyapunovObserver* lo, const Vector* u, const Vector* y, double dt);
double lyap_energy(const LyapunovObserver* lo, const Vector* e);
bool lyap_is_convergent(const LyapunovObserver* lo);
double lyap_convergence_rate(const LyapunovObserver* lo);
void lyap_print(const LyapunovObserver* lo);
#endif