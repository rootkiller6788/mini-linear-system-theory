#ifndef DISTURBANCE_OBSERVER_H
#define DISTURBANCE_OBSERVER_H
#include "gst_core.h"
#include <stdbool.h>
/* Disturbance observer: estimates external disturbances
   dx/dt = A*x + B*(u + d), d is unknown disturbance
   Estimates d and compensates in control */

typedef struct {
    Matrix* L; Matrix* B_pinv; Vector* d_hat; Vector* x_hat;
    Vector* z; StateSpace* ss; double filter_gain; double bandwidth;
    int n, m; double dt;
} DisturbanceObserver;

DisturbanceObserver* dob_create(StateSpace* ss);
void dob_free(DisturbanceObserver* dob);
int dob_design(DisturbanceObserver* dob, double bandwidth);
void dob_update(DisturbanceObserver* dob, const Vector* u, const Vector* y);
Vector* dob_get_disturbance(const DisturbanceObserver* dob);
Vector* dob_get_state(const DisturbanceObserver* dob);
Vector* dob_compensate(const DisturbanceObserver* dob, const Vector* u);
double dob_disturbance_norm(const DisturbanceObserver* dob);
bool dob_is_accurate(const DisturbanceObserver* dob, double tol);
void dob_reset(DisturbanceObserver* dob);
void dob_print(const DisturbanceObserver* dob);
#endif