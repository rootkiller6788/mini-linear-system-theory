#ifndef SLIDING_MODE_OBSERVER_H
#define SLIDING_MODE_OBSERVER_H
#include "gst_core.h"
#include <stdbool.h>
/* Sliding mode observer: uses discontinuous injection term
   dx_hat/dt = A*x_hat + B*u + L*sign(y - C*x_hat)
   Robust to bounded uncertainties and disturbances */

typedef struct {
    Matrix* L; Matrix* V; Vector* x_hat; StateSpace* ss;
    double sliding_gain; double boundary_layer; bool in_sliding_mode;
    double chattering_level; int n; double dt;
} SlidingModeObserver;

SlidingModeObserver* smo_create(StateSpace* ss);
void smo_free(SlidingModeObserver* smo);
int smo_design(SlidingModeObserver* smo, double gain, double boundary);
void smo_set_gain(SlidingModeObserver* smo, double gain);
void smo_update(SlidingModeObserver* smo, const Vector* u, const Vector* y);
bool smo_is_sliding(const SlidingModeObserver* smo);
double smo_estimation_error_bound(const SlidingModeObserver* smo);
void smo_reset(SlidingModeObserver* smo);
void smo_print(const SlidingModeObserver* smo);
#endif