#ifndef LCO_DISCRETE_H
#define LCO_DISCRETE_H
#include "lco_core.h"

/* Discrete-time controllability & observability
 * x[k+1] = A*x[k] + B*u[k], y[k] = C*x[k]
 * Controllable iff rank([B AB ... A^{n-1}B]) = n
 * Observable  iff rank([C; CA; ...; CA^{n-1}]) = n
 * Reachable iff controllable (discrete: reachability = controllability for invertible A)
 * Stabilizable iff uncontrollable modes have |lambda| < 1 */

typedef struct {
    LCOMatrix* ctrb_d; bool is_controllable, is_reachable, is_stabilizable;
    int rank, n_uncontrollable; int* uncontrollable_modes;
} LCODiscreteCtrb;

typedef struct {
    LCOMatrix* obsv_d; bool is_observable, is_detectable, is_reconstructible;
    int rank, n_unobservable; int* unobservable_modes;
} LCODiscreteObsv;

LCODiscreteCtrb* lco_dctrb_analyze(const LCOSystem* sys);
void lco_dctrb_free(LCODiscreteCtrb* d);
bool lco_dctrb_check(const LCOSystem* sys);
bool lco_dctrb_is_reachable(const LCOSystem* sys);
bool lco_dctrb_is_stabilizable(const LCOSystem* sys);
int  lco_dctrb_reachable_dimension(const LCOSystem* sys);

LCODiscreteObsv* lco_dobsv_analyze(const LCOSystem* sys);
void lco_dobsv_free(LCODiscreteObsv* d);
bool lco_dobsv_check(const LCOSystem* sys);
bool lco_dobsv_is_detectable(const LCOSystem* sys);
bool lco_dobsv_is_reconstructible(const LCOSystem* sys);

/* Discrete Lyapunov: A*Wc*A^T - Wc + B*B^T = 0 */
LCOMatrix* lco_dgramian_controllability(const LCOSystem* sys);
LCOMatrix* lco_dgramian_observability(const LCOSystem* sys);

/* Minimum energy control (deadbeat if possible) */
double lco_dctrb_min_energy(const LCOSystem* sys, const double* x0, const double* xf, int N);
int    lco_dctrb_deadbeat_steps(const LCOSystem* sys);

void lco_dctrb_print(const LCODiscreteCtrb* d);
void lco_dobsv_print(const LCODiscreteObsv* d);
#endif
bool lco_dctrb_to_zero_check(const LCOSystem* sys);
int lco_dctrb_steps_to_zero(const LCOSystem* sys, const double* x0);
double lco_dctrb_gramian_trace(const LCOSystem* sys);
double lco_dobsv_gramian_trace(const LCOSystem* sys);
double lco_dobsv_gramian_cond(const LCOSystem* sys);
LCOMatrix* lco_nstep_ctrb_matrix(const LCOSystem* sys, int N);
bool lco_nstep_ctrb_check(const LCOSystem* sys, int N);
int lco_minimum_ctrb_steps(const LCOSystem* sys);
bool lco_nstep_obsv_check(const LCOSystem* sys, int N);
bool lco_is_constructible(const LCOSystem* sys);
void lco_dctrb_print_full(const LCODiscreteCtrb* d);
void lco_dobsv_print_full(const LCODiscreteObsv* d);
