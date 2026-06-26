#ifndef LCO_DECOMPOSITION_H
#define LCO_DECOMPOSITION_H
#include "lco_core.h"

/* Kalman Decomposition (Kalman, 1962)
 * Structural decomposition into 4 subsystems:
 *   S1: controllable + observable    (minimal realization)
 *   S2: controllable + unobservable
 *   S3: uncontrollable + observable
 *   S4: uncontrollable + unobservable */

typedef struct {
    LCOSystem* S1;     /* Minimal realization (n1 states) */
    LCOSystem* S2;     /* Controllable, unobservable (n2) */
    LCOSystem* S3;     /* Uncontrollable, observable (n3) */
    LCOSystem* S4;     /* Uncontrollable, unobservable (n4) */
    int n1, n2, n3, n4; /* Dimensions of each subsystem */
    LCOMatrix* T;      /* Transformation matrix */
    bool is_minimal;   /* True if n2 = n3 = n4 = 0 */
    int minimal_order; /* n1 */
} LCOKalmanDecomp;

LCOKalmanDecomp* lco_kalman_decompose(const LCOSystem* sys);
void lco_kalman_free(LCOKalmanDecomp* kd);

/* Minimal realization extraction */
LCOSystem* lco_minimal_realization(const LCOSystem* sys);
int lco_minimal_order(const LCOSystem* sys);

/* McMillan degree */
int lco_mcmillan_degree(const LCOSystem* sys);

/* Structural properties */
bool lco_is_minimal(const LCOSystem* sys);  /* ctrb + obsv */
bool lco_is_irreducible(const LCOSystem* sys);

/* Subsystem extraction */
int lco_decomp_dim_ctrb_obsv(const LCOKalmanDecomp* kd);
int lco_decomp_dim_ctrb_unobsv(const LCOKalmanDecomp* kd);
int lco_decomp_dim_unctrb_obsv(const LCOKalmanDecomp* kd);
int lco_decomp_dim_unctrb_unobsv(const LCOKalmanDecomp* kd);

void lco_kalman_print(const LCOKalmanDecomp* kd);
#endif

LCOMatrix* lco_kalman_transform(const LCOSystem* sys);
LCOSystem* lco_kalman_transform_apply(const LCOSystem* sys);
int lco_decomp_order(const LCOKalmanDecomp* kd);
bool lco_decomp_is_consistent(const LCOKalmanDecomp* kd);

typedef struct { int* staircase_indices; int n_steps; bool is_controllable; } LCOStaircase;
LCOStaircase* lco_staircase_ctrb(const LCOSystem* sys);
void lco_staircase_free(LCOStaircase* sc);
void lco_staircase_print(const LCOStaircase* sc);

LCOMatrix* lco_rosenbrock_matrix(const LCOSystem* sys);
int lco_rosenbrock_rank(const LCOSystem* sys);
bool lco_is_degenerate(const LCOSystem* sys);
bool lco_has_transmission_zeros(const LCOSystem* sys);
int lco_count_invariant_zeros(const LCOSystem* sys);
