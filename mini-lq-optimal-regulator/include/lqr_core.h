#ifndef LQR_CORE_H
#define LQR_CORE_H

#include "lqr_types.h"
#include "lqr_riccati.h"
#include "lqr_gain.h"
#include "lqr_finite.h"
#include "lqr_analysis.h"
#include "lqr_discrete.h"

/* ── Mathematical Constants ── */
#define LQR_PI          3.14159265358979323846
#define LQR_E           2.71828182845904523536
#define LQR_EPSILON     1e-12
#define LQR_EPSILON_MED 1e-8
#define LQR_EPSILON_COARSE 1e-6

/* ── Solver Constants ── */
#define LQR_DEFAULT_MAX_ITER   100
#define LQR_DEFAULT_TOLERANCE  1e-10
#define LQR_DEFAULT_REGUL      1e-12
#define LQR_SCHUR_BLOCK_SIZE   64

/* ── LQR Guaranteed Robustness (Kalman, 1964) ── */
#define LQR_GAIN_MARGIN_LOWER    0.5
#define LQR_GAIN_MARGIN_UPPER    1000.0
#define LQR_PHASE_MARGIN_MIN     60.0
#define LQR_RETURN_DIFF_MIN      1.0

/* ── Stability Check Constants ── */
#define LQR_STABLE_EIG_MAX_REAL  (-1e-8)
#define LQR_CONDITION_MAX        1e10

/* ── Matrix Operation Constants ── */
#define LQR_MAX_DIM              200
#define LQR_DEFAULT_FREQ_POINTS  100
#define LQR_BANDWIDTH_TOL        3.0

/* ── Numerical Integration ── */
#define LQR_RK4_STEPS_DEFAULT    1000
#define LQR_ODE_DT_MIN           1e-6

#endif /* LQR_CORE_H */
