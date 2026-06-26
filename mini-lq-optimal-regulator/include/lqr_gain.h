#ifndef LQR_GAIN_H
#define LQR_GAIN_H

#include "lqr_types.h"

/* =================================================================
 * Optimal Gain Computation & Closed-Loop Analysis
 *
 * K = R^{-1} B' P  (optimal state feedback gain)
 * u = -Kx  (optimal control law)
 * A_cl = A - BK  (closed-loop dynamics)
 *
 * Dependencies: lqr_types.h
 * Companion:    src/lqr_gain.c
 * ================================================================= */

/* ── Gain Computation ── */
LQRMatrix* lqr_compute_gain(const LQRMatrix* R, const LQRMatrix* B,
                                const LQRMatrix* P);
LQRMatrix* lqr_compute_closed_loop(const LQRMatrix* A, const LQRMatrix* B,
                                      const LQRMatrix* K);

/* ── Optimal Cost ── */
double lqr_optimal_cost_infinite(const LQRMatrix* P, const double* x0, int n);
double lqr_optimal_cost_finite(const double* x_traj, const double* u_traj,
                                 int n_steps, const LQRProblem* prob);
double lqr_stage_cost(const double* x, const double* u, const LQRProblem* prob);

/* ── Eigenvalue Analysis ── */
bool   lqr_is_stable(const LQRMatrix* A_cl);
double lqr_spectral_abscissa(const LQRMatrix* A_cl);
double lqr_damping_ratio_min(const LQRMatrix* A_cl);
double lqr_settling_time_estimate(const LQRMatrix* A_cl);

/* ── Stabilizability & Detectability ──
 * (A, B) stabilizable: uncontrollable modes are stable
 * (A, Qhalf) detectable: unobservable modes from Q are stable
 * These are necessary and sufficient for LQR solution existence. */
bool lqr_is_stabilizable(const LQRMatrix* A, const LQRMatrix* B);
bool lqr_is_detectable(const LQRMatrix* A, const LQRMatrix* Q);

/* ── Riccati Solution Validation ── */
double lqr_riccati_residual(const LQRMatrix* A, const LQRMatrix* B,
                              const LQRMatrix* Q, const LQRMatrix* R,
                              const LQRMatrix* P);
bool   lqr_validate_solution(const LQRProblem* prob, const LQRSolution* sol);

/* ── LQR Return Difference ──
 * The LQR loop transfer recovery property:
 *   T(s) = I + K(sI-A)^{-1}B
 *   sigma_min(T(jw)) >= 1 for all w  (Kalman inequality)
 * This guarantees the robustness properties. */
LQRMatrix* lqr_return_difference(const LQRMatrix* A, const LQRMatrix* B,
                                     const LQRMatrix* K, double frequency);

#endif /* LQR_GAIN_H */
