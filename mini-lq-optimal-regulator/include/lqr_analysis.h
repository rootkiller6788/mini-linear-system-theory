#ifndef LQR_ANALYSIS_H
#define LQR_ANALYSIS_H

#include "lqr_types.h"

/* =================================================================
 * LQR Analysis — Stability Margins, Frequency Response, Cost
 *
 * LQR has guaranteed robustness properties independent of the
 * choice of Q and R (Kalman, 1964):
 *   - Gain margin: (0.5, inf) — can tolerate 50% to infinite gain increase
 *   - Phase margin: at least 60 degrees
 *   - This is because the return difference satisfies:
 *     |I + K(jwI - A)^{-1}B| >= 1  for all w
 *
 * Dependencies: lqr_types.h
 * Companion:    src/lqr_analysis.c
 * ================================================================= */

/* ── Stability Margins ── */
LQRMargins* lqr_compute_margins(const LQRMatrix* A, const LQRMatrix* B,
                                   const LQRMatrix* K);
LQRMargins* lqr_margins_create(void);
void        lqr_margins_free(LQRMargins* m);
void        lqr_margins_print(const LQRMargins* m);

/* ── Frequency Response ── */
LQRFreqResponse* lqr_freq_response(const LQRMatrix* A, const LQRMatrix* B,
                                      const LQRMatrix* K, int n_points,
                                      double w_min, double w_max);
LQRFreqResponse* lqr_freq_response_create(int n_points);
void             lqr_freq_response_free(LQRFreqResponse* fr);
void             lqr_freq_response_print(const LQRFreqResponse* fr);

/* ── Cost Analysis ── */
double lqr_total_cost(const LQRSolution* sol, const LQRProblem* prob);
double lqr_state_cost(const LQRSolution* sol, const LQRProblem* prob);
double lqr_control_cost(const LQRSolution* sol, const LQRProblem* prob);
double lqr_cost_breakdown(const LQRSolution* sol, const LQRProblem* prob,
                             double* state_portion, double* control_portion);

/* ── Lyapunov Stability Certificate ──
 * For the closed-loop system A_cl = A - BK,
 * find V(x) = x'Px such that V_dot < 0.
 * P is the Riccati solution (certifies stability). */
bool   lqr_lyapunov_certificate(const LQRMatrix* A_cl, const LQRMatrix* P,
                                   const LQRMatrix* Q, const LQRMatrix* K,
                                   const LQRMatrix* R);
double lqr_decay_rate(const LQRMatrix* A_cl, const LQRMatrix* P,
                         const LQRMatrix* Q);

/* ── Pole Analysis ── */
void   lqr_compute_poles(const LQRMatrix* A_cl, double* reals, double* imags);
double lqr_dominant_pole(const LQRMatrix* A_cl);
double lqr_pole_sensitivity(const LQRMatrix* A, const LQRMatrix* B,
                               const LQRMatrix* Q, const LQRMatrix* R,
                               const LQRMatrix* P);

/* ── Comparison Utilities ── */
double lqr_compare_costs(const LQRSolution* sol1, const LQRSolution* sol2,
                            const LQRProblem* prob);
void   lqr_compare_weights(LQRProblem* prob, double q_scale, double r_scale);

#endif /* LQR_ANALYSIS_H */
