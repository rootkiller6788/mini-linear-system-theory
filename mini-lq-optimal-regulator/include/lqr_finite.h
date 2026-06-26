#ifndef LQR_FINITE_H
#define LQR_FINITE_H

#include "lqr_types.h"

/* =================================================================
 * Finite Horizon LQR — Time-Varying Riccati Equation
 *
 * -dP/dt = A'P + PA - PBR^{-1}B'P + Q,  P(T) = S
 *
 * Solved backward in time from t=T to t=0 using RK4 integration.
 * The optimal control is time-varying: u(t) = -K(t)x(t)
 * where K(t) = R^{-1} B' P(t)
 *
 * Dependencies: lqr_types.h
 * Companion:    src/lqr_finite.c
 * ================================================================= */

/* ── Finite Horizon Solver ── */
FiniteHorizonLQR* lqr_finite_solve(const LQRProblem* prob, double dt);
FiniteHorizonLQR* lqr_finite_solve_adaptive(const LQRProblem* prob);

/* ── Trajectory Access ── */
void lqr_finite_get_P_at(const FiniteHorizonLQR* fh, double t, double* P_out);
void lqr_finite_get_K_at(const FiniteHorizonLQR* fh, double t, double* K_out);
int  lqr_finite_get_index(const FiniteHorizonLQR* fh, double t);

/* ── Riccati ODE Right-Hand Side ──
 * Evaluates dP/dt at current P: 
 *   - (A'P + PA - PBR^{-1}B'P + Q)  (negative since backward integration) */
void lqr_riccati_ode_rhs(const double* P_flat, const LQRProblem* prob,
                            double* dP_flat);

/* ── Simulation with Time-Varying Gain ──
 * Forward simulates: dx/dt = (A - BK(t))x, x(0) = x0
 * using the pre-computed K(t) trajectory. */
double lqr_finite_simulate(const FiniteHorizonLQR* fh,
                              const double* x0, double* x_traj, double* u_traj,
                              int max_steps, double* cost_out);

/* ── Lifecycle ── */
void lqr_finite_free(FiniteHorizonLQR* fh);
void lqr_finite_print(const FiniteHorizonLQR* fh);

/* ── Convergence to Infinite Horizon ──
 * As T -> inf, P(0) -> P_inf (the ARE solution).
 * This function compares the finite and infinite solutions. */
double lqr_finite_infinite_gap(const FiniteHorizonLQR* fh,
                                  const LQRMatrix* P_inf);

#endif /* LQR_FINITE_H */
