#ifndef LQR_OUTPUT_H
#define LQR_OUTPUT_H

#include "lqr_core.h"
#include "lqr_types.h"
#include <stdbool.h>

/* ==============================================================
 * lqr_output.h - LQG, LTR, Output Feedback & Robust LQR
 *
 * Extends basic LQR to practical control architectures:
 *
 * LQG (Linear Quadratic Gaussian):
 *   Combines LQR state feedback with Kalman filter state estimation.
 *   Separation principle: optimal control = optimal estimate feedback.
 *
 * LTR (Loop Transfer Recovery):
 *   Recovers LQR robustness (60 deg phase / 6 dB gain margin) at
 *   either plant input (LTRi) or output (LTRo) via filter tuning.
 *
 * Output Feedback:
 *   Static output feedback K: u = -K*y
 *   Requires solving coupled Lyapunov equations.
 *
 * H2 Optimal Control:
 *   Minimizes H2 norm of closed-loop transfer function.
 *   Equivalent to LQR with cross-weighting when Q = C'*C.
 *
 * References:
 *   Doyle & Stein (1981) "Multivariable feedback design: concepts
 *     for a classical/modern synthesis" (LTR)
 *   Kwakernaak & Sivan (1972) Linear Optimal Control Systems
 *   Zhou, Doyle & Glover (1996) Robust and Optimal Control
 *   Anderson & Moore (1989) Optimal Control: Linear Quadratic Methods
 * ============================================================== */

/* --- LQG Controller --- */
typedef struct {
    LQR_System* sys;           /* original plant */
    LQR_Matrix* K_lqr;         /* LQR state feedback gain */
    LQR_Matrix* L_kalman;      /* Kalman filter observer gain */
    LQR_Matrix* A_cl;          /* closed-loop A matrix (2n x 2n) */
    double* x_hat;             /* estimated state (n) */
    double* u_opt;             /* optimal control input (m) */
    bool is_separated;         /* whether separation principle holds */
    double h2_cost;            /* closed-loop H2 norm */
    double stability_margin;   /* minimum singular value of return difference */
} LQR_LQG;

/* --- LTR Design --- */
typedef enum { LQR_LTR_INPUT = 0, LQR_LTR_OUTPUT = 1 } LQR_LTRType;

typedef struct {
    LQR_Matrix* K_recovered;   /* recovered controller gain */
    LQR_Matrix* L_filter;      /* observer gain achieving recovery */
    double recovery_error;     /* ||T_LTR - T_target||_inf error */
    double phase_margin;       /* recovered phase margin (degrees) */
    double gain_margin;        /* recovered gain margin (dB) */
    bool recovery_achieved;
} LQR_LTR;

/* --- Output Feedback --- */
typedef struct {
    LQR_Matrix* K_output;      /* static output feedback gain (m x p) */
    LQR_Matrix* P;             /* Lyapunov solution */
    double closed_loop_cost;   /* trace(P*Q) */
    bool converged;
    int iterations;
} LQR_OutputFeedback;

/* --- H2 Control --- */
typedef struct {
    LQR_Matrix* K_h2;          /* H2 optimal state feedback */
    LQR_Matrix* X;             /* Riccati solution */
    double optimal_cost;       /* J = trace(B'*X*B) */
    bool is_stabilizing;
} LQR_H2Control;

/* ==============================================================
 * LQG Design
 * ============================================================== */

/* Full LQG: LQR + Kalman filter.
 * Process noise covariance Q_w, measurement noise covariance R_v.
 *
 * Algorithm:
 *   1. Solve CARE for LQR: K_lqr = inv(R)*B'*P
 *   2. Solve FARE for Kalman: L = Y*C'*inv(V), A*Y+Y*A'+W - Y*C'*inv(V)*C*Y = 0
 *   3. Compensator: dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat)
 *                   u = -K_lqr * x_hat
 */
LQR_LQG* lqr_lqg_design(const LQR_System* sys, const LQR_Matrix* Q_w,
                         const LQR_Matrix* R_v, const LQR_Matrix* Q_lqr,
                         const LQR_Matrix* R_lqr);
void lqg_free(LQR_LQG* lqg);

/* LQG closed-loop transfer function evaluation */
double lqg_singular_value_bode(const LQR_LQG* lqg, double omega);
double lqg_h2_cost(const LQR_LQG* lqg);
double lqg_stability_radius(const LQR_LQG* lqg);

/* ==============================================================
 * Loop Transfer Recovery (LTR)
 *
 * At plant INPUT (LTRi): recover LQR return ratio at plant input.
 *   Tune Kalman filter by setting Q_w = B*B' + q^2*B*V*B'
 *   As q -> infinity, T_{LQG}(s) -> T_{LQR}(s) at input.
 *
 * At plant OUTPUT (LTRo): recover LQR return ratio at plant output.
 *   Tune LQR by setting Q = C'*C + rho^2*C'*W*C
 *   As rho -> infinity, T_{LQG}(s) -> T_{LQR}(s) at output.
 * ============================================================== */

LQR_LTR* lqr_ltr_input(const LQR_System* sys, double q_factor,
                        const LQR_Matrix* Q_lqr, const LQR_Matrix* R_lqr);
LQR_LTR* lqr_ltr_output(const LQR_System* sys, double rho,
                         const LQR_Matrix* W, const LQR_Matrix* V);
void ltr_free(LQR_LTR* ltr);

/* ==============================================================
 * Static Output Feedback
 *
 * Find K such that u = -K*y stabilizes (A - B*K*C) and minimizes
 * J = trace(P*Q) where P solves (A-BKC)'*P + P*(A-BKC) + K'*R*K*C'*C = 0.
 *
 * Iterative algorithm (Lewis & Syrmos, 1995):
 *   1. Initialize K_0 (stabilizing)
 *   2. Solve Lyapunov for P_k
 *   3. Update K_{k+1} = inv(R)*B'*P_k*C'*inv(C*C')
 *   4. Repeat until convergence
 * ============================================================== */

LQR_OutputFeedback* lqr_output_feedback(const LQR_System* sys,
                                         const LQR_Matrix* Q,
                                         const LQR_Matrix* R,
                                         int max_iter, double tol);
void lqr_output_feedback_free(LQR_OutputFeedback* of);

/* ==============================================================
 * Robust LQR with guaranteed margins
 *
 * Classical LQR guarantees:
 *   - Gain margin: (1/2, infinity) i.e., at least 6 dB
 *   - Phase margin: at least 60 degrees
 *   - Infinite gain margin if R is diagonal
 *
 * These margins are at the plant INPUT. At OUTPUT, margins
 * are not guaranteed. LTR recovers them.
 * ============================================================== */

double lqr_gain_margin_guaranteed(const LQR_System* sys, const LQR_Matrix* K);
double lqr_phase_margin_guaranteed(const LQR_System* sys, const LQR_Matrix* K);
double lqr_return_difference_min_sv(const LQR_System* sys, const LQR_Matrix* K,
                                     double omega);

/* ==============================================================
 * H2 Optimal Control
 *
 * Minimize ||T_zw||_2 where z = [sqrt(Q)*x; sqrt(R)*u].
 * Equivalent to LQR: K_h2 = inv(R)*B'*X where X solves CARE.
 * ============================================================== */

LQR_H2Control* lqr_h2_optimal(const LQR_System* sys, const LQR_Matrix* Q,
                               const LQR_Matrix* R);
void lqr_h2_free(LQR_H2Control* h2);

/* ==============================================================
 * LQR with Integral Action (LQI)
 *
 * Augment state with integral of output error: xi = integral(y - r)
 * Augmented system: [x_dot; xi_dot] = [A 0; C 0]*[x; xi] + [B; 0]*u
 * LQR on augmented system provides zero steady-state error.
 * ============================================================== */

LQR_LQG* lqr_lqi_design(const LQR_System* sys, const LQR_Matrix* Q,
                         const LQR_Matrix* R, const LQR_Matrix* Qi);

/* ==============================================================
 * Frequency-Weighted LQR
 *
 * Minimize J = integral(w'*Q*w + u'*R*u) dt where
 * w = W_f(s)*z, i.e., frequency-dependent state weighting.
 * ============================================================== */

LQR_H2Control* lqr_frequency_weighted(const LQR_System* sys,
                                       const LQR_Matrix* Q,
                                       const LQR_Matrix* R,
                                       double weight_freq, double weight_bandwidth);

#endif
