#ifndef LQR_DISCRETE_H
#define LQR_DISCRETE_H
#include "lqr_types.h"

/* Discrete-time LQR: x_{k+1} = A x_k + B u_k
 * Minimize J = sum_{k=0}^{N-1} (x_k'Qx_k + u_k'Ru_k) + x_N'Sx_N
 * DARE: P = A'PA - A'PB(R + B'PB)^{-1}B'PA + Q
 * Optimal gain: K = (R + B'PB)^{-1}B'PA
 * u_k = -K x_k */

typedef struct {
    LQRMatrix* Ad; double dt;
    double J_opt; int iterations; bool converged;
} DiscreteLQR;

DiscreteLQR* lqr_discrete_solve(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* Q, const LQRMatrix* R, double dt, int max_iter, double tol);
void lqr_discrete_free(DiscreteLQR* dlqr);
LQRMatrix* lqr_discrete_gain(const DiscreteLQR* dlqr, const LQRMatrix* B, const LQRMatrix* R, const LQRMatrix* P);
LQRMatrix* lqr_c2d(const LQRMatrix* A, const LQRMatrix* B, double dt);
LQRMatrix* lqr_discrete_riccati(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* Q, const LQRMatrix* R, int max_iter, double tol);
bool lqr_discrete_is_stable(const LQRMatrix* Ad, const LQRMatrix* Kd);
double lqr_discrete_cost(const LQRMatrix* P, const double* x0, int n);
LQRMatrix* lqr_d2c_gain(const LQRMatrix* Kd, double dt);
void lqr_discrete_print(const DiscreteLQR* dlqr);

#endif
