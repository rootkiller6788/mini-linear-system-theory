#ifndef LMI_LYAPUNOV_H
#define LMI_LYAPUNOV_H
#include "lmi_core.h"

/* ===================================================================
 * Lyapunov LMIs for Stability Analysis
 *
 * Continuous-time: A'P + PA < 0,  P > 0  => A is Hurwitz
 * Discrete-time:   A'PA - P < 0, P > 0  => A is Schur stable
 *
 * The Lyapunov matrix P defines the quadratic Lyapunov function
 * V(x) = x'Px with Vdot(x) = x'(A'P + PA)x < 0.
 *
 * Decay rate alpha: A'P + PA + 2*alpha*P < 0
 *   => convergence rate >= alpha
 * =================================================================== */

typedef struct {
    Matrix*  A;
    int      n;
    Matrix*  P;
    double   lambda_min_P;
    double   lambda_max_P;
    double   lambda_min_Q;  /* Q = -(A'P + PA) */
    double   condition_number;
    bool     is_stable;
} LyapunovResult;

typedef struct {
    Matrix*  A;
    int      n;
    Matrix*  P;
    bool     is_schur_stable;
} DiscreteLyapunovResult;

LyapunovResult*         lyap_solve(Matrix* A);
void                    lyap_result_free(LyapunovResult* lr);
double                  lyap_decay_rate(Matrix* A, Matrix* P);
bool                    lyap_check_stability(Matrix* A);

DiscreteLyapunovResult* lyap_discrete_solve(Matrix* A);
void                    lyap_discrete_free(DiscreteLyapunovResult* dlr);

/* --- Lyapunov equation solvers --- */
Matrix*                 lyap_solve_equation(Matrix* A, Matrix* Q);
Matrix*                 lyap_solve_discrete_equation(Matrix* A, Matrix* Q);

#endif

double  lyap_function_value(Matrix* P, double* x);
double  lyap_derivative_value(Matrix* A, Matrix* P, double* x);
bool    lyap_is_discrete_stable(Matrix* A);
Matrix* lyap_solve_2x2_analytic(Matrix* A, Matrix* Q);
Matrix* lyap_solve_bartels_stewart(Matrix* A, Matrix* Q);
Matrix* lyap_solve_direct_lowdim(Matrix* A, Matrix* Q);

Matrix* lyap_solve_sign_function(Matrix* A, Matrix* Q);
double lyap_stability_margin(Matrix* A);
bool lyap_common_lyapunov(Matrix** A_list, int n_sys, int n);
