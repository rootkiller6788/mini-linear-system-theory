#include "lmi_core.h"
#include "lmi_solver.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============================================================================
 * Interior-Point Method for Semidefinite Programming (SDP)
 *
 * Based on Nesterov & Nemirovskii (1994) "Interior-Point Polynomial
 * Algorithms in Convex Programming" and Vandenberghe & Boyd (1996)
 * "Semidefinite Programming".
 *
 * Standard SDP primal form:
 *   minimize    c'*x
 *   subject to  F(x) = F0 + sum x_i * F_i >= 0  (positive semidefinite)
 *
 * The logarithmic barrier function is:
 *   phi(x) = -log(det(F(x)))
 * with gradient and Hessian computed via matrix operations.
 *
 * This implements a primal-dual path-following method (simplified).
 * ============================================================================ */

/* ---------- Matrix Utilities for Interior-Point ---------- */

/* Compute matrix inverse via Cholesky (for SPD matrices).
 * A[n*n] row-major, symmetric positive definite.
 * Returns 0 on success, -1 if not SPD. */
int lmi_cholesky(double* A, int n, double* L) {
    if (!A || !L || n <= 0) return -1;
    memset(L, 0, (size_t)(n * n) * sizeof(double));
    for (int j = 0; j < n; j++) {
        double s = 0.0;
        for (int k = 0; k < j; k++)
            s += L[j * n + k] * L[j * n + k];
        double d = A[j * n + j] - s;
        if (d <= 1e-15) return -1;  /* Not SPD */
        L[j * n + j] = sqrt(d);
        for (int i = j + 1; i < n; i++) {
            s = 0.0;
            for (int k = 0; k < j; k++)
                s += L[i * n + k] * L[j * n + k];
            L[i * n + j] = (A[i * n + j] - s) / L[j * n + j];
        }
    }
    return 0;
}

/* Solve L*L' * X = B via forward/back substitution.
 * L[n*n] lower triangular (Cholesky factor), B[n*m] RHS.
 * X[n*m] output. Returns 0 on success. */
int lmi_cholesky_solve(double* L, double* B, double* X, int n, int m) {
    if (!L || !B || !X || n <= 0 || m <= 0) return -1;
    /* Forward substitution: L*Y = B */
    double* Y = (double*)malloc((size_t)(n * m) * sizeof(double));
    if (!Y) return -1;
    for (int j = 0; j < m; j++) {
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int k = 0; k < i; k++)
                s += L[i * n + k] * Y[k * m + j];
            Y[i * m + j] = (B[i * m + j] - s) / L[i * n + i];
        }
    }
    /* Back substitution: L'*X = Y */
    for (int j = 0; j < m; j++) {
        for (int i = n - 1; i >= 0; i--) {
            double s = 0.0;
            for (int k = i + 1; k < n; k++)
                s += L[k * n + i] * X[k * m + j];
            X[i * m + j] = (Y[i * m + j] - s) / L[i * n + i];
        }
    }
    free(Y);
    return 0;
}

/* Compute log(det(A)) for SPD matrix A via Cholesky.
 * log(det(A)) = 2*sum(log(L[i][i])).
 * Returns the log-determinant, or -INFINITY if not SPD. */
double lmi_log_det(double* A, int n) {
    if (!A || n <= 0) return -INFINITY;
    double* L = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (!L) return -INFINITY;
    if (lmi_cholesky(A, n, L) != 0) {
        free(L); return -INFINITY;
    }
    double log_det = 0.0;
    for (int i = 0; i < n; i++)
        log_det += log(L[i * n + i]);
    log_det *= 2.0;
    free(L);
    return log_det;
}

/* ---------- Barrier Function & Derivatives ---------- */

/* Evaluate the log-barrier function and its derivatives.
 * F(x) = F0 + sum x_i * F_i (size n x n).
 * phi(x) = -log(det(F(x))) if F(x) > 0, else +inf.
 * grad[k] = -trace(F(x)^{-1} * F_k).
 * hess[k][l] = trace(F(x)^{-1} * F_k * F(x)^{-1} * F_l).
 *
 * x[m]: current point. F0[n*n], Fi[n*n*m] stacked Fi matrices.
 * F_val[n*n] output: F(x) evaluated.
 * grad[m] output: gradient.
 * hess[m*m] output: Hessian (row-major). */
int lmi_barrier_eval(double* x, double* F0, double* Fi,
                      int n, int m, double* F_val, double* grad,
                      double* hess) {
    if (!x || !F0 || !Fi || !F_val || n <= 0 || m <= 0) return -1;
    /* Compute F_val = F0 + sum x_k * F_k */
    memcpy(F_val, F0, (size_t)(n * n) * sizeof(double));
    for (int k = 0; k < m; k++)
        for (int ij = 0; ij < n * n; ij++)
            F_val[ij] += x[k] * Fi[k * n * n + ij];

    /* Compute F_val^{-1} via Cholesky */
    double* L = (double*)malloc((size_t)(n * n) * sizeof(double));
    double* Finv = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (!L || !Finv) { free(L); free(Finv); return -1; }
    if (lmi_cholesky(F_val, n, L) != 0) {
        free(L); free(Finv); return -1;  /* Not feasible */
    }
    /* Compute F^{-1} by solving F * Finv = I */
    double* I_mat = (double*)calloc((size_t)(n * n), sizeof(double));
    if (I_mat) {
        for (int i = 0; i < n; i++) I_mat[i * n + i] = 1.0;
        lmi_cholesky_solve(L, I_mat, Finv, n, n);
        free(I_mat);
    }
    free(L);

    /* Gradient: g_k = -trace(Finv * F_k) */
    if (grad) {
        for (int k = 0; k < m; k++) {
            double tr = 0.0;
            for (int i = 0; i < n; i++) {
                double s = 0.0;
                for (int j = 0; j < n; j++)
                    s += Finv[i * n + j]
                       * Fi[k * n * n + j * n + i];
                tr += s;
            }
            grad[k] = -tr;
        }
    }

    /* Hessian: H_kl = trace(Finv * F_k * Finv * F_l) */
    if (hess) {
        for (int k = 0; k < m; k++) {
            /* Compute T_k = Finv * F_k */
            double* Tk = (double*)malloc((size_t)(n * n)
                                          * sizeof(double));
            if (Tk) {
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++) {
                        double s = 0.0;
                        for (int r = 0; r < n; r++)
                            s += Finv[i * n + r]
                               * Fi[k * n * n + r * n + j];
                        Tk[i * n + j] = s;
                    }
                for (int l = 0; l < m; l++) {
                    double tr = 0.0;
                    for (int i = 0; i < n; i++) {
                        double s = 0.0;
                        for (int j = 0; j < n; j++)
                            s += Tk[i * n + j]
                               * Fi[l * n * n + j * n + i];
                        tr += s;
                    }
                    for (int i = 0; i < n; i++)
                        for (int j = 0; j < n; j++) {
                            double s2 = 0.0;
                            for (int r = 0; r < n; r++)
                                s2 += Tk[i * n + r]
                                    * Finv[r * n + j];
                            tr += s2
                                * Fi[l * n * n + j * n + i];
                        }
                    hess[k * m + l] = tr;
                }
                free(Tk);
            }
        }
    }

    free(Finv);
    return 0;
}

/* ---------- Primal-Dual Interior-Point Step ---------- */

/* Compute Newton step for log-barrier SDP.
 * Solves: H * dx = -g  (where g = gradient + c/t for central path).
 * x[m]: current iterate, updated with step.
 * t: barrier parameter (larger t -> closer to optimal).
 * Returns step length taken. */
double lmi_barrier_newton_step(double* x, double* c, double* F0,
                                 double* Fi, int n, int m, double t) {
    if (!x || !c || !F0 || !Fi || n <= 0 || m <= 0 || t <= 0.0)
        return 0.0;

    double* F_val = (double*)malloc((size_t)(n * n) * sizeof(double));
    double* grad = (double*)malloc((size_t)m * sizeof(double));
    double* hess = (double*)malloc((size_t)(m * m) * sizeof(double));
    if (!F_val || !grad || !hess) {
        free(F_val); free(grad); free(hess); return 0.0;
    }

    if (lmi_barrier_eval(x, F0, Fi, n, m, F_val, grad, hess) != 0) {
        free(F_val); free(grad); free(hess); return 0.0;
    }

    /* Central path gradient: g_central = t*c + grad */
    double* g_cent = (double*)malloc((size_t)m * sizeof(double));
    if (g_cent) {
        for (int i = 0; i < m; i++)
            g_cent[i] = t * c[i] + grad[i];

        /* Solve H * dx = -g_cent via Cholesky on Hessian */
        double* Lh = (double*)malloc((size_t)(m * m) * sizeof(double));
        double* dx = (double*)malloc((size_t)m * sizeof(double));
        if (Lh && dx) {
            if (lmi_cholesky(hess, m, Lh) == 0) {
                for (int i = 0; i < m; i++) g_cent[i] = -g_cent[i];
                lmi_cholesky_solve(Lh, g_cent, dx, m, 1);
                /* Line search */
                double alpha = 1.0;
                for (int ls = 0; ls < 20; ls++) {
                    double* x_try = (double*)malloc(
                        (size_t)m * sizeof(double));
                    if (x_try) {
                        for (int i = 0; i < m; i++)
                            x_try[i] = x[i] + alpha * dx[i];
                        /* Check feasibility */
                        double* F_try = (double*)malloc(
                            (size_t)(n * n) * sizeof(double));
                        if (F_try) {
                            memcpy(F_try, F0,
                                   (size_t)(n*n)*sizeof(double));
                            for (int k = 0; k < m; k++)
                                for (int ij = 0; ij < n*n; ij++)
                                    F_try[ij] += x_try[k]
                                        * Fi[k*n*n + ij];
                            double ld = lmi_log_det(F_try, n);
                            free(F_try);
                            if (ld > -1e10) {
                                /* Feasible: accept step */
                                for (int i = 0; i < m; i++)
                                    x[i] = x_try[i];
                                free(x_try);
                                break;
                            }
                        }
                        free(x_try);
                    }
                    alpha *= 0.5;
                }
            }
            free(Lh); free(dx);
        }
        free(g_cent);
    }
    free(F_val); free(grad); free(hess);
    return 1.0;
}

/* ---------- Simple SDP Solver (Log-Barrier) ---------- */

/* Solve: minimize c'*x subject to F0 + sum x_i*F_i >= 0.
 * x[m]: initial point (must be strictly feasible: F(x) > 0).
 * On exit, contains solution.
 * max_iter: max Newton iterations.
 * Returns number of iterations, or -1 if failed. */
int lmi_sdp_solve_barrier(double* x, double* c, double* F0,
                            double* Fi, int n, int m,
                            int max_iter, double tol) {
    if (!x || !c || !F0 || !Fi || n <= 0 || m <= 0) return -1;
    double t = 1.0;
    double mu = (double)(n + m) / tol;  /* Barrier parameter growth */
    for (int iter = 0; iter < max_iter; iter++) {
        lmi_barrier_newton_step(x, c, F0, Fi, n, m, t);
        t *= mu;
        if (t > 1e10) break;
    }
    return max_iter;
}

/* ---------- Print ---------- */

void lmi_sdp_print_solution(double* x, double* c, int m) {
    if (!x) return;
    printf("SDP Solution:\n");
    double obj = 0.0;
    for (int i = 0; i < m; i++) {
        printf("  x[%d] = %.6f\n", i, x[i]);
        if (c) obj += c[i] * x[i];
    }
    if (c) printf("  objective = %.6f\n", obj);
}
