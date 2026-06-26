#include "lqr_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

bool lqr_verify_solution_comprehensive(const LQRProblem* prob, const LQRSolution* sol, double tol) {
    if (!prob || !sol || !sol->P || !sol->K) return false;
    double residual = lqr_riccati_residual(prob->A, prob->B, prob->Q, prob->R, sol->P);
    bool residual_ok = residual < tol;
    bool symmetry_ok = lqr_matrix_is_symmetric(sol->P);
    bool pd_ok = lqr_matrix_is_positive_definite(sol->P);
    bool gain_ok = lqr_matrix_norm_frobenius(sol->K) < 1e6;
    bool cost_ok = sol->J_opt >= 0.0;
    return residual_ok && symmetry_ok && pd_ok && gain_ok && cost_ok;
}

void lqr_verify_print_report(const LQRProblem* prob, const LQRSolution* sol) {
    printf("=== LQR Verification Report ===\n");
    if (!prob || !sol) { printf("Invalid input\n"); return; }
    double residual = lqr_riccati_residual(prob->A, prob->B, prob->Q, prob->R, sol->P);
    printf("ARE residual:        %.2e\n", residual);
    printf("P symmetric:         %s\n", lqr_matrix_is_symmetric(sol->P) ? "YES" : "NO");
    printf("P positive definite: %s\n", lqr_matrix_is_positive_definite(sol->P) ? "YES" : "NO");
    printf("Gain norm:           %.4f\n", lqr_matrix_norm_frobenius(sol->K));
    printf("Optimal cost:        %.4f\n", sol->J_opt);
    printf("Converged:           %s (%d iterations)\n", sol->converged ? "YES" : "NO", sol->iterations);
    printf("Stabilizable:        %s\n", sol->stabilizable ? "YES" : "NO");
    printf("Detectable:          %s\n", sol->detectable ? "YES" : "NO");
    double trP = lqr_matrix_trace(sol->P);
    printf("Trace(P):            %.4f\n", trP);
    double condition = 0.0;
    if (sol->P->rows > 0) {
        double max_diag = sol->P->data[0], min_diag = sol->P->data[0];
        for (int i = 1; i < sol->P->rows; i++) {
            double d = sol->P->data[i*sol->P->cols+i];
            if (d > max_diag) max_diag = d;
            if (d < min_diag) min_diag = d;
        }
        condition = (min_diag > 1e-12) ? max_diag / min_diag : 1e10;
    }
    printf("Condition number:    %.2e\n", condition);
    bool comprehensive = lqr_verify_solution_comprehensive(prob, sol, 1e-4);
    printf("Comprehensive check: %s\n", comprehensive ? "PASSED" : "FAILED");
}

bool lqr_compare_solutions(const LQRSolution* s1, const LQRSolution* s2, double tol) {
    if (!s1 || !s2 || !s1->P || !s2->P) return false;
    double diff = 0.0;
    int n = s1->P->rows;
    for (int i = 0; i < n*n; i++) diff += (s1->P->data[i] - s2->P->data[i]) * (s1->P->data[i] - s2->P->data[i]);
    return sqrt(diff) < tol;
}

void lqr_verify_kalman_inequality(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K) {
    printf("Kalman Return Difference Test:\n");
    double min_sigma = 1e10;
    for (int k = 0; k < 10; k++) {
        double w = 0.1 * pow(10.0, (double)k);
        LQRMatrix* T = lqr_return_difference(A, B, K, w);
        if (T) { double sigma = lqr_matrix_svd_max(T, 20); if (sigma < min_sigma) min_sigma = sigma; lqr_matrix_free(T); }
    }
    printf("  min_w |I + K(jwI-A)^{-1}B| = %.4f\n", min_sigma);
    printf("  Kalman inequality: %s (must be >= 1.0)\n", min_sigma >= 1.0 - 1e-6 ? "SATISFIED" : "VIOLATED");
}

void lqr_verify_closed_loop_poles(const LQRMatrix* A_cl) {
    printf("Closed-loop poles:\n");
    if (!A_cl) return;
    int n = A_cl->rows;
    if (n == 1) {
        printf("  λ = %.4f\n", A_cl->data[0]);
        printf("  Stable: %s\n", A_cl->data[0] < 0 ? "YES" : "NO");
    } else if (n == 2) {
        double tr = A_cl->data[0] + A_cl->data[3];
        double det = A_cl->data[0]*A_cl->data[3] - A_cl->data[1]*A_cl->data[2];
        double disc = tr*tr - 4.0*det;
        if (disc >= 0) {
            double l1 = (tr + sqrt(disc)) / 2.0, l2 = (tr - sqrt(disc)) / 2.0;
            printf("  λ1 = %.4f  λ2 = %.4f (real)\n", l1, l2);
            printf("  Stable: %s\n", l1 < 0 && l2 < 0 ? "YES" : "NO");
            printf("  Damping: %.4f\n", -tr / (2.0 * sqrt(fabs(det))));
        } else {
            double re = tr / 2.0, im = sqrt(-disc) / 2.0;
            printf("  λ = %.4f ± %.4fi (complex)\n", re, im);
            printf("  Stable: %s\n", re < 0 ? "YES" : "NO");
            printf("  Damping: %.4f\n", -re / sqrt(re*re + im*im));
            printf("  Natural freq: %.4f rad/s\n", sqrt(re*re + im*im));
        }
    }
}

void lqr_verify_step_response(const LQRMatrix* A_cl, const LQRMatrix* B, double dt, int steps) {
    (void)A_cl; (void)B; (void)dt; (void)steps;
    printf("Step response simulation not implemented in this version.\n");
}

double lqr_verify_cost_accuracy(const LQRProblem* prob, const LQRSolution* sol) {
    if (!prob || !sol || !sol->P) return 0.0;
    double J_computed = sol->J_opt;
    double J_expected = 0.0;
    if (sol->P && prob->x0) {
        int n = prob->n;
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++)
            J_expected += prob->x0[i] * sol->P->data[i*n+j] * prob->x0[j];
    }
    return fabs(J_computed - J_expected) / fmax(fabs(J_expected), 1e-12);
}

int lqr_verify_run_all(const LQRProblem* prob, const LQRSolution* sol) {
    printf("========================================\n");
    printf("  LQR Comprehensive Verification\n");
    printf("========================================\n\n");
    lqr_verify_print_report(prob, sol);
    printf("\n");
    if (sol && sol->A_cl) lqr_verify_closed_loop_poles(sol->A_cl);
    printf("\n");
    if (prob && sol) lqr_verify_kalman_inequality(prob->A, prob->B, sol->K);
    printf("\n");
    double cost_err = lqr_verify_cost_accuracy(prob, sol);
    printf("Cost accuracy error: %.2e\n", cost_err);
    return cost_err < 1e-6 ? 0 : 1;
}
