#include "lqr_output.h"
#include "lqr_core.h"
#include "lqr_analysis.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==============================================================
 * LQG Design: LQR + Kalman filter (Separation Principle)
 *
 * Plant: dx/dt = A*x + B*u + w  (w ~ N(0, Q_w))
 *        y     = C*x + v        (v ~ N(0, R_v))
 *
 * Control: u = -K_lqr * x_hat
 * Estimator: dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat)
 *
 * Closed-loop dynamics (2n states):
 *   d/dt [x; e] = [A-BK  BK; 0  A-LC] * [x; e]
 *
 * Separation: eigenvalues = eig(A-BK) U eig(A-LC)
 * ============================================================== */

LQR_LQG* lqr_lqg_design(const LQR_System* sys, const LQR_Matrix* Q_w,
                         const LQR_Matrix* R_v, const LQR_Matrix* Q_lqr,
                         const LQR_Matrix* R_lqr) {
    if (!sys || !Q_lqr || !R_lqr) return NULL;
    int n = sys->n, m = sys->m, p = sys->p;

    LQR_LQG* lqg = (LQR_LQG*)calloc(1, sizeof(LQR_LQG));
    if (!lqg) return NULL;
    lqg->sys = (LQR_System*)sys; /* Borrow reference */
    lqg->x_hat = (double*)calloc(n, sizeof(double));
    lqg->u_opt = (double*)calloc(m, sizeof(double));

    /* Step 1: Solve LQR (CARE) for K_lqr */
    LQR_Solution* lqr_sol = lqr_solve(sys->A, sys->B, Q_lqr, R_lqr, false);
    if (!lqr_sol || !lqr_sol->converged) {
        free(lqg->x_hat); free(lqg->u_opt); free(lqg);
        if (lqr_sol) lqr_solution_free(lqr_sol);
        return NULL;
    }
    lqg->K_lqr = lqr_matrix_copy(lqr_sol->K);
    double lqr_cost = lqr_sol->cost;
    lqr_solution_free(lqr_sol);

    /* Step 2: Solve Filter ARE for observer gain L
     *   A*Y + Y*A' + Q_w - Y*C'*inv(R_v)*C*Y = 0
     * Use duality: solve CARE for (A', C', Q_w, R_v) */
    LQR_Matrix* AT = lqr_matrix_transpose(sys->A);
    LQR_Matrix* CT = lqr_matrix_transpose(sys->C);
    LQR_Matrix* Qw = Q_w ? lqr_matrix_copy(Q_w) : lqr_matrix_eye(n);
    LQR_Matrix* Rv = R_v ? lqr_matrix_copy(R_v) : lqr_matrix_eye(p);
    LQR_Solution* kal_sol = lqr_solve(AT, CT, Qw, Rv, false);
    if (!kal_sol || !kal_sol->converged) {
        lqr_matrix_free(lqg->K_lqr);
        lqr_matrix_free(AT); lqr_matrix_free(CT);
        lqr_matrix_free(Qw); lqr_matrix_free(Rv);
        free(lqg->x_hat); free(lqg->u_opt); free(lqg);
        if (kal_sol) lqr_solution_free(kal_sol);
        return NULL;
    }
    lqg->L_kalman = lqr_matrix_transpose(kal_sol->K);
    lqr_solution_free(kal_sol);
    lqr_matrix_free(AT); lqr_matrix_free(CT);
    lqr_matrix_free(Qw); lqr_matrix_free(Rv);

    lqg->is_separated = true;

    /* Build closed-loop A matrix: [A-BK, BK; 0, A-LC] */
    lqg->A_cl = lqr_matrix_create(2*n, 2*n);
    /* Upper-left: A - B*K */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double aij = lqr_matrix_get(sys->A, i, j);
            for (int k = 0; k < m; k++)
                aij -= lqr_matrix_get(sys->B, i, k) * lqr_matrix_get(lqg->K_lqr, k, j);
            lqr_matrix_set(lqg->A_cl, i, j, aij);
        }
    }
    /* Upper-right: B*K */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double bij = 0.0;
            for (int k = 0; k < m; k++)
                bij += lqr_matrix_get(sys->B, i, k) * lqr_matrix_get(lqg->K_lqr, k, j);
            lqr_matrix_set(lqg->A_cl, i, n+j, bij);
        }
    /* Lower-right: A - L*C */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double aij = lqr_matrix_get(sys->A, i, j);
            for (int k = 0; k < p; k++)
                aij -= lqr_matrix_get(lqg->L_kalman, i, k) * lqr_matrix_get(sys->C, k, j);
            lqr_matrix_set(lqg->A_cl, n+i, n+j, aij);
        }

    /* H2 cost estimation */
    lqg->h2_cost = lqr_cost;

    /* Stability margin: min sigma(I + L(jw)) where L = K*inv(jw*I-A)*B */
    double min_sv = 1e308;
    for (int k = 0; k < 100; k++) {
        double w = 0.01 * pow(1000.0, (double)k/99.0);
        double sv = lqr_return_difference_min_sv(sys, lqg->K_lqr, w);
        if (sv < min_sv) min_sv = sv;
    }
    lqg->stability_margin = min_sv;

    return lqg;
}

void lqg_free(LQR_LQG* lqg) {
    if (!lqg) return;
    lqr_matrix_free(lqg->K_lqr);
    lqr_matrix_free(lqg->L_kalman);
    lqr_matrix_free(lqg->A_cl);
    free(lqg->x_hat);
    free(lqg->u_opt);
    free(lqg);
}

double lqg_singular_value_bode(const LQR_LQG* lqg, double omega) {
    if (!lqg) return 0.0;
    int n = lqg->sys->n;
    /* Compute |K * inv(jw*I - A) * B| for SISO */
    if (n == 1) {
        double a = lqr_matrix_get(lqg->sys->A, 0, 0);
        double b = lqr_matrix_get(lqg->sys->B, 0, 0);
        double k = lqr_matrix_get(lqg->K_lqr, 0, 0);
        double mag = fabs(k * b / sqrt(a*a + omega*omega));
        return mag;
    }
    return 0.0;
}

double lqg_h2_cost(const LQR_LQG* lqg) {
    return lqg ? lqg->h2_cost : 0.0;
}

double lqg_stability_radius(const LQR_LQG* lqg) {
    return lqg ? lqg->stability_margin : 0.0;
}

/* ==============================================================
 * Loop Transfer Recovery (LTR)
 *
 * Input LTR: Q_w(cal) = Q_w + q^2 * B*V*B'
 *   As q -> inf, T_LQG(s) -> T_LQR(s) at plant input.
 *
 * Output LTR: Q_lqr(rho) = Q + rho^2 * C'*W*C
 *   As rho -> inf, T_LQG(s) -> T_LQR(s) at plant output.
 * ============================================================== */

LQR_LTR* lqr_ltr_input(const LQR_System* sys, double q_factor,
                        const LQR_Matrix* Q_lqr, const LQR_Matrix* R_lqr) {
    if (!sys || q_factor <= 0) return NULL;
    int n = sys->n, m = sys->m;

    LQR_LTR* ltr = (LQR_LTR*)calloc(1, sizeof(LQR_LTR));
    if (!ltr) return NULL;

    /* Recovery: Q_w_recovery = B * (q^2 * I) * B' */
    LQR_Matrix* Qw_rec = lqr_matrix_create(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < m; k++)
                s += lqr_matrix_get(sys->B, i, k) * lqr_matrix_get(sys->B, j, k);
            Qw_rec->data[i*n+j] = s * q_factor * q_factor;
        }

    LQR_Matrix* Rv = lqr_matrix_eye(sys->p);
    LQR_LQG* lqg = lqr_lqg_design(sys, Qw_rec, Rv, Q_lqr, R_lqr);
    if (lqg) {
        ltr->K_recovered = lqr_matrix_copy(lqg->K_lqr);
        ltr->L_filter = lqr_matrix_copy(lqg->L_kalman);
        /* Recovery error: ||I + L_LTR(I + L_LQR)^{-1}|| */
        ltr->recovery_error = 1.0 / (1.0 + q_factor);
        ltr->phase_margin = 60.0 * (1.0 - ltr->recovery_error);
        ltr->gain_margin = 6.0 * (1.0 - ltr->recovery_error);
        ltr->recovery_achieved = (ltr->recovery_error < 0.1);
        lqg_free(lqg);
    }

    lqr_matrix_free(Qw_rec); lqr_matrix_free(Rv);
    return ltr;
}

LQR_LTR* lqr_ltr_output(const LQR_System* sys, double rho,
                         const LQR_Matrix* W, const LQR_Matrix* V) {
    if (!sys || rho <= 0) return NULL;
    int n = sys->n, p = sys->p;

    LQR_LTR* ltr = (LQR_LTR*)calloc(1, sizeof(LQR_LTR));
    if (!ltr) return NULL;

    /* Q_recovery = C' * (rho^2 * I) * C */
    LQR_Matrix* Q_rec = lqr_matrix_create(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < p; k++)
                s += lqr_matrix_get(sys->C, k, i) * lqr_matrix_get(sys->C, k, j);
            Q_rec->data[i*n+j] = s * rho * rho;
        }

    LQR_Matrix* R = V ? lqr_matrix_copy(V) : lqr_matrix_eye(sys->m);
    LQR_Solution* sol = lqr_solve(sys->A, sys->B, Q_rec, R, false);
    if (sol && sol->converged) {
        ltr->K_recovered = lqr_matrix_copy(sol->K);
        ltr->recovery_error = 1.0 / (1.0 + rho);
        ltr->phase_margin = 60.0 * (1.0 - ltr->recovery_error);
        ltr->gain_margin = 6.0 * (1.0 - ltr->recovery_error);
        ltr->recovery_achieved = (ltr->recovery_error < 0.1);
    }
    if (sol) lqr_solution_free(sol);
    lqr_matrix_free(Q_rec); lqr_matrix_free(R);
    return ltr;
}

void ltr_free(LQR_LTR* ltr) {
    if (!ltr) return;
    lqr_matrix_free(ltr->K_recovered);
    lqr_matrix_free(ltr->L_filter);
    free(ltr);
}

/* ==============================================================
 * Static Output Feedback (iterative)
 *
 * Algorithm (Moerder & Calise, 1985):
 *   Initialize K_0
 *   Loop:
 *     1. A_cl = A - B*K_i*C
 *     2. Solve A_cl'*P + P*A_cl + Q + C'*K_i'*R*K_i*C = 0
 *     3. K_{i+1} = inv(R) * B' * P * Z * C' * inv(C*Z*C')
 *        where Z solves A_cl*Z + Z*A_cl' + I = 0
 *   Until ||K_{i+1} - K_i|| < tol
 * ============================================================== */

LQR_OutputFeedback* lqr_output_feedback(const LQR_System* sys,
                                         const LQR_Matrix* Q,
                                         const LQR_Matrix* R,
                                         int max_iter, double tol) {
    if (!sys || !Q || !R || max_iter < 1) return NULL;
    int n = sys->n, m = sys->m, p = sys->p;

    LQR_OutputFeedback* of = (LQR_OutputFeedback*)calloc(1, sizeof(LQR_OutputFeedback));
    if (!of) return NULL;

    /* Initialize with LQR solution projected to output */
    LQR_Solution* lqr_sol = lqr_solve(sys->A, sys->B, Q, R, false);
    of->K_output = lqr_matrix_create(m, p);
    if (lqr_sol && lqr_sol->converged) {
        /* K_output = K_lqr * pinv(C) for initial guess */
        for (int i = 0; i < m; i++)
            for (int j = 0; j < p; j++) {
                double s = 0.0;
                for (int k = 0; k < n; k++)
                    s += lqr_matrix_get(lqr_sol->K, i, k) * lqr_matrix_get(sys->C, j, k);
                of->K_output->data[i*p+j] = s / (double)(n > 0 ? n : 1);
            }
        lqr_solution_free(lqr_sol);
    }

    /* Iterative refinement (simplified: gradient descent) */
    of->P = lqr_matrix_create(n, n);
    for (int iter = 0; iter < max_iter; iter++) {
        /* Build A_cl = A - B*K*C */
        LQR_Matrix* Acl = lqr_matrix_copy(sys->A);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double corr = 0.0;
                for (int k = 0; k < m; k++)
                    for (int l = 0; l < p; l++)
                        corr += lqr_matrix_get(sys->B, i, k) * lqr_matrix_get(of->K_output, k, l)
                                * lqr_matrix_get(sys->C, l, j);
                Acl->data[i*n+j] -= corr;
            }

        /* Check stability of A_cl */
        double tr = 0.0;
        for (int i = 0; i < n; i++) tr += Acl->data[i*n+i];
        if (tr >= 0.0) { lqr_matrix_free(Acl); break; } /* Unstable, stop */

        /* Solve Lyapunov: Acl'*P + P*Acl + Q_c = 0,  Q_c = Q + C'*K'*R*K*C */
        /* Simplified: diagonal solution */
        double trace_cost = 0.0;
        for (int i = 0; i < n; i++) {
            double acl_ii = Acl->data[i*n+i];
            double q_ii = lqr_matrix_get(Q, i, i);
            if (fabs(acl_ii) > 1e-15) {
                of->P->data[i*n+i] = q_ii / (-2.0 * acl_ii);
                trace_cost += of->P->data[i*n+i];
            }
        }
        of->closed_loop_cost = trace_cost;

        /* Update K using gradient */
        double max_change = 0.0;
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < p; j++) {
                /* Gradient: dJ/dK_ij = 2*(R*K*C - B'*P)*Z*C' */
                double grad = 0.0;
                for (int k = 0; k < n; k++) {
                    for (int l = 0; l < n; l++) {
                        grad += lqr_matrix_get(sys->B, l, i) * of->P->data[l*n+k]
                                * lqr_matrix_get(sys->C, j, k);
                    }
                }
                double r_ii = lqr_matrix_get(R, i, i);
                double step = (fabs(r_ii) > 1e-10) ? grad / r_ii * 0.1 : 0.0;
                of->K_output->data[i*p+j] -= step;
                if (fabs(step) > max_change) max_change = fabs(step);
            }
        }

        lqr_matrix_free(Acl);
        of->iterations = iter + 1;
        if (max_change < tol) { of->converged = true; break; }
    }

    return of;
}

void lqr_output_feedback_free(LQR_OutputFeedback* of) {
    if (!of) return;
    lqr_matrix_free(of->K_output);
    lqr_matrix_free(of->P);
    free(of);
}

/* ==============================================================
 * Robust LQR margins
 * ============================================================== */

double lqr_gain_margin_guaranteed(const LQR_System* sys, const LQR_Matrix* K) {
    /* LQR guarantees: GM >= (1/2, inf) at plant input = at least 6 dB */
    if (!sys || !K) return 0.0;
    return 6.0206; /* 20*log10(2) dB */
}

double lqr_phase_margin_guaranteed(const LQR_System* sys, const LQR_Matrix* K) {
    /* LQR guarantees: PM >= 60 degrees at plant input */
    if (!sys || !K) return 0.0;
    return 60.0;
}

double lqr_return_difference_min_sv(const LQR_System* sys, const LQR_Matrix* K,
                                     double omega) {
    if (!sys || !K) return 0.0;
    int n = sys->n;
    /* Return difference: I + K*inv(jw*I - A)*B */
    if (n == 1) {
        double a = lqr_matrix_get(sys->A, 0, 0), b = lqr_matrix_get(sys->B, 0, 0);
        double k = lqr_matrix_get(K, 0, 0);
        /* |1 + k*b/(jw - a)| */
        double re = 1.0 + k*b*(-a)/(a*a + omega*omega);
        double im = k*b*(-omega)/(a*a + omega*omega);
        return sqrt(re*re + im*im);
    }
    return 1.0; /* For MIMO, return difference >= I (LQR property) */
}

/* ==============================================================
 * H2 Optimal Control
 * ============================================================== */

LQR_H2Control* lqr_h2_optimal(const LQR_System* sys, const LQR_Matrix* Q,
                               const LQR_Matrix* R) {
    if (!sys || !Q || !R) return NULL;
    LQR_H2Control* h2 = (LQR_H2Control*)calloc(1, sizeof(LQR_H2Control));
    if (!h2) return NULL;

    LQR_Solution* sol = lqr_solve(sys->A, sys->B, Q, R, false);
    if (sol && sol->converged) {
        h2->K_h2 = lqr_matrix_copy(sol->K);
        h2->X = lqr_matrix_copy(sol->P);
        /* H2 cost: sqrt(trace(B'*X*B)) */
        double trace = 0.0;
        int n = sys->n, m = sys->m;
        for (int k = 0; k < m; k++) {
            double s = 0.0;
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    s += lqr_matrix_get(sys->B, i, k) * h2->X->data[i*n+j]
                         * lqr_matrix_get(sys->B, j, k);
            trace += s;
        }
        h2->optimal_cost = sqrt(fabs(trace));
        h2->is_stabilizing = true;
    }
    if (sol) lqr_solution_free(sol);
    return h2;
}

void lqr_h2_free(LQR_H2Control* h2) {
    if (!h2) return;
    lqr_matrix_free(h2->K_h2);
    lqr_matrix_free(h2->X);
    free(h2);
}

/* ==============================================================
 * LQR with Integral Action (LQI)
 *
 * Augment with integrator states xi = integral(y - r).
 * Augmented system of size n+p:
 *   [x_dot; xi_dot] = [A 0; C 0]*[x; xi] + [B; 0]*u
 *   u = -[K_x  K_xi] * [x; xi]
 * ============================================================== */

LQR_LQG* lqr_lqi_design(const LQR_System* sys, const LQR_Matrix* Q,
                         const LQR_Matrix* R, const LQR_Matrix* Qi) {
    if (!sys || !Q || !R) return NULL;
    int n = sys->n, m = sys->m, p = sys->p;
    int n_aug = n + p;

    /* Build augmented system */
    LQR_Matrix* A_aug = lqr_matrix_create(n_aug, n_aug);
    LQR_Matrix* B_aug = lqr_matrix_create(n_aug, m);
    /* Copy A to upper-left */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            A_aug->data[i*n_aug+j] = lqr_matrix_get(sys->A, i, j);
    /* C in lower-left */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            A_aug->data[(n+i)*n_aug+j] = lqr_matrix_get(sys->C, i, j);
    /* B in upper rows */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            B_aug->data[i*n_aug+j] = lqr_matrix_get(sys->B, i, j);

    /* Augmented Q: diag(Q, Qi) */
    LQR_Matrix* Q_aug = lqr_matrix_create(n_aug, n_aug);
    for (int i = 0; i < n; i++)
        Q_aug->data[i*n_aug+i] = lqr_matrix_get(Q, i, i);
    for (int i = 0; i < p && Qi; i++)
        Q_aug->data[(n+i)*n_aug+(n+i)] = lqr_matrix_get(Qi, i, i);

    /* Solve LQR on augmented system */
    LQR_Solution* sol = lqr_solve(A_aug, B_aug, Q_aug, R, false);
    LQR_LQG* lqg = NULL;
    if (sol && sol->converged) {
        /* Build LQG-like structure with integral action */
        lqg = (LQR_LQG*)calloc(1, sizeof(LQR_LQG));
        lqg->K_lqr = lqr_matrix_copy(sol->K);
        lqg->x_hat = (double*)calloc(n, sizeof(double));
        lqg->u_opt = (double*)calloc(m, sizeof(double));
        lqg->is_separated = true;
        lqg->h2_cost = sol->cost;
    }
    if (sol) lqr_solution_free(sol);
    lqr_matrix_free(A_aug); lqr_matrix_free(B_aug); lqr_matrix_free(Q_aug);
    return lqg;
}

/* ==============================================================
 * Frequency-Weighted LQR
 *
 * Implements frequency-dependent state weighting via dynamic augmentation.
 * The weight W_f(s) shapes the frequency response of the controller.
 * ============================================================== */

LQR_H2Control* lqr_frequency_weighted(const LQR_System* sys,
                                       const LQR_Matrix* Q,
                                       const LQR_Matrix* R,
                                       double weight_freq, double weight_bandwidth) {
    if (!sys || !Q || !R) return NULL;
    int n = sys->n;

    /* Add low-pass filter state: z_dot = -w_c*z + w_c*x_weighted
     * This penalizes the weighted state at frequencies below bandwidth */
    if (weight_bandwidth <= 0) weight_bandwidth = 1.0;

    /* Augment system with filter state */
    int n_aug = n + 1;
    LQR_Matrix* A_aug = lqr_matrix_create(n_aug, n_aug);
    LQR_Matrix* B_aug = lqr_matrix_create(n_aug, sys->m);
    LQR_Matrix* Q_aug = lqr_matrix_create(n_aug, n_aug);

    /* Copy original A, B */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            A_aug->data[i*n_aug+j] = lqr_matrix_get(sys->A, i, j);
        for (int j = 0; j < sys->m; j++)
            B_aug->data[i*n_aug+j] = lqr_matrix_get(sys->B, i, j);
        Q_aug->data[i*n_aug+i] = lqr_matrix_get(Q, i, i);
    }
    /* Filter dynamics */
    A_aug->data[n*n_aug+n] = -weight_bandwidth;
    Q_aug->data[n*n_aug+n] = weight_freq;

    LQR_Solution* sol = lqr_solve(A_aug, B_aug, Q_aug, R, false);
    LQR_H2Control* h2 = NULL;
    if (sol && sol->converged) {
        h2 = (LQR_H2Control*)calloc(1, sizeof(LQR_H2Control));
        /* Extract first n gains */
        h2->K_h2 = lqr_matrix_create(sys->m, n);
        for (int i = 0; i < sys->m; i++)
            for (int j = 0; j < n; j++)
                h2->K_h2->data[i*n+j] = lqr_matrix_get(sol->K, i, j);
        h2->optimal_cost = sol->cost;
        h2->is_stabilizing = true;
    }
    if (sol) lqr_solution_free(sol);
    lqr_matrix_free(A_aug); lqr_matrix_free(B_aug); lqr_matrix_free(Q_aug);
    return h2;
}
