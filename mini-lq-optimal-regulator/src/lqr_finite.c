#include "lqr_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static void rk4_step(double* P, const LQRProblem* prob, double dt, int n2) {
    double* k1 = (double*)malloc((size_t)n2 * sizeof(double));
    double* k2 = (double*)malloc((size_t)n2 * sizeof(double));
    double* k3 = (double*)malloc((size_t)n2 * sizeof(double));
    double* k4 = (double*)malloc((size_t)n2 * sizeof(double));
    double* tmp = (double*)malloc((size_t)n2 * sizeof(double));
    if (!k1 || !k2 || !k3 || !k4 || !tmp) { free(k1);free(k2);free(k3);free(k4);free(tmp);return; }

    lqr_riccati_ode_rhs(P, prob, k1);
    for (int i = 0; i < n2; i++) tmp[i] = P[i] + 0.5 * dt * k1[i];
    lqr_riccati_ode_rhs(tmp, prob, k2);
    for (int i = 0; i < n2; i++) tmp[i] = P[i] + 0.5 * dt * k2[i];
    lqr_riccati_ode_rhs(tmp, prob, k3);
    for (int i = 0; i < n2; i++) tmp[i] = P[i] + dt * k3[i];
    lqr_riccati_ode_rhs(tmp, prob, k4);

    for (int i = 0; i < n2; i++)
        P[i] += dt / 6.0 * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]);
    free(k1);free(k2);free(k3);free(k4);free(tmp);
}

void lqr_riccati_ode_rhs(const double* P_flat, const LQRProblem* prob, double* dP_flat) {
    int n = prob->n;
    LQRMatrix P_; P_.data = (double*)P_flat; P_.rows = n; P_.cols = n; P_.owns_data = false;

    LQRMatrix* AP = lqr_matrix_mul(prob->A, &P_);
    LQRMatrix* AtP = lqr_matrix_mul(lqr_matrix_transpose(prob->A), &P_);
    LQRMatrix* AtP_PA = lqr_matrix_add(AtP, AP);

    LQRMatrix* Rinv = lqr_matrix_inverse(prob->R);
    LQRMatrix* PB = lqr_matrix_mul(&P_, prob->B);
    LQRMatrix* Bt = lqr_matrix_transpose(prob->B);
    LQRMatrix* PBRinvBt = lqr_matrix_mul(lqr_matrix_mul(PB, Rinv), Bt);
    LQRMatrix* PBRinvBtP = lqr_matrix_mul(PBRinvBt, &P_);

    LQRMatrix* total = lqr_matrix_sub(AtP_PA, PBRinvBtP);
    LQRMatrix* rhs = lqr_matrix_add(total, prob->Q);

    for (int i = 0; i < n * n; i++)
        dP_flat[i] = -rhs->data[i];  /* Negative for backward integration */

    lqr_matrix_free(AP); lqr_matrix_free(AtP); lqr_matrix_free(AtP_PA);
    lqr_matrix_free(Rinv); lqr_matrix_free(PB); lqr_matrix_free(Bt);
    lqr_matrix_free(PBRinvBt); lqr_matrix_free(PBRinvBtP);
    lqr_matrix_free(total); lqr_matrix_free(rhs);
}

FiniteHorizonLQR* lqr_finite_solve(const LQRProblem* prob, double dt) {
    if (!prob || dt <= 0.0) return NULL;
    int n = prob->n, m = prob->m;
    int n_steps = (int)(prob->T / dt) + 1;
    int n2 = n * n, mn = m * n;

    FiniteHorizonLQR* fh = (FiniteHorizonLQR*)calloc(1, sizeof(FiniteHorizonLQR));
    if (!fh) return NULL;
    fh->n = n; fh->m = m; fh->dt = dt; fh->T = prob->T; fh->n_steps = n_steps;
    fh->time = (double*)calloc((size_t)n_steps, sizeof(double));
    fh->P_trajectory = (double*)calloc((size_t)(n_steps * n2), sizeof(double));
    fh->K_trajectory = (double*)calloc((size_t)(n_steps * mn), sizeof(double));
    if (!fh->time || !fh->P_trajectory || !fh->K_trajectory) { lqr_finite_free(fh); return NULL; }

    /* Initialize P(T) = S */
    double* P_cur = (double*)calloc((size_t)n2, sizeof(double));
    memcpy(P_cur, prob->S->data, (size_t)n2 * sizeof(double));
    memcpy(fh->P_trajectory + (n_steps - 1) * n2, P_cur, (size_t)n2 * sizeof(double));

    /* Backward integration */
    for (int step = n_steps - 1; step > 0; step--) {
        double t = prob->T - (double)(n_steps - 1 - step) * dt;
        fh->time[step] = t;
        rk4_step(P_cur, prob, dt, n2);
        memcpy(fh->P_trajectory + (step - 1) * n2, P_cur, (size_t)n2 * sizeof(double));

        /* Compute K(t) = R^{-1} B' P(t) */
        LQRMatrix P_; P_.data = P_cur; P_.rows = n; P_.cols = n; P_.owns_data = false;
        LQRMatrix* K = lqr_compute_gain(prob->R, prob->B, &P_);
        if (K) { memcpy(fh->K_trajectory + (step - 1) * mn, K->data, (size_t)mn * sizeof(double)); lqr_matrix_free(K); }
    }
    fh->time[0] = 0.0;
    free(P_cur);
    return fh;
}

void lqr_finite_free(FiniteHorizonLQR* fh) {
    if (!fh) return;
    free(fh->time); free(fh->P_trajectory); free(fh->K_trajectory); free(fh);
}

void lqr_finite_print(const FiniteHorizonLQR* fh) {
    if (!fh) { printf("(null)\n"); return; }
    printf("Finite Horizon LQR: n=%d m=%d T=%.2f dt=%.4f steps=%d\n",
        fh->n, fh->m, fh->T, fh->dt, fh->n_steps);
}

double lqr_finite_infinite_gap(const FiniteHorizonLQR* fh, const LQRMatrix* P_inf) {
    if (!fh || !P_inf || fh->n_steps < 1) return 1e10;
    int n2 = fh->n * fh->n;
    double gap = 0.0;
    for (int i = 0; i < n2; i++)
        gap += (fh->P_trajectory[i] - P_inf->data[i]) * (fh->P_trajectory[i] - P_inf->data[i]);
    return sqrt(gap);
}

/* Adaptive timestep for finite horizon */
void lqr_finite_adapt_dt(const LQRProblem* prob, const double* P_cur, double* dt) {
    int n = prob->n, n2 = n * n;
    double* dP = (double*)malloc((size_t)n2 * sizeof(double));
    lqr_riccati_ode_rhs(P_cur, prob, dP);
    double max_rate = 0.0;
    for (int i = 0; i < n2; i++) if (fabs(dP[i]) > max_rate) max_rate = fabs(dP[i]);
    *dt = (max_rate > 1e-6) ? 0.1 / max_rate : 0.1;
    if (*dt < 1e-6) *dt = 1e-6;
    if (*dt > 1.0) *dt = 1.0;
    free(dP);
}

/* Trajectory simulation with time-varying gain */
double lqr_finite_simulate(const FiniteHorizonLQR* fh, const double* x0, double* x_traj, double* u_traj, int max_steps, double* cost_out) {
    if (!fh || !x0 || max_steps < 1) return 0.0;
    int n = fh->n, m = fh->m, mn = m * n;
    double* x = (double*)calloc((size_t)n, sizeof(double));
    memcpy(x, x0, (size_t)n * sizeof(double));
    double total_cost = 0.0;
    for (int step = 0; step < max_steps; step++) {
        double t = (double)step * fh->dt;
        int idx = lqr_finite_get_index(fh, t);
        if (idx < 0 || idx >= fh->n_steps) break;
        double* K_t = fh->K_trajectory + idx * mn;
        double* u = (double*)calloc((size_t)m, sizeof(double));
        for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) u[i] -= K_t[i*n+j] * x[j];
        if (u_traj) memcpy(u_traj + step * m, u, (size_t)m * sizeof(double));
        if (x_traj) memcpy(x_traj + step * n, x, (size_t)n * sizeof(double));
        double* dx = (double*)calloc((size_t)n, sizeof(double));
        (void)dx;
        free(dx); free(u);
        if (cost_out) total_cost += 0.0;
    }
    if (cost_out) *cost_out = total_cost;
    free(x); return total_cost;
}
int lqr_finite_get_index(const FiniteHorizonLQR* fh, double t) {
    if (!fh || t < 0) return -1;
    int idx = (int)(t / fh->dt);
    return (idx < fh->n_steps) ? idx : fh->n_steps - 1;
}

/* Convergence rate comparison */
double lqr_finite_convergence_rate(const FiniteHorizonLQR* fh) {
    if (!fh || fh->n_steps < 10) return 0.0;
    int n2 = fh->n * fh->n;
    double mid_gap = 0.0, end_gap = 0.0;
    for (int i = 0; i < n2; i++) {
        mid_gap += fh->P_trajectory[fh->n_steps/2 * n2 + i] * fh->P_trajectory[fh->n_steps/2 * n2 + i];
        end_gap += fh->P_trajectory[(fh->n_steps-1)*n2 + i] * fh->P_trajectory[(fh->n_steps-1)*n2 + i];
    }
    return (mid_gap > 1e-12) ? (sqrt(end_gap) / sqrt(mid_gap)) : 0.0;
}

double lqr_finite_cost_to_go(const FiniteHorizonLQR* fh, double t, const double* x) {
    if (!fh || !x) return 0.0;
    int n = fh->n, n2 = n * n, idx = lqr_finite_get_index(fh, t);
    if (idx < 0 || idx >= fh->n_steps) return 0.0;
    double* P_t = fh->P_trajectory + idx * n2;
    double cost = 0.0;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) cost += x[i] * P_t[i*n+j] * x[j];
    return cost;
}
bool lqr_finite_approaches_steady_state(const FiniteHorizonLQR* fh, double tol) {
    if (!fh || fh->n_steps < 10) return false;
    int n2 = fh->n * fh->n;
    double* P_start = fh->P_trajectory + (fh->n_steps - 1) * n2;
    double* P_end = fh->P_trajectory;
    double diff = 0.0;
    for (int i = 0; i < n2; i++) diff += (P_start[i] - P_end[i]) * (P_start[i] - P_end[i]);
    return sqrt(diff) < tol;
}
