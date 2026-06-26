#include "lqr_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

int lqr_step_response(const LQRMatrix* A_cl, const LQRMatrix* B, const LQRMatrix* C, const LQRMatrix* K, const double* x0, double* t_hist, double* x_hist, double* y_hist, double dt, int steps) {
    if (!A_cl || !B || !x0 || steps < 1) return 0;
    int n = A_cl->rows, p = C ? C->rows : 0;
    double* x = (double*)calloc((size_t)n, sizeof(double));
    memcpy(x, x0, (size_t)n * sizeof(double));
    for (int k = 0; k < steps; k++) {
        if (t_hist) t_hist[k] = (double)k * dt;
        if (x_hist) memcpy(x_hist + k*n, x, (size_t)n * sizeof(double));
        if (y_hist && C) { for (int i=0;i<p;i++) { y_hist[k*p+i]=0; for(int j=0;j<n;j++) y_hist[k*p+i]+=C->data[i*n+j]*x[j]; } }
        double* dx = (double*)calloc((size_t)n, sizeof(double));
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) dx[i] += A_cl->data[i*n+j] * x[j];
        for (int i = 0; i < n; i++) x[i] += dx[i] * dt;
        free(dx);
    }
    free(x); return steps;
}

double lqr_trajectory_cost(const double* x_hist, const double* u_hist, int steps, const LQRProblem* prob) {
    if (!x_hist || !u_hist || !prob) return 0.0;
    double J = 0.0;
    for (int k = 0; k < steps; k++) J += lqr_stage_cost(x_hist + k*prob->n, u_hist + k*prob->m, prob);
    return J;
}

void lqr_step_metrics(const double* y_hist, int steps, double dt, double* rise_time, double* settling_time, double* overshoot_pct) {
    if (!y_hist || steps < 2 || !rise_time || !settling_time || !overshoot_pct) return;
    double fv = y_hist[steps-1], pk = y_hist[0];
    for (int i = 1; i < steps; i++) if (y_hist[i] > pk) pk = y_hist[i];
    *overshoot_pct = (fabs(fv) > 1e-10) ? (pk/fv - 1.0)*100.0 : 0.0;
    *rise_time = -1.0; *settling_time = -1.0;
    for (int i = 0; i < steps; i++) { if (y_hist[i] >= 0.9*fv && *rise_time < 0) *rise_time = (double)i*dt; }
    for (int i = steps-1; i >= 0; i--) { if (fabs(y_hist[i]/fv - 1.0) > 0.05) break; if (i == steps-1) continue; *settling_time = (double)i*dt; }
}

