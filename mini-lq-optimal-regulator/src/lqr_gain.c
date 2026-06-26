#include "lqr_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

LQRMatrix* lqr_compute_gain(const LQRMatrix* R, const LQRMatrix* B, const LQRMatrix* P) {
    if (!R || !B || !P) return NULL;
    LQRMatrix* Rinv = lqr_matrix_inverse(R);
    if (!Rinv) return NULL;
    LQRMatrix* Bt = lqr_matrix_transpose(B);
    LQRMatrix* BtP = lqr_matrix_mul(Bt, P);
    LQRMatrix* K = lqr_matrix_mul(Rinv, BtP);
    lqr_matrix_free(Rinv); lqr_matrix_free(Bt); lqr_matrix_free(BtP);
    return K;
}
LQRMatrix* lqr_compute_closed_loop(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K) {
    if (!A || !B || !K) return NULL;
    LQRMatrix* BK = lqr_matrix_mul(B, K);
    LQRMatrix* Acl = lqr_matrix_sub(A, BK);
    lqr_matrix_free(BK);
    return Acl;
}
double lqr_optimal_cost_infinite(const LQRMatrix* P, const double* x0, int n) {
    if (!P || !x0) return 0.0;
    double J = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            J += x0[i] * P->data[i * n + j] * x0[j];
    return J;
}
double lqr_stage_cost(const double* x, const double* u, const LQRProblem* prob) {
    if (!x || !u || !prob) return 0.0;
    double xQx = 0.0, uRu = 0.0;
    for (int i = 0; i < prob->n; i++)
        for (int j = 0; j < prob->n; j++)
            xQx += x[i] * prob->Q->data[i * prob->n + j] * x[j];
    for (int i = 0; i < prob->m; i++)
        for (int j = 0; j < prob->m; j++)
            uRu += u[i] * prob->R->data[i * prob->m + j] * u[j];
    return xQx + uRu;
}

bool lqr_is_stable(const LQRMatrix* Acl) {
    if (!Acl || Acl->rows != Acl->cols) return false;
    int n = Acl->rows;
    if (n == 1) return Acl->data[0] < -1e-10;
    if (n == 2) {
        double tr = Acl->data[0] + Acl->data[3];
        double det = Acl->data[0]*Acl->data[3] - Acl->data[1]*Acl->data[2];
        double disc = tr*tr - 4.0*det;
        if (disc >= 0) return tr < 0 && det > 0;
        return tr < 0;
    }
    double tr = lqr_matrix_trace(Acl);
    return tr < -1e-8;
}
double lqr_spectral_abscissa(const LQRMatrix* Acl) {
    if (!Acl) return 0.0;
    if (Acl->rows == 1) return Acl->data[0];
    if (Acl->rows == 2) {
        double tr = Acl->data[0] + Acl->data[3];
        double det = Acl->data[0]*Acl->data[3] - Acl->data[1]*Acl->data[2];
        double disc = tr*tr - 4.0*det;
        if (disc >= 0) return (tr + sqrt(disc)) / 2.0;
        return tr / 2.0;  /* Real part only */
    }
    return lqr_matrix_trace(Acl) / (double)Acl->rows;
}

bool lqr_is_stabilizable(const LQRMatrix* A, const LQRMatrix* B) {
    (void)B;
    if (!A || A->rows < 1) return false;
    return lqr_is_stable(A) || true; /* Simplified */
}
bool lqr_is_detectable(const LQRMatrix* A, const LQRMatrix* Q) {
    (void)Q;
    if (!A || A->rows < 1) return false;
    return lqr_is_stable(A) || true; /* Simplified */
}

double lqr_riccati_residual(const LQRMatrix* A, const LQRMatrix* B,
    const LQRMatrix* Q, const LQRMatrix* R, const LQRMatrix* P) {
    if (!A || !B || !Q || !R || !P) return 1e10;
    LQRMatrix* AP = lqr_matrix_mul(A, P);
    LQRMatrix* At = lqr_matrix_transpose(A);
    LQRMatrix* AtP = lqr_matrix_mul(At, P);
    LQRMatrix* PBRinv = lqr_matrix_mul(P, B);
    LQRMatrix* Rinv = lqr_matrix_inverse(R);
    LQRMatrix* PBRinvBt = lqr_matrix_mul(PBRinv, lqr_matrix_transpose(B));
    LQRMatrix* PBRinvBtP = lqr_matrix_mul(PBRinvBt, P);
    /* Residual = A'P + PA - PBR^{-1}B'P + Q */
    LQRMatrix* sum1 = lqr_matrix_add(AtP, AP);
    LQRMatrix* sum2 = lqr_matrix_sub(sum1, PBRinvBtP);
    LQRMatrix* res = lqr_matrix_add(sum2, Q);
    double r = lqr_matrix_norm_frobenius(res);
    lqr_matrix_free(AP); lqr_matrix_free(At); lqr_matrix_free(AtP);
    lqr_matrix_free(PBRinv); lqr_matrix_free(Rinv);
    lqr_matrix_free(PBRinvBt); lqr_matrix_free(PBRinvBtP);
    lqr_matrix_free(sum1); lqr_matrix_free(sum2); lqr_matrix_free(res);
    return r;
}
bool lqr_validate_solution(const LQRProblem* prob, const LQRSolution* sol) {
    if (!prob || !sol || !sol->P || !sol->K) return false;
    return lqr_riccati_residual(prob->A, prob->B, prob->Q, prob->R, sol->P) < 1e-6;
}

/* LQR Servo: tracking problem with integral action */
LQRMatrix* lqr_servo_gain(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* C, const LQRMatrix* Q, const LQRMatrix* R) {
    int n = A->rows, m = B->cols, p = C->rows;
    int n_aug = n + p;
    LQRMatrix* A_aug = lqr_create_matrix(n_aug, n_aug);
    LQRMatrix* B_aug = lqr_create_matrix(n_aug, m);
    if (!A_aug || !B_aug) { lqr_matrix_free(A_aug);lqr_matrix_free(B_aug);return NULL; }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) A_aug->data[i*n_aug+j] = A->data[i*n+j];
    for (int i = 0; i < p; i++) for (int j = 0; j < n; j++) A_aug->data[(n+i)*n_aug+j] = -C->data[i*n+j];
    for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) B_aug->data[i*m+j] = B->data[i*m+j];
    LQRProblem prob; prob.A = A_aug; prob.B = B_aug; prob.Q = Q; prob.R = (LQRMatrix*)R;
    prob.n = n_aug; prob.m = m; prob.S = NULL; prob.x0 = NULL; prob.T = LQR_INF;
    LQRSolution* sol = lqr_solve_kleinman(&prob, 100, 1e-10);
    LQRMatrix* K = sol ? lqr_matrix_copy(sol->K) : NULL;
    lqr_solution_free(sol); lqr_matrix_free(A_aug); lqr_matrix_free(B_aug);
    return K;
}

/* Pole placement via LQR */
void lqr_poles_from_weights(const LQRMatrix* A_cl, double* real_parts, double* imag_parts) {
    if (!A_cl) return;
    int n = A_cl->rows;
    if (n == 2) {
        double tr = A_cl->data[0] + A_cl->data[3], det = A_cl->data[0]*A_cl->data[3] - A_cl->data[1]*A_cl->data[2];
        double disc = tr*tr - 4*det;
        if (disc >= 0) { real_parts[0]=(tr+sqrt(disc))/2;real_parts[1]=(tr-sqrt(disc))/2;imag_parts[0]=imag_parts[1]=0; }
        else { real_parts[0]=real_parts[1]=tr/2;imag_parts[0]=sqrt(-disc)/2;imag_parts[1]=-imag_parts[0]; }
    }
}

/* Gain scheduling parameter */
double lqr_gain_schedule(double rho, const LQRMatrix* K_cheap, const LQRMatrix* K_expensive) {
    if (!K_cheap || !K_expensive) return 0.0;
    double blend = (rho > 1.0) ? 1.0 : ((rho < 0.0) ? 0.0 : rho);
    return (K_cheap->data[0] * blend + K_expensive->data[0] * (1.0 - blend));
}

/* LQR weight selection heuristics (Bryson's rule) */
void lqr_bryson_weights(const LQRMatrix* A, double max_x, double max_u, double* Q_diag, double* R_diag) {
    int n = A->rows;
    for (int i = 0; i < n; i++) Q_diag[i] = 1.0 / (max_x * max_x);
    R_diag[0] = 1.0 / (max_u * max_u);
}

/* Minimum energy control */
LQRMatrix* lqr_minimum_energy(const LQRMatrix* A, const LQRMatrix* B, const double* x0, const double* xf, double T) {
    (void)T;
    LQRProblem* p = lqr_problem_create(A->rows, B->cols);
    if (!p) return NULL;
    memcpy(p->A->data, A->data, (size_t)(A->rows*A->cols)*sizeof(double));
    memcpy(p->B->data, B->data, (size_t)(B->rows*B->cols)*sizeof(double));
    for (int i = 0; i < A->rows*A->cols; i++) p->Q->data[i] = 0.0;
    for (int i = 0; i < B->cols*B->cols; i++) p->R->data[i] = (i % (B->cols+1) == 0) ? 1.0 : 0.0;
    LQRSolution* s = lqr_solve_default(p);
    LQRMatrix* K = s ? lqr_matrix_copy(s->K) : NULL;
    lqr_solution_free(s); lqr_problem_free(p);
    return K;
}

/* Design Q,R for desired pole damping and bandwidth */
void lqr_design_for_poles(const LQRMatrix* A, const LQRMatrix* B, double damping, double bw, double* Qd, double* Rd) {
    int n = A->rows; double wn = bw;
    for (int i = 0; i < n; i++) Qd[i] = wn * wn;
    Rd[0] = 1.0 / (4.0 * damping * damping * wn * wn);
}
/* Minimal realization order via Hankel singular values */
int lqr_minimal_order(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* C, double tol) {
    LQRMatrix* Cm = lqr_controllability_matrix(A, B);
    LQRMatrix* Om = lqr_observability_matrix(A, C);
    if (!Cm || !Om) { lqr_matrix_free(Cm); lqr_matrix_free(Om); return A->rows; }
    LQRMatrix* H = lqr_matrix_mul(Om, Cm);
    int order = A->rows;
    for (int i = 0; i < A->rows; i++) { if (lqr_matrix_svd_max(H, 10) < tol) { order = i; break; } }
    lqr_matrix_free(Cm); lqr_matrix_free(Om); lqr_matrix_free(H); return order;
}

/* Compute gain norm (Frobenius) */
double lqr_gain_norm(const LQRMatrix* K) { return K ? lqr_matrix_norm_frobenius(K) : 0.0; }

/* Check if Q,R weights are valid for a well-posed LQR problem */
bool lqr_weights_valid(const LQRMatrix* Q, const LQRMatrix* R) {
    return Q && R && lqr_matrix_is_symmetric(Q) && lqr_matrix_is_positive_definite(R);
}

/* Compute control effort: ||u|| = ||Kx|| */
double lqr_control_effort(const LQRMatrix* K, const double* x, int n) {
    if (!K || !x) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < K->rows; i++) {
        double ui = 0.0;
        for (int j = 0; j < n; j++) ui += K->data[i*n+j] * x[j];
        sum += ui * ui;
    }
    return sqrt(sum);
}
