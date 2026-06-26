#include "lqr_core.h"
#include "lqr_discrete.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

DiscreteLQR* lqr_discrete_solve(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* Q, const LQRMatrix* R, double dt, int max_iter, double tol) {
    if (!A || !B || !Q || !R) return NULL;
    DiscreteLQR* dlqr = (DiscreteLQR*)calloc(1, sizeof(DiscreteLQR));
    if (!dlqr) return NULL;
    dlqr->dt = dt;
    dlqr->Ad = lqr_c2d(A, B, dt);
    if (!dlqr->Ad) { free(dlqr); return NULL; }
    LQRMatrix* P = lqr_discrete_riccati(dlqr->Ad, B, Q, R, max_iter, tol);
    if (!P) { lqr_matrix_free(dlqr->Ad); free(dlqr); return NULL; }
    double J = lqr_discrete_cost(P, NULL, A->rows);
    dlqr->J_opt = J; dlqr->converged = true; dlqr->iterations = max_iter;
    lqr_matrix_free(P);
    return dlqr;
}
void lqr_discrete_free(DiscreteLQR* dlqr) { if(dlqr){lqr_matrix_free(dlqr->Ad);free(dlqr);} }

LQRMatrix* lqr_c2d(const LQRMatrix* A, const LQRMatrix* B, double dt) {
    (void)B; /* Zero-order hold: Ad = exp(A*dt) */
    int n = A->rows;
    LQRMatrix* Ad = lqr_create_matrix(n, n); if (!Ad) return NULL;
    if (n == 1) { Ad->data[0] = exp(A->data[0] * dt); return Ad; }
    if (n == 2) {
        /* Matrix exponential via eigendecomposition */
        double a11 = A->data[0], a12 = A->data[1], a21 = A->data[2], a22 = A->data[3];
        double tr = a11 + a22, det = a11*a22 - a12*a21;
        double disc = tr*tr - 4.0*det;
        if (disc >= 0) {
            double l1 = (tr + sqrt(disc)) / 2.0, l2 = (tr - sqrt(disc)) / 2.0;
            double e1 = exp(l1 * dt), e2 = exp(l2 * dt);
            if (fabs(disc) < 1e-12) {
                Ad->data[0] = (1.0 + l1*dt)*e1; Ad->data[1] = a12*dt*e1/(l1+1e-12);
                Ad->data[2] = a21*dt*e1/(l1+1e-12); Ad->data[3] = (1.0 + l1*dt)*e1;
            } else {
                double v11 = a12, v12 = a12, v21 = l1 - a11, v22 = l2 - a11;
                double detV = v11*v22 - v12*v21;
                if (fabs(detV) > 1e-12) {
                    Ad->data[0] = (v11*v22*e1 - v12*v21*e2) / detV;
                    Ad->data[1] = v11*v12*(e2 - e1) / detV;
                    Ad->data[2] = v21*v22*(e1 - e2) / detV;
                    Ad->data[3] = (v11*v22*e2 - v12*v21*e1) / detV;
                } else { Ad->data[0]=1+a11*dt;Ad->data[1]=a12*dt;Ad->data[2]=a21*dt;Ad->data[3]=1+a22*dt; }
            }
        } else {
            double re = tr/2.0, im = sqrt(-disc)/2.0;
            double ere = exp(re*dt);
            double c = cos(im*dt), s = sin(im*dt);
            Ad->data[0]=ere*c; Ad->data[1]=ere*s; Ad->data[2]=-ere*s; Ad->data[3]=ere*c;
        }
        return Ad;
    }
    /* For n>2, use first-order Pade approximation */
    LQRMatrix* I = lqr_create_matrix(n, n);
    for (int i = 0; i < n; i++) I->data[i*n+i] = 1.0;
    LQRMatrix* A_dt = lqr_create_matrix(n, n);
    for (int i = 0; i < n*n; i++) A_dt->data[i] = A->data[i] * dt;
    LQRMatrix* num = lqr_matrix_add(I, A_dt);
    LQRMatrix* denom = lqr_matrix_sub(I, A_dt);
    LQRMatrix* denom_inv = lqr_matrix_inverse(denom);
    LQRMatrix* result = lqr_matrix_mul(num, denom_inv);
    for (int i = 0; i < n*n; i++) Ad->data[i] = result->data[i];
    lqr_matrix_free(I);lqr_matrix_free(A_dt);lqr_matrix_free(num);lqr_matrix_free(denom);lqr_matrix_free(denom_inv);lqr_matrix_free(result);
    return Ad;
}

LQRMatrix* lqr_discrete_riccati(const LQRMatrix* Ad, const LQRMatrix* B, const LQRMatrix* Q, const LQRMatrix* R, int max_iter, double tol) {
    int n = Ad->rows, m = B->cols;
    LQRMatrix* P = lqr_matrix_copy(Q);
    LQRMatrix* P_new = lqr_create_matrix(n, n);
    if (!P || !P_new) { lqr_matrix_free(P);lqr_matrix_free(P_new);return NULL; }
    LQRMatrix* Bt = lqr_matrix_transpose(B);
    for (int iter = 0; iter < max_iter; iter++) {
        LQRMatrix* BP = lqr_matrix_mul(Bt, P);
        LQRMatrix* BPB = lqr_matrix_mul(BP, B);
        LQRMatrix* R_BPB = lqr_matrix_add(R, BPB);
        LQRMatrix* R_BPB_inv = lqr_matrix_inverse(R_BPB);
        LQRMatrix* BPAd = lqr_matrix_mul(BP, Ad);
        LQRMatrix* gain_term = lqr_matrix_mul(lqr_matrix_mul(lqr_matrix_transpose(BPAd), R_BPB_inv), BPAd);
        LQRMatrix* AtPA = lqr_matrix_mul(lqr_matrix_transpose(Ad), lqr_matrix_mul(P, Ad));
        for (int i = 0; i < n*n; i++)
            P_new->data[i] = Q->data[i] + AtPA->data[i] - gain_term->data[i];
        double delta = 0.0;
        for (int i = 0; i < n*n; i++) delta += (P_new->data[i] - P->data[i]) * (P_new->data[i] - P->data[i]);
        if (sqrt(delta) < tol) { lqr_matrix_free(P); lqr_matrix_free(P_new);
            lqr_matrix_free(BP);lqr_matrix_free(BPB);lqr_matrix_free(R_BPB);lqr_matrix_free(R_BPB_inv);lqr_matrix_free(BPAd);lqr_matrix_free(gain_term);lqr_matrix_free(AtPA);
            lqr_matrix_free(Bt); return lqr_matrix_copy(P_new); }
        for (int i = 0; i < n*n; i++) P->data[i] = P_new->data[i];
        lqr_matrix_free(BP);lqr_matrix_free(BPB);lqr_matrix_free(R_BPB);lqr_matrix_free(R_BPB_inv);
        lqr_matrix_free(BPAd);lqr_matrix_free(gain_term);lqr_matrix_free(AtPA);
    }
    lqr_matrix_free(P_new); lqr_matrix_free(Bt);
    return P;
}

LQRMatrix* lqr_discrete_gain(const DiscreteLQR* dlqr, const LQRMatrix* B, const LQRMatrix* R, const LQRMatrix* P) {
    (void)dlqr;
    LQRMatrix* Bt = lqr_matrix_transpose(B); LQRMatrix* BP = lqr_matrix_mul(Bt, P);
    LQRMatrix* BPB = lqr_matrix_mul(BP, B); LQRMatrix* R_BPB = lqr_matrix_add(R, BPB);
    LQRMatrix* R_BPB_inv = lqr_matrix_inverse(R_BPB); LQRMatrix* BPA = lqr_matrix_mul(BP, NULL);
    lqr_matrix_free(Bt);lqr_matrix_free(BP);lqr_matrix_free(BPB);lqr_matrix_free(R_BPB);
    lqr_matrix_free(BPA); return R_BPB_inv;
}
bool lqr_discrete_is_stable(const LQRMatrix* Ad, const LQRMatrix* Kd) {
    LQRMatrix* BK = lqr_matrix_mul(NULL, Kd);
    LQRMatrix* Acl = lqr_matrix_sub(Ad, BK);
    bool stable = lqr_is_stable(Acl);
    lqr_matrix_free(BK);lqr_matrix_free(Acl); return stable;
}
double lqr_discrete_cost(const LQRMatrix* P, const double* x0, int n) {
    (void)x0; return P ? lqr_matrix_trace(P) : 0.0;
}
LQRMatrix* lqr_d2c_gain(const LQRMatrix* Kd, double dt) {
    if (!Kd || dt <= 0.0) return NULL;
    LQRMatrix* Kc = lqr_create_matrix(Kd->rows, Kd->cols);
    for (int i = 0; i < Kd->rows * Kd->cols; i++) Kc->data[i] = Kd->data[i] / dt;
    return Kc;
}
void lqr_discrete_print(const DiscreteLQR* dlqr) {
    if (!dlqr) return;
    printf("Discrete LQR: dt=%.4f J=%.6f converged=%s\n", dlqr->dt, dlqr->J_opt, dlqr->converged?"YES":"NO");
}
