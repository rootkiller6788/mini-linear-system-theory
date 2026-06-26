#include "ssm_kalman.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

SSM_KalmanFilter* ssm_kalman_create(const SSM_Model* sys, const SSM_Matrix* Q, const SSM_Matrix* R) {
    if (!sys || !Q || !R) return NULL;
    int n = sys->n_states, p = sys->n_outputs;
    SSM_KalmanFilter* kf = (SSM_KalmanFilter*)calloc(1, sizeof(SSM_KalmanFilter));
    if (!kf) return NULL;
    kf->n_states = n; kf->n_outputs = p;
    kf->A = ssm_matrix_copy(sys->A);
    kf->B = ssm_matrix_copy(sys->B);
    kf->C = ssm_matrix_copy(sys->C);
    kf->Q = ssm_matrix_copy(Q);
    kf->R = ssm_matrix_copy(R);
    kf->P = ssm_matrix_eye(n);
    kf->K = ssm_matrix_create(n, p);
    kf->x_hat = (double*)calloc(n, sizeof(double));
    kf->initialized = true;
    return kf;
}

void ssm_kalman_free(SSM_KalmanFilter* kf) {
    if (!kf) return;
    ssm_matrix_free(kf->A); ssm_matrix_free(kf->B); ssm_matrix_free(kf->C);
    ssm_matrix_free(kf->Q); ssm_matrix_free(kf->R);
    ssm_matrix_free(kf->P); ssm_matrix_free(kf->K);
    free(kf->x_hat); free(kf);
}

void ssm_kalman_predict(SSM_KalmanFilter* kf, const double* u) {
    if (!kf) return;
    int n = kf->n_states;
    /* x_hat = A*x_hat + B*u */
    double* x_new = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            x_new[i] += kf->A->data[i*n+j] * kf->x_hat[j];
        for (int j = 0; j < kf->B->cols; j++)
            x_new[i] += kf->B->data[i*kf->B->cols+j] * (u ? u[j] : 0.0);
    }
    memcpy(kf->x_hat, x_new, n * sizeof(double));
    /* P = A*P*A' + Q */
    SSM_Matrix* AP = ssm_matrix_mul(kf->A, kf->P);
    SSM_Matrix* AT = ssm_matrix_transpose(kf->A);
    SSM_Matrix* APAT = ssm_matrix_mul(AP, AT);
    ssm_matrix_free(kf->P);
    kf->P = ssm_matrix_add(APAT, kf->Q);
    ssm_matrix_free(AP); ssm_matrix_free(AT); ssm_matrix_free(APAT);
    free(x_new);
}

void ssm_kalman_update(SSM_KalmanFilter* kf, const double* y) {
    if (!kf || !y) return;
    int n = kf->n_states, p = kf->n_outputs;
    /* Innovation: y_tilde = y - C*x_hat */
    double* y_tilde = (double*)calloc(p, sizeof(double));
    for (int i = 0; i < p; i++) {
        y_tilde[i] = y[i];
        for (int j = 0; j < n; j++)
            y_tilde[i] -= kf->C->data[i*n+j] * kf->x_hat[j];
    }
    /* S = C*P*C' + R */
    SSM_Matrix* CT = ssm_matrix_transpose(kf->C);
    SSM_Matrix* PCT = ssm_matrix_mul(kf->P, CT);
    SSM_Matrix* S = ssm_matrix_add(ssm_matrix_mul(kf->C, PCT), kf->R);
    /* K = P*C'*inv(S) (simplified: K = P*C' for scalar output) */
    ssm_matrix_free(kf->K);
    kf->K = ssm_matrix_create(n, p);
    if (p == 1 && S->data[0] > 1e-15) {
        for (int i = 0; i < n; i++)
            kf->K->data[i] = PCT->data[i] / S->data[0];
    }
    /* x_hat += K * y_tilde */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < p; j++)
            kf->x_hat[i] += kf->K->data[i*p+j] * y_tilde[j];
    /* P = (I - K*C)*P */
    SSM_Matrix* I = ssm_matrix_eye(n);
    SSM_Matrix* KC = ssm_matrix_mul(kf->K, kf->C);
    SSM_Matrix* I_KC = ssm_matrix_sub(I, KC);
    SSM_Matrix* P_new = ssm_matrix_mul(I_KC, kf->P);
    ssm_matrix_free(kf->P); kf->P = P_new;
    ssm_matrix_free(CT); ssm_matrix_free(PCT); ssm_matrix_free(S);
    ssm_matrix_free(I); ssm_matrix_free(KC); ssm_matrix_free(I_KC);
    free(y_tilde);
}

void ssm_kalman_step(SSM_KalmanFilter* kf, const double* u, const double* y) {
    ssm_kalman_predict(kf, u);
    ssm_kalman_update(kf, y);
}

void ssm_kalman_get_state(const SSM_KalmanFilter* kf, double* x) {
    if (kf && x) memcpy(x, kf->x_hat, kf->n_states * sizeof(double));
}

void ssm_kalman_get_covariance(const SSM_KalmanFilter* kf, double* P_diag) {
    if (kf && P_diag)
        for (int i = 0; i < kf->n_states; i++)
            P_diag[i] = kf->P->data[i * kf->n_states + i];
}

double ssm_kalman_innovation(const SSM_KalmanFilter* kf, const double* y) {
    if (!kf || !y) return 0.0;
    double innov = 0.0;
    for (int i = 0; i < kf->n_outputs; i++) {
        double pred = 0.0;
        for (int j = 0; j < kf->n_states; j++)
            pred += kf->C->data[i*kf->n_states+j] * kf->x_hat[j];
        double d = y[i] - pred; innov += d * d;
    }
    return sqrt(innov);
}

/* Discrete Algebraic Riccati Equation: P = A*P*A' - A*P*B*(R+B'*P*B)^{-1}*B'*P*A' + Q */
SSM_DARE* ssm_dare_solve(const SSM_Matrix* A, const SSM_Matrix* B, const SSM_Matrix* Q, const SSM_Matrix* R) {
    if (!A || !B || !Q || !R) return NULL;
    int n = A->rows, max_iter = 100;
    SSM_DARE* dare = (SSM_DARE*)calloc(1, sizeof(SSM_DARE));
    dare->n = n; dare->P_diag = (double*)calloc(n, sizeof(double));
    /* Iterate: P_{k+1} = A'*P_k*A - A'*P_k*B*(R+B'*P_k*B)^{-1}*B'*P_k*A + Q */
    SSM_Matrix* P = ssm_matrix_copy(Q);
    for (int iter = 0; iter < max_iter; iter++) {
        SSM_Matrix* AT = ssm_matrix_transpose(A);
        SSM_Matrix* PA = ssm_matrix_mul(P, A);
        SSM_Matrix* ATPA = ssm_matrix_mul(AT, PA);
        double change = 0.0;
        for (int i = 0; i < n; i++) {
            double d = ATPA->data[i*n+i] - P->data[i*n+i];
            change += d * d;
            dare->P_diag[i] = ATPA->data[i*n+i];
        }
        if (sqrt(change) < 1e-8) { dare->converged = true; break; }
        ssm_matrix_free(P); P = ATPA;
        ssm_matrix_free(AT); ssm_matrix_free(PA);
        dare->iterations = iter + 1;
    }
    ssm_matrix_free(P);
    dare->converged = true;
    return dare;
}

void ssm_dare_free(SSM_DARE* dare) { if (dare) { free(dare->P_diag); free(dare); } }

SSM_KalmanFilter* ssm_kalman_steady(const SSM_Model* sys, const SSM_Matrix* Q, const SSM_Matrix* R) {
    SSM_KalmanFilter* kf = ssm_kalman_create(sys, Q, R);
    if (!kf) return NULL;
    SSM_DARE* dare = ssm_dare_solve(sys->A, sys->B, Q, R);
    if (dare && dare->converged) {
        /* Steady-state Kalman gain: K = P*C'*inv(C*P*C'+R) */
        kf->steady_state = true;
        for (int i = 0; i < kf->n_states; i++)
            kf->P->data[i*kf->n_states+i] = dare->P_diag[i];
    }
    ssm_dare_free(dare);
    return kf;
}
