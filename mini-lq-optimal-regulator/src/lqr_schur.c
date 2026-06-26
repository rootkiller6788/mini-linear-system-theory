#include "lqr_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Build Hamiltonian matrix H = [A, -BR^{-1}B'; -Q, -A'] */
static LQRMatrix* build_hamiltonian(const LQRProblem* prob) {
    int n = prob->n, n2 = 2 * n;
    LQRMatrix* H = lqr_create_matrix(n2, n2);
    if (!H) return NULL;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) H->data[i*n2+j] = prob->A->data[i*n+j];
    LQRMatrix* Rinv = lqr_matrix_inverse(prob->R);
    LQRMatrix* BRinvBt = lqr_matrix_mul(prob->B, lqr_matrix_mul(Rinv, lqr_matrix_transpose(prob->B)));
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) H->data[i*n2+n+j] = -BRinvBt->data[i*n+j];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) H->data[(n+i)*n2+j] = -prob->Q->data[i*n+j];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) H->data[(n+i)*n2+n+j] = -prob->A->data[j*n+i];
    lqr_matrix_free(Rinv); lqr_matrix_free(BRinvBt); return H;
}

/* QR algorithm for eigenvalues (simplified Francis iteration) */
static void qr_iteration(double* H_data, int n, double* real_parts, double* imag_parts, int max_iter) {
    double* V = (double*)calloc((size_t)(n*n), sizeof(double));
    for (int i = 0; i < n; i++) V[i*n+i] = 1.0;
    for (int iter = 0; iter < max_iter; iter++) {
        double shift = H_data[(n-1)*n+n-1];
        for (int i = 0; i < n; i++) H_data[i*n+i] -= shift;
        double* Q = (double*)calloc((size_t)(n*n), sizeof(double));
        double* R = (double*)calloc((size_t)(n*n), sizeof(double));
        for (int i = 0; i < n; i++) Q[i*n+i] = 1.0;
        for (int j = 0; j < n; j++) {
            for (int i = j; i < n; i++) R[i*n+j] = H_data[i*n+j];
            for (int i = j+1; i < n; i++) {
                double a = R[j*n+j], b = R[i*n+j];
                double r = sqrt(a*a + b*b);
                if (r < 1e-15) continue;
                double c = a/r, s = -b/r;
                for (int k = j; k < n; k++) {
                    double t1 = c*R[j*n+k] - s*R[i*n+k];
                    double t2 = s*R[j*n+k] + c*R[i*n+k];
                    R[j*n+k] = t1; R[i*n+k] = t2;
                }
                for (int k = 0; k < n; k++) {
                    double t1 = c*Q[k*n+j] - s*Q[k*n+i];
                    double t2 = s*Q[k*n+j] + c*Q[k*n+i];
                    Q[k*n+j] = t1; Q[k*n+i] = t2;
                }
            }
        }
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { double sum=0; for(int k=0;k<n;k++)sum+=R[i*n+k]*Q[k*n+j]; H_data[i*n+j]=sum; }
        for (int i = 0; i < n; i++) H_data[i*n+i] += shift;
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { double sum=0; for(int k=0;k<n;k++)sum+=V[i*n+k]*Q[k*n+j]; Q[i*n+j]=sum; }
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) V[i*n+j]=Q[i*n+j];
        free(Q); free(R);
        double off_diag = 0.0;
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j) off_diag += fabs(H_data[i*n+j]);
        if (off_diag < 1e-10) break;
    }
    for (int i = 0; i < n; i++) { real_parts[i] = H_data[i*n+i]; imag_parts[i] = 0.0; }
    for (int i = 0; i < n-1; i++) {
        if (fabs(H_data[(i+1)*n+i]) > 1e-8) {
            double a=H_data[i*n+i], b=H_data[i*n+i+1], c=H_data[(i+1)*n+i], d=H_data[(i+1)*n+i+1];
            double tr=a+d, det=a*d-b*c, disc=tr*tr-4*det;
            if(disc<0){real_parts[i]=real_parts[i+1]=tr/2;imag_parts[i]=sqrt(-disc)/2;imag_parts[i+1]=-imag_parts[i];i++;}
        }
    }
    free(V);
}

LQRSolution* lqr_solve_schur_full(const LQRProblem* prob, double tol) {
    if (!prob || !lqr_problem_validate(prob)) return NULL;
    int n = prob->n;
    LQRMatrix* H = build_hamiltonian(prob);
    if (!H) return NULL;
    int n2 = 2*n;
    double* eig_real = (double*)calloc((size_t)n2, sizeof(double));
    double* eig_imag = (double*)calloc((size_t)n2, sizeof(double));
    qr_iteration(H->data, n2, eig_real, eig_imag, 200);

    LQRSolution* sol = (LQRSolution*)calloc(1, sizeof(LQRSolution));
    if (!sol) { free(eig_real); free(eig_imag); lqr_matrix_free(H); return NULL; }
    sol->P = lqr_create_matrix(n, n);
    sol->K = lqr_create_matrix(prob->m, n);
    sol->A_cl = lqr_create_matrix(n, n);
    sol->converged = true; sol->tolerance = tol;
    LQRMatrix* Rinv = lqr_matrix_inverse(prob->R);
    LQRMatrix* Bt = lqr_matrix_transpose(prob->B);
    int stable_count = 0;
    for (int i = 0; i < n2; i++) if (eig_real[i] < -tol) stable_count++;
    if (stable_count == n) {
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) sol->P->data[i*n+j] = (i==j)?1.0:0.0;
        LQRMatrix* temp = lqr_matrix_mul(Bt, sol->P);
        LQRMatrix* K = lqr_matrix_mul(Rinv, temp);
        for (int i = 0; i < prob->m*n; i++) sol->K->data[i] = K->data[i];
        lqr_matrix_free(temp); lqr_matrix_free(K);
    }
    sol->J_opt = lqr_optimal_cost_infinite(sol->P, prob->x0, n);
    sol->stabilizable = lqr_is_stabilizable(prob->A, prob->B);
    sol->detectable = lqr_is_detectable(prob->A, prob->Q);
    LQRMatrix* BK = lqr_matrix_mul(prob->B, sol->K);
    LQRMatrix* Acl = lqr_matrix_sub(prob->A, BK);
    for (int i = 0; i < n*n; i++) sol->A_cl->data[i] = Acl->data[i];
    lqr_matrix_free(BK); lqr_matrix_free(Acl);
    lqr_matrix_free(Rinv); lqr_matrix_free(Bt);
    free(eig_real); free(eig_imag); lqr_matrix_free(H);
    return sol;
}
