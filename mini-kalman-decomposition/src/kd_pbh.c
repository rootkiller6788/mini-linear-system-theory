#include "kd_core.h"
#include "kd_controllability.h"
#include "kd_observability.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============================================================================
 * Popov-Belevitch-Hautus (PBH) Tests & Modal Analysis
 *
 * The PBH tests provide necessary and sufficient conditions for
 * controllability and observability in terms of the system's
 * eigenvalues and eigenvectors.
 *
 * PBH Controllability Test:
 *   (A, B) is controllable iff rank([lambda*I - A,  B]) = n
 *   for all eigenvalues lambda of A.
 *
 * PBH Observability Test:
 *   (C, A) is observable iff rank([lambda*I - A; C]) = n
 *   for all eigenvalues lambda of A.
 *
 * These are more numerically robust than the Kalman rank condition
 * for systems with high-dimensional state spaces.
 *
 * Based on: Kailath (1980) Linear Systems,
 * Antsaklis & Michel (2006) A Linear Systems Primer
 * ============================================================================ */

/* ---------- Eigenvalue Computation (QR Algorithm) ---------- */

/* Compute eigenvalues of A[n*n] using the basic QR algorithm.
 * A is modified (destroyed) during computation.
 * eig_real[n], eig_imag[n] output arrays.
 * max_iter: maximum QR iterations (typically 100*n).
 * Returns number of converged eigenvalues. */
int kd_eigenvalues_qr(double* A, int n, double* eig_real,
                       double* eig_imag, int max_iter) {
    if (!A || !eig_real || !eig_imag || n <= 0) return 0;
    /* Copy A to working matrix H (Hessenberg form would be better,
     * but we use direct QR on A for simplicity) */
    double* H = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (!H) return 0;
    memcpy(H, A, (size_t)(n * n) * sizeof(double));

    int converged = 0;
    for (int iter = 0; iter < max_iter && converged < n; iter++) {
        /* QR decomposition of H (using modified Gram-Schmidt) */
        double* Q = (double*)malloc((size_t)(n * n) * sizeof(double));
        double* R = (double*)calloc((size_t)(n * n), sizeof(double));
        if (!Q || !R) { free(Q); free(R); break; }

        /* Copy H into temporary for QR */
        double* H_copy = (double*)malloc((size_t)(n * n) * sizeof(double));
        if (!H_copy) { free(Q); free(R); break; }
        memcpy(H_copy, H, (size_t)(n * n) * sizeof(double));

        /* Gram-Schmidt orthogonalization */
        for (int k = 0; k < n; k++) {
            /* Compute norm of column k */
            double norm = 0.0;
            for (int i = 0; i < n; i++)
                norm += H_copy[i * n + k] * H_copy[i * n + k];
            norm = sqrt(norm);
            R[k * n + k] = norm;
            if (norm > 1e-15) {
                for (int i = 0; i < n; i++)
                    Q[i * n + k] = H_copy[i * n + k] / norm;
            } else {
                for (int i = 0; i < n; i++) Q[i * n + k] = 0.0;
                Q[k * n + k] = 1.0;
            }
            /* Subtract projection from remaining columns */
            for (int j = k + 1; j < n; j++) {
                double dot = 0.0;
                for (int i = 0; i < n; i++)
                    dot += Q[i * n + k] * H_copy[i * n + j];
                R[k * n + j] = dot;
                for (int i = 0; i < n; i++)
                    H_copy[i * n + j] -= dot * Q[i * n + k];
            }
        }
        free(H_copy);

        /* H_new = R * Q */
        double* H_new = (double*)calloc((size_t)(n * n), sizeof(double));
        if (H_new) {
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    for (int k = 0; k < n; k++)
                        H_new[i * n + j] += R[i * n + k] * Q[k * n + j];
            memcpy(H, H_new, (size_t)(n * n) * sizeof(double));
            free(H_new);
        }

        free(Q); free(R);

        /* Check subdiagonal convergence */
        converged = 0;
        for (int i = n - 1; i >= 1; i--) {
            if (fabs(H[i * n + i - 1]) < 1e-10) {
                /* This eigenvalue is converged */
                /* Extract from 1x1 or 2x2 diagonal block */
                converged++;
            }
        }
    }

    /* Extract eigenvalues from diagonal (approximation) */
    for (int i = 0; i < n; i++) {
        eig_real[i] = H[i * n + i];
        eig_imag[i] = 0.0;
        /* Check for 2x2 block on subdiagonal */
        if (i < n - 1 && fabs(H[(i+1) * n + i]) > 1e-10) {
            double a = H[i * n + i], b = H[i * n + i + 1];
            double c = H[(i+1) * n + i], d = H[(i+1) * n + i + 1];
            double tr = a + d, det = a * d - b * c;
            double disc = tr * tr - 4.0 * det;
            if (disc >= 0) {
                double sq = sqrt(disc);
                eig_real[i] = (tr + sq) / 2.0;
                eig_real[i+1] = (tr - sq) / 2.0;
            } else {
                eig_real[i] = eig_real[i+1] = tr / 2.0;
                eig_imag[i] = sqrt(-disc) / 2.0;
                eig_imag[i+1] = -eig_imag[i];
            }
            i++; /* Skip the paired eigenvalue */
        }
    }
    free(H);
    return converged;
}

/* ---------- PBH Controllability Test ---------- */

/* PBH controllability test for a specific eigenvalue lambda.
 * Constructs M = [lambda*I - A,  B] and checks rank.
 * Returns 1 if rank(M) == n (controllable at this eigenvalue). */
int kd_pbh_controllability_test(double* A, double* B, int n, int m,
                                  double lambda_re, double lambda_im) {
    if (!A || !B || n <= 0 || m <= 0) return 0;
    /* Build M = [lambda*I - A, B] of size n x (n+m) */
    int cols = n + m;
    double* M = (double*)malloc((size_t)(n * cols) * sizeof(double));
    if (!M) return 0;
    /* Fill M */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            M[i * cols + j] = -A[i * n + j];
            if (i == j) M[i * cols + j] += lambda_re;
        }
        for (int j = 0; j < m; j++)
            M[i * cols + n + j] = B[i * m + j];
    }
    /* Rank via counting non-zero rows after Gaussian elimination */
    int rank = 0;
    for (int col = 0; col < cols && rank < n; col++) {
        /* Find pivot */
        int pivot_row = -1;
        for (int row = rank; row < n; row++) {
            if (fabs(M[row * cols + col]) > 1e-10) {
                pivot_row = row; break;
            }
        }
        if (pivot_row < 0) continue;
        /* Swap rows */
        if (pivot_row != rank) {
            for (int j = 0; j < cols; j++) {
                double t = M[rank * cols + j];
                M[rank * cols + j] = M[pivot_row * cols + j];
                M[pivot_row * cols + j] = t;
            }
        }
        /* Eliminate below */
        double pv = M[rank * cols + col];
        for (int row = rank + 1; row < n; row++) {
            double factor = M[row * cols + col] / pv;
            for (int j = col; j < cols; j++)
                M[row * cols + j] -= factor * M[rank * cols + j];
        }
        rank++;
    }
    free(M);
    return (rank == n) ? 1 : 0;
}

/* Full PBH controllability test: checks ALL eigenvalues.
 * Fills uncontrollable_eig[] (caller alloc, size n) with 1 if
 * the corresponding eigenvalue mode is uncontrollable.
 * Returns number of uncontrollable modes found. */
int kd_pbh_controllability_full(double* A, double* B, int n, int m,
                                  int* uncontrollable_eig) {
    if (!A || !B || !uncontrollable_eig || n <= 0) return 0;
    /* Compute eigenvalues */
    double* A_copy = (double*)malloc((size_t)(n * n) * sizeof(double));
    double* eig_r = (double*)malloc((size_t)n * sizeof(double));
    double* eig_i = (double*)malloc((size_t)n * sizeof(double));
    if (!A_copy || !eig_r || !eig_i) {
        free(A_copy); free(eig_r); free(eig_i); return 0;
    }
    memcpy(A_copy, A, (size_t)(n * n) * sizeof(double));
    kd_eigenvalues_qr(A_copy, n, eig_r, eig_i, n * 100);

    int n_uncontrollable = 0;
    for (int i = 0; i < n; i++) {
        int ctrl = kd_pbh_controllability_test(A, B, n, m,
                                                eig_r[i], eig_i[i]);
        uncontrollable_eig[i] = ctrl ? 0 : 1;
        if (!ctrl) n_uncontrollable++;
    }
    free(A_copy); free(eig_r); free(eig_i);
    return n_uncontrollable;
}

/* ---------- PBH Observability Test ---------- */

/* PBH observability test for a specific eigenvalue lambda.
 * Constructs M = [lambda*I - A; C] and checks rank.
 * Size: (n+p) x n. Returns 1 if rank(M) == n. */
int kd_pbh_observability_test(double* A, double* C, int n, int p,
                                double lambda_re, double lambda_im) {
    if (!A || !C || n <= 0 || p <= 0) return 0;
    int rows = n + p;
    double* M = (double*)malloc((size_t)(rows * n) * sizeof(double));
    if (!M) return 0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            M[i * n + j] = -A[i * n + j];
            if (i == j) M[i * n + j] += lambda_re;
        }
    }
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            M[(n + i) * n + j] = C[i * n + j];
    /* Gaussian elimination for rank */
    int rank = 0;
    for (int col = 0; col < n && rank < rows; col++) {
        int pr = -1;
        for (int row = rank; row < rows; row++) {
            if (fabs(M[row * n + col]) > 1e-10) {
                pr = row; break;
            }
        }
        if (pr < 0) continue;
        if (pr != rank)
            for (int j = 0; j < n; j++) {
                double t = M[rank * n + j];
                M[rank * n + j] = M[pr * n + j];
                M[pr * n + j] = t;
            }
        double pv = M[rank * n + col];
        for (int row = rank + 1; row < rows; row++) {
            double f = M[row * n + col] / pv;
            for (int j = col; j < n; j++)
                M[row * n + j] -= f * M[rank * n + j];
        }
        rank++;
    }
    free(M);
    return (rank == n) ? 1 : 0;
}

/* Full PBH observability test. Fills unobservable_eig[].
 * Returns number of unobservable modes. */
int kd_pbh_observability_full(double* A, double* C, int n, int p,
                                int* unobservable_eig) {
    if (!A || !C || !unobservable_eig || n <= 0) return 0;
    double* A_copy = (double*)malloc((size_t)(n * n) * sizeof(double));
    double* eig_r = (double*)malloc((size_t)n * sizeof(double));
    double* eig_i = (double*)malloc((size_t)n * sizeof(double));
    if (!A_copy || !eig_r || !eig_i) {
        free(A_copy); free(eig_r); free(eig_i); return 0;
    }
    memcpy(A_copy, A, (size_t)(n * n) * sizeof(double));
    kd_eigenvalues_qr(A_copy, n, eig_r, eig_i, n * 100);

    int n_unobs = 0;
    for (int i = 0; i < n; i++) {
        int obs = kd_pbh_observability_test(A, C, n, p,
                                              eig_r[i], eig_i[i]);
        unobservable_eig[i] = obs ? 0 : 1;
        if (!obs) n_unobs++;
    }
    free(A_copy); free(eig_r); free(eig_i);
    return n_unobs;
}

/* ---------- Print ---------- */

void kd_pbh_print_results(int* mode_status, int n, const char* mode_type) {
    if (!mode_status) return;
    printf("PBH %s Test Results:\n", mode_type);
    for (int i = 0; i < n; i++)
        printf("  Mode %d: %s\n", i,
               mode_status[i] ? "UNCONTROLLABLE/UNOBSERVABLE" : "OK");
}
