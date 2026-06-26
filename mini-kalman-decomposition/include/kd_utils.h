#ifndef KD_UTILS_H
#define KD_UTILS_H
#include "kd_core.h"

/* ============================================================================
 * Utility Functions — Linear Algebra and System Operations
 *
 * QR decomposition, SVD, linear system solver, discrete-time conversion,
 * similarity transforms, and system interconnection operations.
 * ============================================================================ */

/* QR decomposition: A = Q*R (Q orthogonal, R upper triangular) */
void kd_qr_decomp(KDMatrix* A, KDMatrix** Q, KDMatrix** R);

/* Singular Value Decomposition (SVD) for small matrices:
 * A = U*Sigma*V' using power iteration */
void kd_svd(KDMatrix* A, KDMatrix** U, double** S, KDMatrix** Vt, int* n_s);

/* Solve linear system Ax = b using Gaussian elimination */
double* kd_solve(KDMatrix* A, double* b);

/* Identity, zero, random matrices */
KDMatrix* kd_eye(int n);
KDMatrix* kd_zeros(int rows, int cols);
KDMatrix* kd_random_matrix(int rows, int cols);
KDMatrix* kd_diag(double* vals, int n);

/* Similarity transform: x = Tz transforms (A,B,C) to (TAT^{-1}, TB, CT^{-1}) */
KDSystem* kd_similarity_transform(KDSystem* sys, KDMatrix* T);

/* Discrete-time conversion: c2d using zero-order hold */
KDSystem* kd_c2d(KDSystem* sys, double Ts);

/* System interconnection */
KDSystem* kd_series(KDSystem* G1, KDSystem* G2);
KDSystem* kd_parallel(KDSystem* G1, KDSystem* G2);
KDSystem* kd_feedback(KDSystem* G, KDSystem* H);

/* Step response simulation */
double* kd_step_response(KDSystem* sys, double* t, int n_t, int input_idx, int output_idx);
double* kd_impulse_response(KDSystem* sys, double* t, int n_t, int input_idx, int output_idx);
#endif
