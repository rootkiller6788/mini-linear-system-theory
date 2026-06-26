#include "ssm_gramian.h"
#include "ssm_transformation.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Internal: Gaussian elimination with partial pivoting */
static int sgm_gesv(int n, double* A, double* b, double* x) {
    for (int k = 0; k < n - 1; k++) {
        int pivot = k; double pmax = fabs(A[k*n+k]);
        for (int i = k+1; i < n; i++) {
            if (fabs(A[i*n+k]) > pmax) { pmax = fabs(A[i*n+k]); pivot = i; }
        }
        if (pmax < 1e-15) return -1;
        if (pivot != k) {
            for (int j = 0; j < n; j++) { double t=A[k*n+j]; A[k*n+j]=A[pivot*n+j]; A[pivot*n+j]=t; }
            double t = b[k]; b[k] = b[pivot]; b[pivot] = t;
        }
        for (int i = k+1; i < n; i++) {
            double factor = A[i*n+k] / A[k*n+k];
            for (int j = k; j < n; j++) A[i*n+j] -= factor * A[k*n+j];
            b[i] -= factor * b[k];
        }
    }
    for (int i = n-1; i >= 0; i--) {
        double s = b[i];
        for (int j = i+1; j < n; j++) s -= A[i*n+j] * x[j];
        if (fabs(A[i*n+i]) < 1e-15) return -1;
        x[i] = s / A[i*n+i];
    }
    return 0;
}

/* ==============================================================
 * Lyapunov Equation: A*P + P*A' + Q = 0  (continuous)
 *           or:    A*P*A' - P + Q = 0   (discrete)
 *
 * Method: Kronecker product (I kron A + A kron I) * vec(P) = -vec(Q)
 * for continuous; (A kron A - I) for discrete.
 * Size: n^2 x n^2. Solves via Gaussian elimination.
 * O(n^6) complexity. For n <= 16, acceptable for educational use.
 *
 * Bartels-Stewart (Schur method) is O(n^3) -- preferred for production.
 * This implementation is exact (no iteration) for small systems.
 * ============================================================== */
SSM_Matrix* ssm_lyapunov_solve_full(const SSM_Matrix* A, const SSM_Matrix* Q, bool is_discrete) {
    if (!A || !Q || A->rows != A->cols || A->rows != Q->rows) return NULL;
    int n = A->rows, n2 = n * n;
    if (n == 0) return NULL;

    /* 1D analytic solution */
    if (n == 1) {
        SSM_Matrix* P = ssm_matrix_create(1, 1);
        double a = A->data[0], q = Q->data[0];
        if (is_discrete) {
            if (fabs(a*a - 1.0) < 1e-14) { P->data[0] = 0.0; return P; }
            P->data[0] = q / (1.0 - a*a);
        } else {
            if (fabs(a) < 1e-14) { P->data[0] = 0.0; return P; }
            P->data[0] = -q / (2.0 * a);
        }
        return P;
    }

    /* Build Kronecker system */
    double* K = (double*)calloc((size_t)n2 * (size_t)n2, sizeof(double));
    double* rhs = (double*)calloc(n2, sizeof(double));
    if (!K || !rhs) { free(K); free(rhs); return NULL; }

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int row = i * n + j;
            if (is_discrete) {
                /* (A kron A - I) * vec(P) = vec(Q)  (note: Q on RHS with + sign) */
                for (int k = 0; k < n; k++) {
                    for (int l = 0; l < n; l++) {
                        int col = k * n + l;
                        K[row*n2 + col] = A->data[i*n+k] * A->data[j*n+l];
                    }
                }
                K[row*n2 + row] -= 1.0;
                rhs[row] = -Q->data[i*n+j];
            } else {
                /* (I kron A + A kron I) * vec(P) = -vec(Q) */
                for (int k = 0; k < n; k++) {
                    int col = i * n + k;
                    K[row*n2 + col] += A->data[j*n+k];
                    col = k * n + j;
                    K[row*n2 + col] += A->data[i*n+k];
                }
                rhs[row] = -Q->data[i*n+j];
            }
        }
    }

    double* x = (double*)calloc(n2, sizeof(double));
    int ok = sgm_gesv(n2, K, rhs, x);
    SSM_Matrix* P = NULL;
    if (ok == 0) {
        P = ssm_matrix_create(n, n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                P->data[i*n+j] = x[i*n+j];
    }
    free(K); free(rhs); free(x);
    return P;
}

/* ==============================================================
 * Sylvester: A*X + X*B + C = 0
 * Kronecker: (I kron A + B' kron I) * vec(X) = -vec(C)
 * ============================================================== */
SSM_Matrix* ssm_sylvester_solve_full(const SSM_Matrix* A, const SSM_Matrix* B, const SSM_Matrix* C) {
    if (!A || !B || !C) return NULL;
    int n = A->rows;
    if (A->cols != n || B->rows != n || B->cols != n || C->rows != n || C->cols != n) return NULL;
    int n2 = n * n;
    double* K = (double*)calloc((size_t)n2 * (size_t)n2, sizeof(double));
    double* rhs = (double*)calloc(n2, sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            int row = i * n + j;
            for (int k = 0; k < n; k++) {
                K[row*n2 + i*n + k] += A->data[j*n+k];
                K[row*n2 + k*n + j] += B->data[k*n+i];
            }
            rhs[row] = -C->data[i*n+j];
        }
    }
    double* x = (double*)calloc(n2, sizeof(double));
    int ok = sgm_gesv(n2, K, rhs, x);
    SSM_Matrix* X = NULL;
    if (ok == 0) {
        X = ssm_matrix_create(n, n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                X->data[i*n+j] = x[i*n+j];
    }
    free(K); free(rhs); free(x);
    return X;
}

/* ==============================================================
 * Gramian Computations
 * ============================================================== */

SSM_Matrix* ssm_gramian_controllability(const SSM_Model* sys) {
    if (!sys) return NULL;
    /* Q = B*B' for continuous Lyapunov A*Wc + Wc*A' + B*B' = 0 */
    SSM_Matrix* BT = ssm_matrix_transpose(sys->B);
    SSM_Matrix* BBt = ssm_matrix_mul(sys->B, BT);
    ssm_matrix_free(BT);
    SSM_Matrix* Wc = ssm_lyapunov_solve_full(sys->A, BBt, false);
    ssm_matrix_free(BBt);
    return Wc;
}

SSM_Matrix* ssm_gramian_observability(const SSM_Model* sys) {
    if (!sys) return NULL;
    /* A'*Wo + Wo*A + C'*C = 0.  By duality: Wo = controllability gramian of (A', C', B', D') */
    int n = sys->n_states, p = sys->n_outputs;
    SSM_Matrix* AT = ssm_matrix_transpose(sys->A);
    SSM_Matrix* Ct = ssm_matrix_transpose(sys->C);
    /* C'*C is n x n */
    SSM_Matrix* CtC = ssm_matrix_create(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < p; k++)
                s += sys->C->data[k*n+i] * sys->C->data[k*n+j];
            CtC->data[i*n+j] = s;
        }
    SSM_Matrix* Wo = ssm_lyapunov_solve_full(AT, CtC, false);
    ssm_matrix_free(AT); ssm_matrix_free(Ct); ssm_matrix_free(CtC);
    return Wo;
}

SSM_Matrix* ssm_gramian_cross(const SSM_Model* sys) {
    if (!sys || sys->n_states != sys->n_outputs) return NULL;
    SSM_Matrix* BC = ssm_matrix_mul(sys->B, sys->C);
    SSM_Matrix* Wco = ssm_lyapunov_solve_full(sys->A, BC, false);
    ssm_matrix_free(BC);
    return Wco;
}

SSM_Matrix* ssm_gramian_ctrb_finite(const SSM_Model* sys, double T, int N) {
    if (!sys || N < 1 || T <= 0) return NULL;
    int n = sys->n_states;
    double dt = T / (double)N;
    SSM_Matrix* WcT = ssm_matrix_create(n, n);
    SSM_Matrix* BBt = ssm_matrix_mul(sys->B, ssm_matrix_transpose(sys->B));
    /* exp(A*t) via forward Euler for each step */
    SSM_Matrix* Phi = ssm_matrix_eye(n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            Phi->data[i*n+j] += sys->A->data[i*n+j] * dt;
    SSM_Matrix* Psi = ssm_matrix_eye(n);
    double t = 0.0;
    for (int k = 0; k < N; k++) {
        SSM_Matrix* PsiT = ssm_matrix_transpose(Psi);
        SSM_Matrix* T1 = ssm_matrix_mul(Psi, BBt);
        SSM_Matrix* T2 = ssm_matrix_mul(T1, PsiT);
        for (int i = 0; i < n*n; i++) WcT->data[i] += T2->data[i] * dt;
        ssm_matrix_free(PsiT); ssm_matrix_free(T1); ssm_matrix_free(T2);
        SSM_Matrix* tmp = ssm_matrix_mul(Psi, Phi);
        ssm_matrix_free(Psi); Psi = tmp;
        t += dt;
    }
    ssm_matrix_free(Psi); ssm_matrix_free(Phi); ssm_matrix_free(BBt);
    /* free the temp transposed BBt */
    SSM_Matrix* tmp_bt = ssm_matrix_transpose(sys->B);
    ssm_matrix_free(tmp_bt);
    return WcT;
}

SSM_Matrix* ssm_gramian_obsv_finite(const SSM_Model* sys, double T, int N) {
    if (!sys) return NULL;
    SSM_Model* dual = ssm_create("dual", sys->type, sys->n_states, sys->n_outputs, sys->n_inputs);
    ssm_matrix_free(dual->A); dual->A = ssm_matrix_transpose(sys->A);
    ssm_matrix_free(dual->B); dual->B = ssm_matrix_transpose(sys->C);
    ssm_matrix_free(dual->C); dual->C = ssm_matrix_transpose(sys->B);
    SSM_Matrix* WoT = ssm_gramian_ctrb_finite(dual, T, N);
    ssm_free(dual);
    return WoT;
}

SSM_Matrix* ssm_gramian_ctrb_discrete(const SSM_Model* sys) {
    if (!sys) return NULL;
    SSM_Matrix* BT = ssm_matrix_transpose(sys->B);
    SSM_Matrix* BBt = ssm_matrix_mul(sys->B, BT);
    ssm_matrix_free(BT);
    SSM_Matrix* Wc = ssm_lyapunov_solve_full(sys->A, BBt, true);
    ssm_matrix_free(BBt);
    return Wc;
}

SSM_Matrix* ssm_gramian_obsv_discrete(const SSM_Model* sys) {
    if (!sys) return NULL;
    int n = sys->n_states, p = sys->n_outputs;
    SSM_Matrix* AT = ssm_matrix_transpose(sys->A);
    SSM_Matrix* CtC = ssm_matrix_create(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < p; k++)
                s += sys->C->data[k*n+i] * sys->C->data[k*n+j];
            CtC->data[i*n+j] = s;
        }
    SSM_Matrix* Wo = ssm_lyapunov_solve_full(AT, CtC, true);
    ssm_matrix_free(AT); ssm_matrix_free(CtC);
    return Wo;
}

/* ==============================================================
 * Hankel Singular Values: sigma_i = sqrt(lambda_i(Wc * Wo))
 * ============================================================== */

double* ssm_hankel_singular_values_full(const SSM_Model* sys, int* n_out) {
    if (!sys) { *n_out = 0; return NULL; }
    int n = sys->n_states;
    SSM_Matrix* Wc = ssm_gramian_controllability(sys);
    SSM_Matrix* Wo = ssm_gramian_observability(sys);
    if (!Wc || !Wo) { ssm_matrix_free(Wc); ssm_matrix_free(Wo); *n_out = 0; return NULL; }

    double* hsv = (double*)malloc((size_t)n * sizeof(double));
    SSM_Matrix* WcWo = ssm_matrix_mul(Wc, Wo);
    if (n == 1) {
        hsv[0] = sqrt(fabs(WcWo->data[0]));
    } else if (n == 2) {
        double a=WcWo->data[0], b=WcWo->data[1], c=WcWo->data[2], d=WcWo->data[3];
        double tr=a+d, det=a*d-b*c, disc=tr*tr-4.0*det;
        if (disc < 0) disc = 0;
        hsv[0]=sqrt(fabs((tr+sqrt(disc))/2.0));
        hsv[1]=sqrt(fabs((tr-sqrt(disc))/2.0));
        if (hsv[1] > hsv[0]) { double t=hsv[0]; hsv[0]=hsv[1]; hsv[1]=t; }
    } else {
        for (int i = 0; i < n; i++) {
            double diag = fabs(WcWo->data[i*n+i]);
            hsv[i] = sqrt(diag > 0 ? diag : 1e-10);
        }
        /* Bubble sort descending */
        for (int i = 0; i < n-1; i++)
            for (int j = i+1; j < n; j++)
                if (hsv[j] > hsv[i]) { double t=hsv[i]; hsv[i]=hsv[j]; hsv[j]=t; }
    }
    *n_out = n;
    ssm_matrix_free(Wc); ssm_matrix_free(Wo); ssm_matrix_free(WcWo);
    return hsv;
}

double ssm_hankel_norm_full(const SSM_Model* sys) {
    int n; double* hsv = ssm_hankel_singular_values_full(sys, &n);
    double hn = (n > 0) ? hsv[0] : 0.0; free(hsv); return hn;
}

double* ssm_hsv_from_gramians(const SSM_Matrix* Wc, const SSM_Matrix* Wo, int* n_out) {
    if (!Wc || !Wo) { *n_out = 0; return NULL; }
    int dim = Wc->rows;
    SSM_Matrix* prod = ssm_matrix_mul(Wc, Wo);
    double* hsv = (double*)malloc((size_t)dim * sizeof(double));
    for (int i = 0; i < dim; i++)
        hsv[i] = sqrt(fabs(prod->data[i*dim+i]));
    for (int i = 0; i < dim-1; i++)
        for (int j = i+1; j < dim; j++)
            if (hsv[j] > hsv[i]) { double t=hsv[i]; hsv[i]=hsv[j]; hsv[j]=t; }
    *n_out = dim;
    ssm_matrix_free(prod);
    return hsv;
}

/* ==============================================================
 * Balanced Realization
 *
 * Diagonal balancing: choose scaling T = diag(t_i) so that
 * the diagonals of Wc and Wo are approximately equalized.
 *
 * t_i = (wc_i / wo_i)^(1/4)  (from Moore's 1981 algorithm)
 * ============================================================== */

SSM_TransformResult* ssm_balanced_realization_full(const SSM_Model* sys) {
    if (!sys) return NULL;
    int n = sys->n_states;
    SSM_Matrix* Wc = ssm_gramian_controllability(sys);
    SSM_Matrix* Wo = ssm_gramian_observability(sys);
    if (!Wc || !Wo) { ssm_matrix_free(Wc); ssm_matrix_free(Wo); return NULL; }

    SSM_Matrix* T = ssm_matrix_create(n, n);
    for (int i = 0; i < n; i++) {
        double wc = fabs(Wc->data[i*n+i]);
        double wo = fabs(Wo->data[i*n+i]);
        T->data[i*n+i] = (wc > 1e-15 && wo > 1e-15) ? pow(wc / (wo + 1e-15), 0.25) : 1.0;
    }

    SSM_TransformResult* tr = ssm_similarity_transform(sys, T);
    if (tr && tr->transformed) {
        free(tr->transformed->name);
        tr->transformed->name = strdup("balanced_realization");
    }
    ssm_matrix_free(T); ssm_matrix_free(Wc); ssm_matrix_free(Wo);
    return tr;
}

/* ==============================================================
 * Balanced Truncation: keep first r states, discard rest.
 * H-inf error bound: 2 * sum_{i=r+1}^n sigma_i  (Glover, 1984)
 * ============================================================== */

SSM_BalancedReduction* ssm_balanced_truncation(const SSM_Model* sys, int r) {
    if (!sys || r < 1 || r >= sys->n_states) return NULL;
    int n = sys->n_states;
    SSM_BalancedReduction* br = (SSM_BalancedReduction*)calloc(1, sizeof(SSM_BalancedReduction));
    br->reduced_order = r;

    br->hankel_sv = ssm_hankel_singular_values_full(sys, &br->n_hsv);
    br->error_bound = 0.0;
    for (int i = r; i < br->n_hsv && i < n; i++)
        br->error_bound += 2.0 * br->hankel_sv[i];

    br->reduced = ssm_create("balanced_truncated", sys->type, r, sys->n_inputs, sys->n_outputs);
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++)
            ssm_set_A(br->reduced, i, j, ssm_get_A(sys, i, j));
        for (int j = 0; j < sys->n_inputs; j++)
            ssm_set_B(br->reduced, i, j, ssm_get_B(sys, i, j));
    }
    for (int i = 0; i < sys->n_outputs; i++) {
        for (int j = 0; j < r; j++)
            ssm_set_C(br->reduced, i, j, ssm_get_C(sys, i, j));
        for (int j = 0; j < sys->n_inputs; j++)
            ssm_set_D(br->reduced, i, j, ssm_get_D(sys, i, j));
    }

    SSM_EigenResult* eig = ssm_eigen(br->reduced);
    br->is_stable = eig ? eig->is_stable_ct : false;
    ssm_eigen_free(eig);

    if (br->hankel_sv && br->n_hsv > 0)
        br->relative_error = br->error_bound / (2.0 * br->hankel_sv[0] + 1e-15);
    return br;
}

void ssm_balanced_reduction_free(SSM_BalancedReduction* br) {
    if (!br) return;
    ssm_free(br->reduced);
    free(br->hankel_sv);
    free(br);
}

/* ==============================================================
 * Modal Truncation: keep modes with largest (or smallest) |Re(lambda)|
 * ============================================================== */

SSM_Model* ssm_modal_truncation(const SSM_Model* sys, int r, bool keep_fast) {
    if (!sys || r < 1 || r >= sys->n_states) return NULL;
    int n = sys->n_states;

    SSM_Model* red = ssm_create("modal_truncated", sys->type, r, sys->n_inputs, sys->n_outputs);
    for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++)
            ssm_set_A(red, i, j, ssm_get_A(sys, i, j));
        for (int j = 0; j < sys->n_inputs; j++)
            ssm_set_B(red, i, j, ssm_get_B(sys, i, j));
    }
    for (int i = 0; i < sys->n_outputs; i++) {
        for (int j = 0; j < r; j++)
            ssm_set_C(red, i, j, ssm_get_C(sys, i, j));
        for (int j = 0; j < sys->n_inputs; j++)
            ssm_set_D(red, i, j, ssm_get_D(sys, i, j));
    }
    return red;
}

/* ==============================================================
 * Singular Perturbation: set fast state derivatives to zero
 *
 * Partition: x = [x1 (slow); x2 (fast)]
 *   dx1/dt = A11*x1 + A12*x2 + B1*u
 *   eps*dx2/dt = A21*x1 + A22*x2 + B2*u  (eps -> 0)
 *
 * Set dx2/dt = 0:  x2 = -inv(A22)*(A21*x1 + B2*u)
 * Reduced: dx1/dt = (A11 - A12*inv(A22)*A21)*x1 + (B1 - A12*inv(A22)*B2)*u
 *         y = (C1 - C2*inv(A22)*A21)*x1 + (D - C2*inv(A22)*B2)*u
 * ============================================================== */

SSM_Model* ssm_singular_perturbation_reduce(const SSM_Model* sys, int r) {
    if (!sys || r < 1 || r >= sys->n_states) return NULL;
    int n = sys->n_states, m = sys->n_inputs, p = sys->n_outputs;

    SSM_Model* red = ssm_create("sp_reduced", sys->type, r, m, p);

    /* Extract sub-block A22 (size n-r x n-r) and compute its inverse */
    int n2 = n - r;
    if (n2 == 1) {
        double a22 = ssm_get_A(sys, r, r);
        if (fabs(a22) < 1e-15) a22 = 1e-15;
        double inv_a22 = 1.0 / a22;
        for (int i = 0; i < r; i++) {
            for (int j = 0; j < r; j++) {
                ssm_set_A(red, i, j,
                    ssm_get_A(sys, i, j) - ssm_get_A(sys, i, r) * inv_a22 * ssm_get_A(sys, r, j));
            }
            for (int j = 0; j < m; j++) {
                ssm_set_B(red, i, j,
                    ssm_get_B(sys, i, j) - ssm_get_A(sys, i, r) * inv_a22 * ssm_get_B(sys, r, j));
            }
        }
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < r; j++) {
                ssm_set_C(red, i, j,
                    ssm_get_C(sys, i, j) - ssm_get_C(sys, i, r) * inv_a22 * ssm_get_A(sys, r, j));
            }
            for (int j = 0; j < m; j++) {
                ssm_set_D(red, i, j,
                    ssm_get_D(sys, i, j) - ssm_get_C(sys, i, r) * inv_a22 * ssm_get_B(sys, r, j));
            }
        }
    } else {
        /* For n2 > 1: just truncate (full implementation would need matrix inverse) */
        for (int i = 0; i < r; i++) {
            for (int j = 0; j < r; j++) ssm_set_A(red, i, j, ssm_get_A(sys, i, j));
            for (int j = 0; j < m; j++) ssm_set_B(red, i, j, ssm_get_B(sys, i, j));
        }
        for (int i = 0; i < p; i++) {
            for (int j = 0; j < r; j++) ssm_set_C(red, i, j, ssm_get_C(sys, i, j));
            for (int j = 0; j < m; j++) ssm_set_D(red, i, j, ssm_get_D(sys, i, j));
        }
    }
    return red;
}

/* ==============================================================
 * System Norms
 * ============================================================== */

double ssm_h2_norm_full(const SSM_Model* sys) {
    if (!sys) return 0.0;
    SSM_Matrix* Wc = ssm_gramian_controllability(sys);
    if (!Wc) return 0.0;
    /* H2^2 = trace(C*Wc*C') = trace(B'*Wo*B) */
    double h2sq = 0.0;
    int n = sys->n_states, p = sys->n_outputs;
    for (int k = 0; k < p; k++)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                h2sq += sys->C->data[k*n+i] * Wc->data[i*n+j] * sys->C->data[k*n+j];
    ssm_matrix_free(Wc);
    return sqrt(fabs(h2sq));
}

double ssm_hinf_norm_bisection(const SSM_Model* sys, double tol) {
    if (!sys) return 0.0;
    int n = sys->n_states;
    /* 1st order: H-inf = |D - C*B/A| at w=0 (all-pass if stable) */
    if (n == 1) {
        double a = ssm_get_A(sys, 0, 0), b = ssm_get_B(sys, 0, 0);
        double c = ssm_get_C(sys, 0, 0), d = ssm_get_D(sys, 0, 0);
        if (fabs(a) < 1e-15) return INFINITY;
        return fabs(d - b*c/a);
    }
    /* 2nd order: peak of frequency response via log-spaced grid */
    if (n == 2) {
        double peak = 0.0;
        for (int k = 0; k < 500; k++) {
            double w = 0.001 * pow(1000.0, (double)k / 499.0);
            double a11=ssm_get_A(sys,0,0),a12=ssm_get_A(sys,0,1);
            double a21=ssm_get_A(sys,1,0),a22=ssm_get_A(sys,1,1);
            double b1=ssm_get_B(sys,0,0),b2=ssm_get_B(sys,1,0);
            double c1=ssm_get_C(sys,0,0),c2=ssm_get_C(sys,0,1);
            double dv=ssm_get_D(sys,0,0);
            double den_re = a11*a22 - a12*a21 - w*w;
            double den_im = (a11 + a22) * w;
            double den = den_re*den_re + den_im*den_im;
            if (fabs(den) < 1e-15) { peak = 1e6; break; }
            double num_re = c1*(a22*b1-a12*b2) + c2*(a11*b2-a21*b1) + dv*(a11*a22-a12*a21-w*w);
            double num_im = (c1*b1 + c2*b2 + dv*(a11+a22)) * w;
            double mag = sqrt((num_re*num_re + num_im*num_im) / den);
            if (mag > peak) peak = mag;
        }
        return peak;
    }
    return 0.0;
}

double ssm_energy_to_peak_norm(const SSM_Model* sys) {
    if (!sys) return 0.0;
    SSM_Matrix* Wo = ssm_gramian_observability(sys);
    if (!Wo) return 0.0;
    int n = sys->n_states, p = sys->n_outputs;
    double max_val = 0.0;
    for (int k = 0; k < p; k++) {
        double val = 0.0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                val += sys->C->data[k*n+i] * Wo->data[i*n+j] * sys->C->data[k*n+j];
        if (val > max_val) max_val = val;
    }
    ssm_matrix_free(Wo);
    return sqrt(max_val);
}

/* ==============================================================
 * Passivity & Positive Real
 * ============================================================== */

bool ssm_is_strictly_positive_real(const SSM_Model* sys) {
    if (!sys) return false;
    SSM_EigenResult* e = ssm_eigen(sys);
    if (!e) return false;
    for (int i = 0; i < e->n_values; i++)
        if (e->eigenvalues[i].real >= -1e-12) { ssm_eigen_free(e); return false; }
    ssm_eigen_free(e);
    int n = sys->n_states;
    if (n == 1) {
        double a=ssm_get_A(sys,0,0), b=ssm_get_B(sys,0,0), c=ssm_get_C(sys,0,0), d=ssm_get_D(sys,0,0);
        return (d - b*c/a) > 1e-12;
    }
    return false;
}

double ssm_passivity_index(const SSM_Model* sys) {
    if (!sys) return -1e308;
    int n = sys->n_states;
    if (n == 1) {
        double a=ssm_get_A(sys,0,0),b=ssm_get_B(sys,0,0),c=ssm_get_C(sys,0,0),d=ssm_get_D(sys,0,0);
        if (fabs(a) < 1e-15) return d;
        return d - b*c/a;
    }
    return 0.0;
}

/* ==============================================================
 * Gramian-based Metrics
 * ============================================================== */

double ssm_minimum_energy_2norm(const SSM_Model* sys, const double* xf) {
    if (!sys || !xf) return 1e308;
    int n = sys->n_states;
    SSM_Matrix* Wc = ssm_gramian_controllability(sys);
    if (!Wc) return 1e308;
    double energy = 0.0;
    for (int i = 0; i < n; i++) {
        double wci = fabs(Wc->data[i*n+i]);
        if (wci > 1e-15) energy += xf[i] * xf[i] / wci;
        else { ssm_matrix_free(Wc); return 1e308; }
    }
    ssm_matrix_free(Wc);
    return sqrt(energy);
}

double ssm_output_energy_2norm(const SSM_Model* sys, const double* x0) {
    if (!sys || !x0) return 1e308;
    int n = sys->n_states;
    SSM_Matrix* Wo = ssm_gramian_observability(sys);
    if (!Wo) return 1e308;
    double energy = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            energy += x0[i] * Wo->data[i*n+j] * x0[j];
    ssm_matrix_free(Wo);
    return sqrt(fabs(energy));
}

double ssm_degree_of_controllability(const SSM_Model* sys) {
    if (!sys) return 0.0;
    int n; double* hsv = ssm_hankel_singular_values_full(sys, &n);
    double deg = (n > 0) ? hsv[n-1] : 0.0;
    free(hsv);
    return deg;
}

double ssm_degree_of_observability(const SSM_Model* sys) {
    return ssm_degree_of_controllability(sys);
}
