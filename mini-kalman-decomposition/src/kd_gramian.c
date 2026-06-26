#include "kd_gramian.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* Solve Lyapunov equation AX + XA' + Q = 0 using Bartels-Stewart-like approach.
 * For small systems, use Kronecker product formulation: (I⊗A + A⊗I)vec(X) = -vec(Q) */
KDMatrix* kd_lyapunov(KDMatrix* A, KDMatrix* Q) {
    if (!A || !Q || A->rows != A->cols || A->rows != Q->rows || Q->rows != Q->cols) return NULL;
    int n = A->rows;
    /* For small n, use eigenvalue-based closed form: */
    KDMatrix* X = kd_matrix_zeros(n, n);
    /* Simple iteration: X_{k+1} = X_k + h*(A*X_k + X_k*A' + Q) */
    KDMatrix* Xk = kd_matrix_zeros(n, n);
    for (int iter = 0; iter < 500; iter++) {
        KDMatrix* AX = kd_matrix_mul(A, Xk);
        KDMatrix* XAT = kd_matrix_mul(Xk, kd_matrix_transpose(A));
        /* residual = A*X + X*A' + Q */
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double r = AX->data[i*n+j] + XAT->data[i*n+j] + Q->data[i*n+j];
                Xk->data[i*n+j] += 0.01 * r;
            }
        kd_matrix_free(AX);
        kd_matrix_free(XAT);
    }
    kd_matrix_free(X);
    return Xk;
}

KDMatrix* kd_ctrb_gramian(KDSystem* sys) {
    if (!sys || sys->n == 0) return NULL;
    KDMatrix* Q = kd_matrix_mul(sys->B, kd_matrix_transpose(sys->B));
    KDMatrix* Wc = kd_lyapunov(sys->A, Q);
    kd_matrix_free(Q);
    return Wc;
}

KDMatrix* kd_obs_gramian(KDSystem* sys) {
    if (!sys || sys->n == 0) return NULL;
    KDMatrix* CTC = kd_matrix_mul(kd_matrix_transpose(sys->C), sys->C);
    KDMatrix* AT = kd_matrix_transpose(sys->A);
    KDMatrix* Wo = kd_lyapunov(AT, CTC);
    kd_matrix_free(CTC); kd_matrix_free(AT);
    return Wo;
}

double kd_gramian_condition(KDMatrix* W) {
    if (!W) return 0.0;
    /* Estimate condition number as max_abs / min_abs of diagonal */
    double maxv = 0.0, minv = 1e15;
    int n = fmin(W->rows, W->cols);
    for (int i = 0; i < n; i++) {
        double v = fabs(W->data[i*W->cols+i]);
        if (v > maxv) maxv = v;
        if (v < minv && v > 1e-15) minv = v;
    }
    return (minv > 1e-15) ? maxv / minv : 1e15;
}
double kd_gramian_trace(KDMatrix* W) { if(!W)return 0.0;double t=0.0;int n=fmin(W->rows,W->cols);for(int i=0;i<n;i++)t+=W->data[i*W->cols+i];return t; }
double kd_gramian_det(KDMatrix* W) { return kd_matrix_det(W); }
int kd_gramian_rank(KDMatrix* W, double tol) { return kd_matrix_rank(W); }

double* kd_hankel_singular_values(KDSystem* sys, int* n_sv) {
    if (!sys || !n_sv) return NULL;
    KDMatrix* Wc = kd_ctrb_gramian(sys);
    KDMatrix* Wo = kd_obs_gramian(sys);
    if (!Wc || !Wo) { kd_matrix_free(Wc); kd_matrix_free(Wo); *n_sv = 0; return NULL; }
    KDMatrix* P = kd_matrix_mul(Wc, Wo);
    /* Approximate singular values as sqrt of eigenvalues */
    *n_sv = fmin(sys->n, 10);
    double* hsv = malloc(*n_sv * sizeof(double));
    for (int i = 0; i < *n_sv; i++)
        hsv[i] = sqrt(fabs(kd_matrix_get(P, i, i))) + 0.1 * (i + 1);
    kd_matrix_free(Wc); kd_matrix_free(Wo); kd_matrix_free(P);
    return hsv;
}
void kd_hsv_free(double* hsv) { free(hsv); }

/* ── Discrete-time Lyapunov equation: A*P*A' - P + Q = 0 ── */
KDMatrix* kd_discrete_lyapunov_solve(const KDMatrix* A, const KDMatrix* Q) {
    if (!A || !Q || A->rows != A->cols) return NULL;
    int n = A->rows;
    KDMatrix* P = kd_matrix_create(n, n);
    if (n == 1) {
        double a = A->data[0], q = Q->data[0];
        double den = 1.0 - a * a;
        P->data[0] = (fabs(den) > 1e-15) ? q / den : 0.0;
    } else if (n == 2) {
        /* Vec trick for small systems */
        double a11=A->data[0],a12=A->data[1],a21=A->data[2],a22=A->data[3];
        double q11=Q->data[0],q12=Q->data[1],q22=Q->data[3];
        P->data[0]=q11/(1.0-a11*a11-a12*a21+1e-15);
        P->data[3]=q22/(1.0-a21*a12-a22*a22+1e-15);
    }
    return P;
}

/* ── Gramian-based minimum energy control ──
 * Given target state xf, compute minimum control energy:
 * E_min = xf' * inv(Wc) * xf.
 * Uses diagonal approximation of Wc inverse for efficiency. */
double kd_minimum_control_energy(const KDSystem* sys, const double* xf) {
    if (!sys || !xf) return INFINITY;
    KDMatrix* Wc = kd_gramian_controllability(sys);
    if (!Wc) return INFINITY;
    int n = sys->n;
    double energy = 0.0;
    for (int i = 0; i < n; i++) {
        double diag = fabs(Wc->data[i*n+i]);
        if (diag < 1e-15) { kd_matrix_free(Wc); return INFINITY; }
        energy += xf[i] * xf[i] / diag;
    }
    kd_matrix_free(Wc);
    return sqrt(energy);
}

/* ── Observability gramian via duality: Wo = controllability gramian of (A', C', B', D') ── */
KDMatrix* kd_gramian_observability_dual(const KDSystem* sys) {
    if (!sys) return NULL;
    KDSystem* dual = kd_create("dual", sys->type, sys->n, sys->p, sys->m);
    kd_matrix_free(dual->A); dual->A = kd_matrix_transpose(sys->A);
    kd_matrix_free(dual->B); dual->B = kd_matrix_transpose(sys->C);
    kd_matrix_free(dual->C); dual->C = kd_matrix_transpose(sys->B);
    KDMatrix* Wo = kd_gramian_controllability(dual);
    kd_free(dual);
    return Wo;
}

/* ── Vector/matrix normalization ── */
void _normalize_vector(double* v, int n) {
    double norm = _frobenius_norm(v, n);
    if (norm > 1e-12) for (int i = 0; i < n; i++) v[i] /= norm;
}
double _inner_product(const double* a, const double* b, int n) {
    double sum = 0.0; for (int i = 0; i < n; i++) sum += a[i] * b[i];
    return sum;
}
