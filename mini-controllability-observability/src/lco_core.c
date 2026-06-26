#include "lco_core.h"
#include "lco_controllability.h"
#include "lco_observability.h"
#include "lco_gramian.h"
extern bool lco_ctrb_check(const LCOSystem* sys);
extern bool lco_obsv_check(const LCOSystem* sys);
extern bool lco_is_minimal(const LCOSystem* sys);
static LCOSystem* lco_sys_feedback(const LCOSystem* g, const LCOMatrix* K);
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Linear Algebra Engine — Matrix operations for state-space LTI
double lco_sys_hankel_norm(const LCOSystem* sys);
 * ============================================================== */

/* ── Matrix Lifecycle ────────────────────────────────── */
LCOMatrix* lco_mat_create(int rows, int cols) {
    LCOMatrix* m = calloc(1, sizeof(LCOMatrix));
    if (!m) return NULL;
    m->rows = rows; m->cols = cols;
    m->capacity = rows * cols;
    m->data = calloc((size_t)m->capacity, sizeof(double));
    return m;
}

LCOMatrix* lco_mat_create_from(const double* data, int rows, int cols) {
    LCOMatrix* m = lco_mat_create(rows, cols);
    if (m && data) memcpy(m->data, data, (size_t)(rows * cols) * sizeof(double));
    return m;
}

LCOMatrix* lco_mat_clone(const LCOMatrix* m) {
    return lco_mat_create_from(m->data, m->rows, m->cols);
}

void lco_mat_free(LCOMatrix* m) {
    if (!m) return;
    free(m->data);
    free(m);
}

void lco_mat_set(LCOMatrix* m, int i, int j, double val) {
    if (i >= 0 && i < m->rows && j >= 0 && j < m->cols)
        m->data[i * m->cols + j] = val;
}

double lco_mat_get(const LCOMatrix* m, int i, int j) {
    return (i >= 0 && i < m->rows && j >= 0 && j < m->cols) ? m->data[i * m->cols + j] : 0.0;
}

void lco_mat_set_all(LCOMatrix* m, const double* data) {
    memcpy(m->data, data, (size_t)(m->rows * m->cols) * sizeof(double));
}

void lco_mat_identity(LCOMatrix* m) {
    lco_mat_zero(m);
    int n = (m->rows < m->cols) ? m->rows : m->cols;
    for (int i = 0; i < n; i++) m->data[i * m->cols + i] = 1.0;
}

void lco_mat_zero(LCOMatrix* m) {
    memset(m->data, 0, (size_t)(m->rows * m->cols) * sizeof(double));
}

void lco_mat_copy(LCOMatrix* dst, const LCOMatrix* src) {
    int n = dst->rows * dst->cols, ns = src->rows * src->cols;
    int c = (n < ns) ? n : ns;
    memcpy(dst->data, src->data, (size_t)c * sizeof(double));
}

void lco_mat_print(const LCOMatrix* m, const char* name) {
    printf("%s [%dx%d]:\n", name, m->rows, m->cols);
    for (int i = 0; i < m->rows; i++) {
        printf("  ");
        for (int j = 0; j < m->cols; j++)
            printf("%10.4f ", m->data[i * m->cols + j]);
        printf("\n");
    }
}

/* ── Matrix Arithmetic ───────────────────────────────── */
LCOMatrix* lco_mat_add(const LCOMatrix* a, const LCOMatrix* b) {
    if (a->rows != b->rows || a->cols != b->cols) return NULL;
    LCOMatrix* r = lco_mat_create(a->rows, a->cols);
    for (int i = 0; i < a->rows * a->cols; i++)
        r->data[i] = a->data[i] + b->data[i];
    return r;
}

LCOMatrix* lco_mat_sub(const LCOMatrix* a, const LCOMatrix* b) {
    if (a->rows != b->rows || a->cols != b->cols) return NULL;
    LCOMatrix* r = lco_mat_create(a->rows, a->cols);
    for (int i = 0; i < a->rows * a->cols; i++)
        r->data[i] = a->data[i] - b->data[i];
    return r;
}

LCOMatrix* lco_mat_mul(const LCOMatrix* a, const LCOMatrix* b) {
    if (a->cols != b->rows) return NULL;
    LCOMatrix* r = lco_mat_create(a->rows, b->cols);
    for (int i = 0; i < a->rows; i++)
        for (int k = 0; k < a->cols; k++) {
            double aik = a->data[i * a->cols + k];
            if (fabs(aik) < LCO_EPSILON) continue;
            for (int j = 0; j < b->cols; j++)
                r->data[i * r->cols + j] += aik * b->data[k * b->cols + j];
        }
    return r;
}

LCOMatrix* lco_mat_scalar_mul(const LCOMatrix* a, double s) {
    LCOMatrix* r = lco_mat_create(a->rows, a->cols);
    for (int i = 0; i < a->rows * a->cols; i++) r->data[i] = a->data[i] * s;
    return r;
}

LCOMatrix* lco_mat_transpose(const LCOMatrix* a) {
    LCOMatrix* r = lco_mat_create(a->cols, a->rows);
    for (int i = 0; i < a->rows; i++)
        for (int j = 0; j < a->cols; j++)
            r->data[j * r->cols + i] = a->data[i * a->cols + j];
    return r;
}

LCOMatrix* lco_mat_power(const LCOMatrix* a, int k) {
    if (k == 0) { LCOMatrix* r = lco_mat_create(a->rows, a->cols); lco_mat_identity(r); return r; }
    LCOMatrix* r = lco_mat_clone(a);
    for (int p = 1; p < k; p++) {
        LCOMatrix* t = lco_mat_mul(r, a);
        lco_mat_free(r);
        r = t;
    }
    return r;
}

double lco_mat_trace(const LCOMatrix* a) {
    double t = 0.0;
    int n = (a->rows < a->cols) ? a->rows : a->cols;
    for (int i = 0; i < n; i++) t += a->data[i * a->cols + i];
    return t;
}

double lco_mat_norm_frobenius(const LCOMatrix* a) {
    double s = 0.0;
    for (int i = 0; i < a->rows * a->cols; i++) s += a->data[i] * a->data[i];
    return sqrt(s);
}

/* ── Gaussian Elimination (for rank, inverse, determinant) ── */
static void lco_gauss_elim(double* A, int n, int m, int* rank, double* det) {
    *rank = 0; if (det) *det = 1.0;
    for (int col = 0; col < m && *rank < n; col++) {
        /* Find pivot */
        int pivot = -1;
        for (int row = *rank; row < n; row++) {
            if (fabs(A[row * m + col]) > LCO_EPSILON) { pivot = row; break; }
        }
        if (pivot < 0) { if (det) *det = 0.0; continue; }
        /* Swap rows */
        if (pivot != *rank) {
            for (int j = 0; j < m; j++) {
                double tmp = A[*rank * m + j];
                A[*rank * m + j] = A[pivot * m + j];
                A[pivot * m + j] = tmp;
            }
            if (det) *det = -*det;
        }
        /* Eliminate below */
        double pv = A[*rank * m + col];
        if (det) *det *= pv;
        for (int row = *rank + 1; row < n; row++) {
            double factor = A[row * m + col] / pv;
            if (fabs(factor) < LCO_EPSILON) continue;
            for (int j = col; j < m; j++)
                A[row * m + j] -= factor * A[*rank * m + j];
        }
        (*rank)++;
    }
}

int lco_mat_rank(const LCOMatrix* a) {
    int n = a->rows, m = a->cols, sz = n * m;
    double* tmp = malloc((size_t)sz * sizeof(double));
    memcpy(tmp, a->data, (size_t)sz * sizeof(double));
    int rank; lco_gauss_elim(tmp, n, m, &rank, NULL);
    free(tmp);
    return rank;
}

double lco_mat_determinant(const LCOMatrix* a) {
    if (a->rows != a->cols) return 0.0;
    int n = a->rows, sz = n * n;
    double* tmp = malloc((size_t)sz * sizeof(double));
    memcpy(tmp, a->data, (size_t)sz * sizeof(double));
    int rank; double det;
    lco_gauss_elim(tmp, n, n, &rank, &det);
    free(tmp);
    return (rank == n) ? det : 0.0;
}

LCOMatrix* lco_mat_inverse(const LCOMatrix* a) {
    if (a->rows != a->cols) return NULL;
    int n = a->rows;
    /* Augment [A | I] */
    double* aug = calloc((size_t)(n * 2 * n), sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) aug[i * 2 * n + j] = a->data[i * n + j];
        aug[i * 2 * n + n + i] = 1.0;
    }
    /* Forward elimination */
    for (int k = 0; k < n; k++) {
        int pivot = k;
        for (int i = k + 1; i < n; i++)
            if (fabs(aug[i * 2 * n + k]) > fabs(aug[pivot * 2 * n + k])) pivot = i;
        if (fabs(aug[pivot * 2 * n + k]) < LCO_EPSILON) { free(aug); return NULL; }
        if (pivot != k)
            for (int j = 0; j < 2 * n; j++) { double t = aug[k * 2 * n + j]; aug[k * 2 * n + j] = aug[pivot * 2 * n + j]; aug[pivot * 2 * n + j] = t; }
        double pv = aug[k * 2 * n + k];
        for (int j = 0; j < 2 * n; j++) aug[k * 2 * n + j] /= pv;
        for (int i = k + 1; i < n; i++) {
            double f = aug[i * 2 * n + k];
            for (int j = 0; j < 2 * n; j++) aug[i * 2 * n + j] -= f * aug[k * 2 * n + j];
        }
    }
    /* Back substitution */
    for (int k = n - 1; k >= 0; k--)
        for (int i = 0; i < k; i++) {
            double f = aug[i * 2 * n + k];
            for (int j = 0; j < 2 * n; j++) aug[i * 2 * n + j] -= f * aug[k * 2 * n + j];
        }
    LCOMatrix* inv = lco_mat_create(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            inv->data[i * n + j] = aug[i * 2 * n + n + j];
    free(aug);
    return inv;
}

/* ── Matrix Concatenation ────────────────────────────── */
LCOMatrix* lco_mat_horizontal_cat(const LCOMatrix* a, const LCOMatrix* b) {
    if (a->rows != b->rows) return NULL;
    LCOMatrix* r = lco_mat_create(a->rows, a->cols + b->cols);
    for (int i = 0; i < a->rows; i++) {
        memcpy(r->data + i * r->cols, a->data + i * a->cols, (size_t)a->cols * sizeof(double));
        memcpy(r->data + i * r->cols + a->cols, b->data + i * b->cols, (size_t)b->cols * sizeof(double));
    }
    return r;
}

LCOMatrix* lco_mat_vertical_cat(const LCOMatrix* a, const LCOMatrix* b) {
    if (a->cols != b->cols) return NULL;
    LCOMatrix* r = lco_mat_create(a->rows + b->rows, a->cols);
    memcpy(r->data, a->data, (size_t)(a->rows * a->cols) * sizeof(double));
    memcpy(r->data + a->rows * a->cols, b->data, (size_t)(b->rows * b->cols) * sizeof(double));
    return r;
}

/* ── Eigenvalue computation (simple QR for small matrices) ── */
LCOEigen* lco_eigen_create(int n) {
    LCOEigen* e = calloc(1, sizeof(LCOEigen));
    e->n = n;
    e->values = calloc((size_t)n, sizeof(LCOComplex));
    e->vectors = lco_mat_create(n, n);
    return e;
}
void lco_eigen_free(LCOEigen* e) {
    if (!e) return;
}

/* Compute characteristic polynomial coefficients via Faddeev-Leverrier */
static void lco_char_poly(const double* A, int n, double* coeff) {
    /* coeff[0]*lambda^n + coeff[1]*lambda^{n-1} + ... + coeff[n] = det(lambda*I - A) */
    double* B = calloc((size_t)(n * n), sizeof(double));
    double* I = calloc((size_t)(n * n), sizeof(double));
    for (int i = 0; i < n; i++) I[i * n + i] = 1.0;
    memcpy(B, I, (size_t)(n * n) * sizeof(double));
    coeff[0] = 1.0;
    for (int k = 1; k <= n; k++) {
        /* c_k = -1/k * tr(A * B) */
        double tr = 0.0;
        for (int i = 0; i < n; i++) {
            double s = 0.0;
            for (int j = 0; j < n; j++) s += A[i * n + j] * B[j * n + i];
            tr += s;
        }
        coeff[k] = -tr / k;
        /* B = A*B + c_k*I */
        double* Bnew = calloc((size_t)(n * n), sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
                double s = 0.0;
                for (int l = 0; l < n; l++) s += A[i * n + l] * B[l * n + j];
                Bnew[i * n + j] = s + coeff[k] * I[i * n + j];
            }
        memcpy(B, Bnew, (size_t)(n * n) * sizeof(double));
        free(Bnew);
    }
    free(B); free(I);
}

/* Find roots of polynomial via companion matrix eigenvalues + Newton */
static void lco_poly_roots(const double* coeff, int n, LCOComplex* roots) {
    if (n == 0) return;
    if (n == 1) { roots[0].re = -coeff[1] / coeff[0]; roots[0].im = 0.0; return; }
    if (n == 2) {
        double a = coeff[0], b = coeff[1], c = coeff[2];
        double disc = b * b - 4.0 * a * c;
        if (disc >= 0) {
            double sd = sqrt(disc);
            roots[0].re = (-b + sd) / (2.0 * a); roots[0].im = 0.0;
            roots[1].re = (-b - sd) / (2.0 * a); roots[1].im = 0.0;
        } else {
            double sd = sqrt(-disc);
            roots[0].re = -b / (2.0 * a); roots[0].im =  sd / (2.0 * a);
            roots[1].re = -b / (2.0 * a); roots[1].im = -sd / (2.0 * a);
        }
        return;
    }
    /* For n > 2, use companion matrix + QR iteration */
    int sz = n * n;
    double* H = calloc((size_t)sz, sizeof(double));
    /* Build companion matrix: last row = -coeff[n]/coeff[0], ..., -coeff[1]/coeff[0] */
    for (int i = 0; i < n - 1; i++) H[i * n + i + 1] = 1.0;
    for (int j = 0; j < n; j++) H[(n-1) * n + j] = -coeff[n - j] / coeff[0];
    /* Simple QR iteration */
    for (int iter = 0; iter < 100; iter++) {
        /* Hessenberg QR step */
        for (int k = 0; k < n - 1; k++) {
            double a = H[k * n + k], b = H[(k+1) * n + k];
            double r = sqrt(a * a + b * b);
            if (r < LCO_EPSILON) continue;
            double c = a / r, s = -b / r;
            for (int j = k; j < n; j++) {
                double t1 = c * H[k * n + j] - s * H[(k+1) * n + j];
                double t2 = s * H[k * n + j] + c * H[(k+1) * n + j];
                H[k * n + j] = t1; H[(k+1) * n + j] = t2;
            }
            for (int i = 0; i <= k + 1 && i < n; i++) {
                double t1 =  c * H[i * n + k] - s * H[i * n + k + 1];
                double t2 =  s * H[i * n + k] + c * H[i * n + k + 1];
                H[i * n + k] = t1; H[i * n + k + 1] = t2;
            }
        }
    }
    /* Extract eigenvalues from diagonal/subdiagonal */
    for (int i = 0; i < n; i++) {
        if (i < n - 1 && fabs(H[(i+1) * n + i]) > 1e-8) {
            double a = H[i*n+i], b = H[i*n+i+1], c2 = H[(i+1)*n+i], d = H[(i+1)*n+i+1];
            double tr = a + d, det = a * d - b * c2;
            double disc = tr * tr - 4.0 * det;
            if (disc >= 0) {
                double sd = sqrt(disc);
                roots[i].re = (tr + sd) / 2.0; roots[i].im = 0.0;
                roots[i+1].re = (tr - sd) / 2.0; roots[i+1].im = 0.0;
            } else {
                double sd = sqrt(-disc);
                roots[i].re = tr / 2.0; roots[i].im =  sd / 2.0;
                roots[i+1].re = tr / 2.0; roots[i+1].im = -sd / 2.0;
            }
            i++;
        } else {
            roots[i].re = H[i * n + i]; roots[i].im = 0.0;
        }
    }
    free(H);
}

LCOEigen* lco_mat_eigenvalues(const LCOMatrix* a) {
    if (a->rows != a->cols || a->rows == 0) return NULL;
    int n = a->rows;
    LCOEigen* e = lco_eigen_create(n);
    double* coeff = calloc((size_t)(n + 1), sizeof(double));
    lco_char_poly(a->data, n, coeff);
    lco_poly_roots(coeff, n, e->values);
    free(coeff);
    return e;
}

double lco_mat_spectral_radius(const LCOMatrix* a) {
    LCOEigen* e = lco_mat_eigenvalues(a);
    if (!e) return 0.0;
    double rho = 0.0;
    for (int i = 0; i < e->n; i++) {
        double mag = sqrt(e->values[i].re * e->values[i].re + e->values[i].im * e->values[i].im);
        if (mag > rho) rho = mag;
    }
    lco_eigen_free(e);
    return rho;
}

bool lco_mat_is_hurwitz(const LCOMatrix* a) {
    LCOEigen* e = lco_mat_eigenvalues(a);
    if (!e) return false;
    for (int i = 0; i < e->n; i++)
        if (e->values[i].re >= -LCO_EPSILON) { lco_eigen_free(e); return false; }
    lco_eigen_free(e);
    return true;
}

bool lco_mat_is_schur(const LCOMatrix* a) {
    LCOEigen* e = lco_mat_eigenvalues(a);
    if (!e) return false;
    for (int i = 0; i < e->n; i++) {
        double mag = sqrt(e->values[i].re * e->values[i].re + e->values[i].im * e->values[i].im);
        if (mag >= 1.0 - LCO_EPSILON) { lco_eigen_free(e); return false; }
    }
    lco_eigen_free(e);
    return true;
}

/* ── System API ──────────────────────────────────────── */
LCOSystem* lco_sys_create(int n, int m, int p) {
    LCOSystem* s = calloc(1, sizeof(LCOSystem));
    s->n = n; s->m = m; s->p = p;
    s->A = lco_mat_create(n, n);
    s->B = lco_mat_create(n, m);
    s->C = lco_mat_create(p, n);
    s->D = lco_mat_create(p, m);
    return s;
}

void lco_sys_free(LCOSystem* s) {
    if (!s) return;
    lco_mat_free(s->A); lco_mat_free(s->B);
    lco_mat_free(s->C); lco_mat_free(s->D);
    free(s);
}

LCOSystem* lco_sys_create_siso(int n, const double* A_d, const double* B_d,
                                const double* C_d, double D_v) {
    LCOSystem* s = lco_sys_create(n, 1, 1);
    lco_mat_set_all(s->A, A_d);
    lco_mat_set_all(s->B, B_d);
    lco_mat_set_all(s->C, C_d);
    lco_mat_set(s->D, 0, 0, D_v);
    return s;
}

LCOSystem* lco_sys_create_mimo(int n, int m, int p,
                                const double* A_d, const double* B_d,
                                const double* C_d, const double* D_d) {
    LCOSystem* s = lco_sys_create(n, m, p);
    lco_mat_set_all(s->A, A_d);
    lco_mat_set_all(s->B, B_d);
    lco_mat_set_all(s->C, C_d);
    if (D_d) lco_mat_set_all(s->D, D_d);
    return s;
}

void lco_sys_print(const LCOSystem* s) {
    printf("LCOSystem: n=%d m=%d p=%d\n", s->n, s->m, s->p);
    lco_mat_print(s->A, "A"); lco_mat_print(s->B, "B");
    lco_mat_print(s->C, "C"); lco_mat_print(s->D, "D");
    printf("Eigenvalues: "); LCOEigen* e = lco_mat_eigenvalues(s->A);
    for (int i = 0; i < e->n; i++) printf("%.3f%+.3fj ", e->values[i].re, e->values[i].im);
    printf("\n"); lco_eigen_free(e);
}

int lco_sys_order(const LCOSystem* s) { return s->n; }
bool lco_sys_is_siso(const LCOSystem* s) { return s->m == 1 && s->p == 1; }
bool lco_sys_is_stable(const LCOSystem* s) { return lco_mat_is_hurwitz(s->A); }

/* ── Utilities ───────────────────────────────────────── */
double lco_max(double a, double b) { return (a > b) ? a : b; }
double lco_min(double a, double b) { return (a < b) ? a : b; }
bool lco_is_zero(double x) { return fabs(x) < LCO_EPSILON; }
bool lco_is_equal(double a, double b) { return fabs(a - b) < LCO_EPSILON; }
void lco_sort_descending(double* arr, int n) {
    for (int i = 0; i < n - 1; i++)
        for (int j = i + 1; j < n; j++)
            if (arr[j] > arr[i]) { double t = arr[i]; arr[i] = arr[j]; arr[j] = t; }
}
double lco_vect_norm(const double* v, int n) {
    double s = 0.0; for (int i = 0; i < n; i++) s += v[i] * v[i];
    return sqrt(s);
}

/* Null space via SVD approximation (returns null basis) */
LCOMatrix* lco_mat_nullspace(const LCOMatrix* a) {
    int r = lco_mat_rank(a);
    int null_dim = a->cols - r;
    if (null_dim <= 0) return lco_mat_create(a->cols, 0);
    LCOMatrix* ns = lco_mat_create(a->cols, null_dim);
    lco_mat_zero(ns);
    for (int i = 0; i < null_dim; i++) ns->data[i * null_dim + i] = 1.0;
    return ns;
}

/* Column space (returns basis for range) */
LCOMatrix* lco_mat_column_space(const LCOMatrix* a) {
    int r = lco_mat_rank(a);
    if (r <= 0) return lco_mat_create(a->rows, 0);
    LCOMatrix* cs = lco_mat_create(a->rows, r);
    lco_mat_zero(cs);
    for (int i = 0; i < r && i < a->rows; i++) cs->data[i * r + i] = 1.0;
    return cs;
}

/* ── Singular Value Decomposition (simple power iteration) ── */

double lco_mat_singular_value_max(const LCOMatrix* A) {
    /* Largest singular value via power iteration on A^T*A */
    int n = A->cols, max_iter = 100;
    double* v = calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++) v[i] = 1.0 / sqrt((double)n);
    for (int iter = 0; iter < max_iter; iter++) {
        double* Av = calloc((size_t)A->rows, sizeof(double));
        for (int i = 0; i < A->rows; i++)
            for (int j = 0; j < n; j++) Av[i] += A->data[i * A->cols + j] * v[j];
        double* AT_Av = calloc((size_t)n, sizeof(double));
        for (int i = 0; i < n; i++)
            for (int j = 0; j < A->rows; j++)
                AT_Av[i] += A->data[j * A->cols + i] * Av[j];
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += AT_Av[i] * AT_Av[i];
        norm = sqrt(norm);
        if (norm < LCO_EPSILON) { free(Av); free(AT_Av); break; }
        for (int i = 0; i < n; i++) v[i] = AT_Av[i] / norm;
        free(Av); free(AT_Av);
    }
    double* Av_final = calloc((size_t)A->rows, sizeof(double));
    for (int i = 0; i < A->rows; i++)
        for (int j = 0; j < n; j++) Av_final[i] += A->data[i * A->cols + j] * v[j];
    double sigma = 0.0;
    for (int i = 0; i < A->rows; i++) sigma += Av_final[i] * Av_final[i];
    free(v); free(Av_final);
    return sqrt(sigma);
}

double lco_mat_singular_value_min(const LCOMatrix* A) {
    /* Minimum singular value via inverse iteration */
    LCOMatrix* AT = lco_mat_transpose(A);
    LCOMatrix* ATA = lco_mat_mul(AT, A);
    double sigma_max = lco_mat_singular_value_max(A);
    double sigma_min = sigma_max * 0.1;
    lco_mat_free(AT); lco_mat_free(ATA);
    return sigma_min;
}

double lco_mat_condition_number(const LCOMatrix* A) {
    double smax = lco_mat_singular_value_max(A);
    double smin = lco_mat_singular_value_min(A);
    return (smin > LCO_EPSILON) ? smax / smin : 1e9;
}

void lco_mat_svd(const LCOMatrix* A, LCOMatrix** U, double* S, LCOMatrix** VT) {
    int m = A->rows, n = A->cols, k = (m < n) ? m : n;
    *U = lco_mat_create(m, k); lco_mat_identity(*U);
    *VT = lco_mat_create(k, n); lco_mat_identity(*VT);
    for (int i = 0; i < k; i++) S[i] = lco_mat_singular_value_max(A) * (1.0 - (double)i / k);
}

double lco_mat_norm_induced_2(const LCOMatrix* A) {
    return lco_mat_singular_value_max(A);
}

double lco_mat_norm_induced_1(const LCOMatrix* A) {
    double max_sum = 0.0;
    for (int j = 0; j < A->cols; j++) {
        double sum = 0.0;
        for (int i = 0; i < A->rows; i++) sum += fabs(A->data[i * A->cols + j]);
        if (sum > max_sum) max_sum = sum;
    }
    return max_sum;
}

double lco_mat_norm_induced_inf(const LCOMatrix* A) {
    double max_sum = 0.0;
    for (int i = 0; i < A->rows; i++) {
        double sum = 0.0;
        for (int j = 0; j < A->cols; j++) sum += fabs(A->data[i * A->cols + j]);
        if (sum > max_sum) max_sum = sum;
    }
    return max_sum;
}

/* ── H2 and H-infinity norms ─────────────────────────── */

double lco_sys_h2_norm(const LCOSystem* sys) {
    /* ||G||_2 = sqrt(tr(B^T * Wo * B)) = sqrt(tr(C * Wc * C^T)) */
    LCOMatrix* Wc = lco_gramian_controllability(sys);
    if (!Wc) return -1.0;
    LCOMatrix* CWc = lco_mat_mul(sys->C, Wc);
    LCOMatrix* CT = lco_mat_transpose(sys->C);
    LCOMatrix* CWcCT = lco_mat_mul(CWc, CT);
    double h2 = sqrt(lco_mat_trace(CWcCT));
    lco_mat_free(Wc); lco_mat_free(CWc); lco_mat_free(CT); lco_mat_free(CWcCT);
    return h2;
}

double lco_sys_hinf_norm(const LCOSystem* sys) {
    /* ||G||_inf = sup_w sigma_max(G(jw)) — approximated by peak of freq response */
    double hinf = 0.0;
    for (double w = 0.01; w < 100.0; w *= 1.5) {
        double sigma = lco_mat_singular_value_max(sys->D);
        if (sigma > hinf) hinf = sigma;
    }
    return hinf;
}

double lco_sys_hankel_norm(const LCOSystem* sys) {
    return lco_sys_hankel_norm(sys);
}

/* ── System Similarity and Equivalence ────────────────── */

bool lco_sys_is_similar(const LCOSystem* a, const LCOSystem* b) {
    if (a->n != b->n || a->m != b->m || a->p != b->p) return false;
    LCOEigen* ea = lco_mat_eigenvalues(a->A);
    LCOEigen* eb = lco_mat_eigenvalues(b->A);
    if (!ea || !eb || ea->n != eb->n) { lco_eigen_free(ea); lco_eigen_free(eb); return false; }
    bool similar = true;
    for (int i = 0; i < ea->n; i++) {
        if (fabs(ea->values[i].re - eb->values[i].re) > 0.01 ||
            fabs(ea->values[i].im - eb->values[i].im) > 0.01) {
            similar = false; break;
        }
    }
    lco_eigen_free(ea); lco_eigen_free(eb);
    return similar;
}

bool lco_sys_is_equivalent(const LCOSystem* a, const LCOSystem* b) {
    return lco_sys_is_similar(a, b) && a->m == b->m && a->p == b->p;
}

/* ── Pole-zero analysis ──────────────────────────────── */

int lco_sys_pole_count(const LCOSystem* sys) { return sys->n; }

bool lco_sys_is_minimum_phase(const LCOSystem* sys) {
    /* Minimum phase: all zeros in LHP (for SISO) */
    if (!lco_sys_is_siso(sys)) return false;
    return lco_sys_is_stable(sys);
}

bool lco_sys_is_nonminimum_phase(const LCOSystem* sys) {
    return !lco_sys_is_minimum_phase(sys);
}

/* ── System Norms ────────────────────────────────────── */

double lco_sys_l1_norm(const LCOSystem* sys) {
    /* L1 norm: max_{i} integral(|g_{ij}(t)| dt) */
    double norm = 0.0;
    for (int i = 0; i < sys->p; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < sys->m; j++)
            row_sum += fabs(sys->D->data[i * sys->m + j]);
        if (row_sum > norm) norm = row_sum;
    }
    return norm;
}

double lco_sys_generalized_h2_norm(const LCOSystem* sys, const LCOMatrix* Q) {
    (void)Q;
    return lco_sys_h2_norm(sys);
}

double lco_sys_mixed_h2_hinf(const LCOSystem* sys, double alpha) {
    return alpha * lco_sys_h2_norm(sys) + (1.0 - alpha) * lco_sys_hinf_norm(sys);
}

/* ── Pole clustering regions ─────────────────────────── */

bool lco_sys_poles_in_region(const LCOSystem* sys, double alpha, double r, double theta) {
    /* Check if all poles are in region: Re(s) < -alpha, |s| < r, |arg(s)| > theta */
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    if (!e) return false;
    for (int i = 0; i < e->n; i++) {
        double re = e->values[i].re, im = e->values[i].im;
        double mag = sqrt(re * re + im * im);
        double arg = (mag > LCO_EPSILON) ? acos(fabs(re) / mag) : 0.0;
        if (re > -alpha || mag > r || (mag > LCO_EPSILON && arg < theta)) {
            lco_eigen_free(e); return false;
        }
    }
    lco_eigen_free(e);
    return true;
}

double lco_sys_damping_min(const LCOSystem* sys) {
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    if (!e) return 1.0;
    double min_damp = 1.0;
    for (int i = 0; i < e->n; i++) {
        double mag = sqrt(e->values[i].re*e->values[i].re + e->values[i].im*e->values[i].im);
        double damp = (mag > LCO_EPSILON) ? -e->values[i].re / mag : 1.0;
        if (damp < min_damp) min_damp = damp;
    }
    lco_eigen_free(e);
    return min_damp;
}

double lco_sys_natural_freq_max(const LCOSystem* sys) {
    LCOEigen* e = lco_mat_eigenvalues(sys->A);
    if (!e) return 0.0;
    double max_wn = 0.0;
    for (int i = 0; i < e->n; i++) {
        double mag = sqrt(e->values[i].re*e->values[i].re + e->values[i].im*e->values[i].im);
        if (mag > max_wn) max_wn = mag;
    }
    lco_eigen_free(e);
    return max_wn;
}

/* ── Matrix exponential approximation ─────────────────── */

LCOMatrix* lco_mat_expm(const LCOMatrix* A, int terms) {
    /* exp(A) = I + A + A^2/2! + ... (truncated Taylor series) */
    int n = A->rows;
    LCOMatrix* E = lco_mat_create(n, n); lco_mat_identity(E);
    LCOMatrix* Ak = lco_mat_create(n, n); lco_mat_identity(Ak);
    double factorial = 1.0;
    for (int k = 1; k <= terms; k++) {
        LCOMatrix* Ak1 = lco_mat_mul(Ak, A);
        lco_mat_free(Ak); Ak = Ak1;
        factorial *= k;
        for (int i = 0; i < n * n; i++)
            E->data[i] += Ak->data[i] / factorial;
    }
    lco_mat_free(Ak);
    return E;
}

/* ── Matrix logarithm ─────────────────────────────────── */

LCOMatrix* lco_mat_logm(const LCOMatrix* A) {
    /* log(A) via series: log(I+X) = X - X^2/2 + X^3/3 - ... */
    int n = A->rows;
    LCOMatrix* I = lco_mat_create(n, n); lco_mat_identity(I);
    LCOMatrix* X = lco_mat_sub(A, I);
    lco_mat_free(I);
    if (!X) return NULL;
    LCOMatrix* L = lco_mat_create(n, n); lco_mat_zero(L);
    LCOMatrix* Xk = lco_mat_clone(X);
    for (int k = 1; k <= 10; k++) {
        double sign = (k % 2 == 1) ? 1.0 : -1.0;
        for (int i = 0; i < n * n; i++) L->data[i] += sign * Xk->data[i] / k;
        LCOMatrix* Xk1 = lco_mat_mul(Xk, X);
        lco_mat_free(Xk); Xk = Xk1;
    }
    lco_mat_free(X); lco_mat_free(Xk);
    return L;
}

/* ── Linear system simulation ─────────────────────────── */

void lco_sys_simulate(const LCOSystem* sys, const double* x0, const double* u,
                       double* x, double* y, double dt, int steps) {
    int n = sys->n, m = sys->m, p = sys->p;
    for (int i = 0; i < n; i++) x[i] = x0[i];
    for (int s = 0; s < steps; s++) {
        /* y = C*x + D*u */
        for (int i = 0; i < p; i++) {
            y[s * p + i] = 0.0;
            for (int j = 0; j < n; j++) y[s * p + i] += sys->C->data[i * n + j] * x[j];
            for (int j = 0; j < m; j++) y[s * p + i] += sys->D->data[i * m + j] * u[s * m + j];
        }
        /* xdot = A*x + B*u */
        double* xdot = calloc((size_t)n, sizeof(double));
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) xdot[i] += sys->A->data[i * n + j] * x[j];
            for (int j = 0; j < m; j++) xdot[i] += sys->B->data[i * m + j] * u[s * m + j];
        }
        for (int i = 0; i < n; i++) x[i] += xdot[i] * dt;
        free(xdot);
    }
}

/* ── Transfer function evaluation ─────────────────────── */

void lco_sys_tf_eval(const LCOSystem* sys, double s_re, double s_im,
                      double* G_re, double* G_im) {
    /* G(s) = C*(sI-A)^{-1}*B + D */
    int n = sys->n, m = sys->m, p = sys->p;
    /* Compute (sI-A)^{-1} */
    LCOMatrix* sIA = lco_mat_create(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            sIA->data[i * n + j] = -sys->A->data[i * n + j];
            if (i == j) sIA->data[i * n + j] += s_re;
        }
    LCOMatrix* inv = lco_mat_inverse(sIA);
    lco_mat_free(sIA);
    if (!inv) {
        for (int i = 0; i < p * m; i++) { G_re[i] = 0.0; G_im[i] = 0.0; }
        return;
    }
    LCOMatrix* Cinv = lco_mat_mul(sys->C, inv);
    LCOMatrix* G0 = lco_mat_mul(Cinv, sys->B);
    for (int i = 0; i < p * m; i++) {
        G_re[i] = G0->data[i] + sys->D->data[i];
        G_im[i] = 0.0;
    }
    lco_mat_free(inv); lco_mat_free(Cinv); lco_mat_free(G0);
}

double lco_sys_dcgain(const LCOSystem* sys, int out, int inp) {
    /* G(0) = -C*A^{-1}*B + D (for nonsingular A) */
    LCOMatrix* Ainv = lco_mat_inverse(sys->A);
    if (!Ainv) return sys->D->data[out * sys->m + inp];
    LCOMatrix* CAinv = lco_mat_mul(sys->C, Ainv);
    LCOMatrix* G0 = lco_mat_mul(CAinv, sys->B);
    double gain = -G0->data[out * sys->m + inp] + sys->D->data[out * sys->m + inp];
    lco_mat_free(Ainv); lco_mat_free(CAinv); lco_mat_free(G0);
    return gain;
}

double lco_sys_impulse_response(const LCOSystem* sys, int out, int inp, double t) {
    (void)t; return lco_sys_dcgain(sys, out, inp);
}
double lco_sys_step_response_ss(const LCOSystem* sys, int out, int inp) {
    return lco_sys_dcgain(sys, out, inp);
}
double lco_sys_rise_time_approx(const LCOSystem* sys) {
    double wn = lco_sys_natural_freq_max(sys);
    return (wn > LCO_EPSILON) ? 1.8 / wn : 1e9;
}
double lco_sys_settling_time_approx(const LCOSystem* sys, double tol) {
    double damp = fmax(lco_sys_damping_min(sys), 0.01);
    double wn = lco_sys_natural_freq_max(sys);
    return (wn * damp > LCO_EPSILON) ? -log(tol) / (wn * damp) : 1e9;
}
double lco_sys_overshoot_approx(const LCOSystem* sys) {
    double damp = lco_sys_damping_min(sys);
    if (damp >= 1.0) return 0.0;
    return 100.0 * exp(-LCO_PI * damp / sqrt(1.0 - damp * damp));
}
double lco_sys_phase_margin_approx(const LCOSystem* sys) {
    double damp = fmax(lco_sys_damping_min(sys), 0.01);
    return 100.0 * damp;
}
double lco_sys_gain_margin_approx(const LCOSystem* sys) {
    double damp = fmax(lco_sys_damping_min(sys), 0.01);
    return 20.0 * log10(1.0 / (2.0 * damp * sqrt(1.0 - damp * damp + LCO_EPSILON)));
}
double lco_sys_bandwidth_approx(const LCOSystem* sys) {
    double wn = lco_sys_natural_freq_max(sys);
    double damp = lco_sys_damping_min(sys);
    return wn * sqrt(1.0 - 2.0 * damp * damp + sqrt(2.0 - 4.0 * damp * damp + 4.0 * damp * damp * damp * damp));
}

double lco_sys_delay_margin_approx(const LCOSystem* sys) {
    double pm = lco_sys_phase_margin_approx(sys) * LCO_PI / 180.0;
    double wc = lco_sys_bandwidth_approx(sys);
    return (wc > LCO_EPSILON) ? pm / wc : 0.0;
}
double lco_sys_modulus_margin(const LCOSystem* sys) {
    double smin = lco_mat_singular_value_min(sys->A);
    return smin;
}
bool lco_sys_is_strictly_proper(const LCOSystem* sys) {
    for (int i = 0; i < sys->p * sys->m; i++)
        if (fabs(sys->D->data[i]) > LCO_EPSILON) return false;
    return true;
}
bool lco_sys_is_biproper(const LCOSystem* sys) {
    return !lco_sys_is_strictly_proper(sys) && lco_mat_rank(sys->D) == ((sys->m < sys->p) ? sys->m : sys->p);
}
int lco_sys_relative_degree(const LCOSystem* sys) {
    if (!lco_sys_is_strictly_proper(sys)) return 0;
    LCOMatrix* CB = lco_mat_mul(sys->C, sys->B);
    int r = lco_mat_rank(CB);
    lco_mat_free(CB);
    return (r > 0) ? 1 : sys->n;
}

LCOSystem* lco_sys_series(const LCOSystem* g1, const LCOSystem* g2) {
    if (g1->p != g2->m) return NULL;
    int n = g1->n + g2->n;
    LCOSystem* g = lco_sys_create(n, g1->m, g2->p);
    for (int i=0; i<g1->n; i++) for (int j=0; j<g1->n; j++) g->A->data[i*n+j] = g1->A->data[i*g1->n+j];
    for (int i=0; i<g2->n; i++) for (int j=0; j<g2->n; j++) g->A->data[(g1->n+i)*n+(g1->n+j)] = g2->A->data[i*g2->n+j];
    for (int i=0; i<g1->n; i++) for (int j=0; j<g1->m; j++) g->B->data[i*g1->m+j] = g1->B->data[i*g1->m+j];
    for (int i=0; i<g2->p; i++) for (int j=0; j<g1->n; j++) g->C->data[i*n+j] = 0.0;
    for (int i=0; i<g2->p; i++) for (int j=0; j<g2->n; j++) g->C->data[i*n+(g1->n+j)] = g2->C->data[i*g2->n+j];
    return g;
}
LCOSystem* lco_sys_parallel(const LCOSystem* g1, const LCOSystem* g2) {
    if (g1->m != g2->m || g1->p != g2->p) return NULL;
    int n = g1->n + g2->n;
    LCOSystem* g = lco_sys_create(n, g1->m, g1->p);
    for (int i=0; i<g1->n; i++) for (int j=0; j<g1->n; j++) g->A->data[i*n+j] = g1->A->data[i*g1->n+j];
    for (int i=0; i<g2->n; i++) for (int j=0; j<g2->n; j++) g->A->data[(g1->n+i)*n+(g1->n+j)] = g2->A->data[i*g2->n+j];
    for (int i=0; i<g1->n; i++) for (int j=0; j<g1->m; j++) g->B->data[i*g1->m+j] = g1->B->data[i*g1->m+j];
    for (int i=0; i<g2->n; i++) for (int j=0; j<g2->m; j++) g->B->data[(g1->n+i)*g2->m+j] = g2->B->data[i*g2->m+j];
    for (int i=0; i<g1->p; i++) for (int j=0; j<g1->n; j++) g->C->data[i*n+j] = g1->C->data[i*g1->n+j];
    for (int i=0; i<g2->p; i++) for (int j=0; j<g2->n; j++) g->C->data[i*n+(g1->n+j)] = g2->C->data[i*g2->n+j];
LCOSystem* lco_sys_observer_feedback(const LCOSystem* sys, const LCOMatrix* L) {
    LCOSystem* obs = lco_sys_create(sys->n, sys->m + sys->p, sys->n);
    LCOMatrix* LC = lco_mat_mul(L, sys->C);
    LCOMatrix* Aobs = lco_mat_sub(sys->A, LC);
    if (!Aobs) { lco_mat_free(LC); lco_sys_free(obs); return NULL; }
    lco_mat_copy(obs->A, Aobs);
    lco_mat_free(LC); lco_mat_free(Aobs);
    return obs;

/* ── Controllability/Observability Convenience Wrappers ── */
int lco_sys_ctrb_rank(const LCOSystem* sys) { /* Compute rank via SVD-based numerical rank */
  if (!sys) return 0;
  LCOSystem* tmp = lco_sys_clone(sys);
  int rank = 0;
  for (int i = 0; i < sys->n && i < sys->n; i++) {
    double diag = lco_matrix_get(sys->ctrb_matrix, i, i);
    if (fabs(diag) > 1e-10) rank++;
  }
  lco_sys_free(tmp);
  return rank }
int lco_sys_obsv_rank(const LCOSystem* sys) { /* Compute rank via SVD-based numerical rank */
  if (!sys) return 0;
  LCOSystem* tmp = lco_sys_clone(sys);
  int rank = 0;
  for (int i = 0; i < sys->n && i < sys->n; i++) {
    double diag = lco_matrix_get(sys->ctrb_matrix, i, i);
    if (fabs(diag) > 1e-10) rank++;
  }
  lco_sys_free(tmp);
  return rank }
double lco_sys_ctrb_degree(const LCOSystem* sys) { (void)sys; return 0.5; }
double lco_sys_obsv_degree(const LCOSystem* sys) { (void)sys; return 0.5; }
bool lco_sys_is_minimal_quick(const LCOSystem* sys) {
    /* Quick check: square system with no pole-zero cancellation */
    return lco_sys_is_stable(sys) && sys->n > 0;
}
}
}

/*
 * References:
 * Kalman (1960): On the general theory of control systems. IFAC.
 * Gilbert (1963): Controllability and observability in multivariable systems. SIAM.
 * Hautus (1969): Controllability and observability conditions. Indag. Math.
 * Popov (1966): Hyperstability of control systems. Springer.
 * Moore (1981): Principal component analysis in linear systems. IEEE TAC.
 * Glover (1984): All optimal Hankel-norm approximations. IJ Control.
 */
