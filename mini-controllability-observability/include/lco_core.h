#ifndef LCO_CORE_H
#define LCO_CORE_H
#include <stdbool.h>
#include <stddef.h>

/* ==============================================================
 * Linear Systems — Controllability & Observability Core
 * Based on: Kalman (1960), Gilbert (1963), Hautus (1969)
 *
 * Linear algebra primitives for state-space analysis:
 *   xdot = A*x + B*u,  y = C*x + D*u
 *
 * Companion source: lco_core.c
 * ============================================================== */

/* Constants */
#define LCO_EPSILON     1e-12
#define LCO_MAX_DIM     64
#define LCO_PI          3.14159265358979323846

/* ── Linear Algebra Types ────────────────────────────── */

/* Dense matrix with row-major storage */
typedef struct {
    double* data;
    int     rows, cols;
    int     capacity;
} LCOMatrix;

/* State-space system: xdot = A*x + B*u, y = C*x + D*u */
typedef struct {
    LCOMatrix* A;  /* n x n system matrix */
    LCOMatrix* B;  /* n x m input matrix */
    LCOMatrix* C;  /* p x n output matrix */
    LCOMatrix* D;  /* p x m feedthrough matrix */
    int n;         /* state dimension */
    int m;         /* input dimension */
    int p;         /* output dimension */
} LCOSystem;

/* Complex number for eigenvalue analysis */
typedef struct {
    double re, im;
} LCOComplex;

/* Eigenvalue decomposition result */
typedef struct {
    LCOComplex* values;
    LCOMatrix*  vectors;   /* Right eigenvectors, columns */
    int         n;
} LCOEigen;

/* ── Matrix API ──────────────────────────────────────── */

LCOMatrix* lco_mat_create(int rows, int cols);
LCOMatrix* lco_mat_create_from(const double* data, int rows, int cols);
LCOMatrix* lco_mat_clone(const LCOMatrix* m);
void       lco_mat_free(LCOMatrix* m);
void       lco_mat_set(LCOMatrix* m, int i, int j, double val);
double     lco_mat_get(const LCOMatrix* m, int i, int j);
void       lco_mat_set_all(LCOMatrix* m, const double* data);
void       lco_mat_identity(LCOMatrix* m);
void       lco_mat_zero(LCOMatrix* m);
void       lco_mat_print(const LCOMatrix* m, const char* name);
void       lco_mat_copy(LCOMatrix* dst, const LCOMatrix* src);

/* Matrix operations (return new matrix, caller frees) */
LCOMatrix* lco_mat_add(const LCOMatrix* a, const LCOMatrix* b);
LCOMatrix* lco_mat_sub(const LCOMatrix* a, const LCOMatrix* b);
LCOMatrix* lco_mat_mul(const LCOMatrix* a, const LCOMatrix* b);
LCOMatrix* lco_mat_scalar_mul(const LCOMatrix* a, double s);
LCOMatrix* lco_mat_transpose(const LCOMatrix* a);
LCOMatrix* lco_mat_inverse(const LCOMatrix* a);   /* Gaussian elimination */
LCOMatrix* lco_mat_power(const LCOMatrix* a, int k); /* A^k */
double     lco_mat_determinant(const LCOMatrix* a);
double     lco_mat_trace(const LCOMatrix* a);
double     lco_mat_norm_frobenius(const LCOMatrix* a);

/* Matrix decomposition */
int        lco_mat_rank(const LCOMatrix* a);     /* Via Gaussian elimination */
LCOMatrix* lco_mat_nullspace(const LCOMatrix* a);
LCOMatrix* lco_mat_column_space(const LCOMatrix* a);
LCOMatrix* lco_mat_horizontal_cat(const LCOMatrix* a, const LCOMatrix* b);
LCOMatrix* lco_mat_vertical_cat(const LCOMatrix* a, const LCOMatrix* b);

/* Eigenvalue computation (QR algorithm for n <= LCO_MAX_DIM) */
LCOEigen* lco_eigen_create(int n);
void      lco_eigen_free(LCOEigen* e);
LCOEigen* lco_mat_eigenvalues(const LCOMatrix* a);
double    lco_mat_spectral_radius(const LCOMatrix* a);
bool      lco_mat_is_hurwitz(const LCOMatrix* a);  /* All Re(λ) < 0 */
bool      lco_mat_is_schur(const LCOMatrix* a);    /* All |λ| < 1 */

/* ── System API ──────────────────────────────────────── */

LCOSystem* lco_sys_create(int n, int m, int p);
void       lco_sys_free(LCOSystem* sys);
LCOSystem* lco_sys_create_siso(int n, const double* A_data, const double* B_data,
                                const double* C_data, double D_val);
LCOSystem* lco_sys_create_mimo(int n, int m, int p,
                                const double* A_data, const double* B_data,
                                const double* C_data, const double* D_data);
void       lco_sys_print(const LCOSystem* sys);
int        lco_sys_order(const LCOSystem* sys);
bool       lco_sys_is_siso(const LCOSystem* sys);
bool       lco_sys_is_stable(const LCOSystem* sys);

/* ── Utility ─────────────────────────────────────────── */

double lco_max(double a, double b);
double lco_min(double a, double b);
bool   lco_is_zero(double x);
bool   lco_is_equal(double a, double b);
void   lco_sort_descending(double* arr, int n);
double lco_vect_norm(const double* v, int n);

/* PBH test result — shared by controllability and observability */
typedef struct {
    double*    pbh_ranks;
    bool*      pbh_satisfied;
    int        n_modes;
    double     min_singular;
} LCOPBHTest;

#endif
bool lco_sys_is_similar(const LCOSystem* a, const LCOSystem* b);
bool lco_sys_is_equivalent(const LCOSystem* a, const LCOSystem* b);
int lco_sys_pole_count(const LCOSystem* sys);
bool lco_sys_is_minimum_phase(const LCOSystem* sys);
bool lco_sys_is_nonminimum_phase(const LCOSystem* sys);
double lco_sys_l1_norm(const LCOSystem* sys);
double lco_sys_h2_norm(const LCOSystem* sys);
double lco_sys_hinf_norm(const LCOSystem* sys);
double lco_sys_hankel_norm(const LCOSystem* sys);
double lco_sys_generalized_h2_norm(const LCOSystem* sys, const LCOMatrix* Q);
double lco_sys_mixed_h2_hinf(const LCOSystem* sys, double alpha);
bool lco_sys_poles_in_region(const LCOSystem* sys, double alpha, double r, double theta);
double lco_sys_damping_min(const LCOSystem* sys);
double lco_sys_natural_freq_max(const LCOSystem* sys);
double lco_mat_singular_value_max(const LCOMatrix* A);
double lco_mat_singular_value_min(const LCOMatrix* A);
double lco_mat_condition_number(const LCOMatrix* A);
void lco_mat_svd(const LCOMatrix* A, LCOMatrix** U, double* S, LCOMatrix** VT);
double lco_mat_norm_induced_2(const LCOMatrix* A);
double lco_mat_norm_induced_1(const LCOMatrix* A);
double lco_mat_norm_induced_inf(const LCOMatrix* A);
LCOMatrix* lco_mat_expm(const LCOMatrix* A, int terms);
LCOMatrix* lco_mat_logm(const LCOMatrix* A);
void lco_sys_simulate(const LCOSystem* sys, const double* x0, const double* u, double* x, double* y, double dt, int steps);
void lco_sys_tf_eval(const LCOSystem* sys, double s_re, double s_im, double* G_re, double* G_im);
double lco_sys_dcgain(const LCOSystem* sys, int out, int inp);
