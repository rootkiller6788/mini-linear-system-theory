#ifndef LMI_CORE_H
#define LMI_CORE_H
#include <stdbool.h>
#include <stddef.h>

/* ===================================================================
 * Linear Matrix Inequality (LMI) Core Types
 *
 * An LMI has the form: F(x) = F0 + sum_{i=1}^{m} x_i * F_i > 0
 * where F_i are symmetric matrices and > 0 means positive definite.
 *
 * Applications: Lyapunov stability, H-infinity control, robust
 * analysis, semidefinite programming (SDP).
 *
 * References:
 *   Boyd, El Ghaoui, Feron, Balakrishnan (1994) - LMIs in Control
 *   Gahinet, Apkarian (1994) - LMI Control Toolbox
 *   Scherer, Weiland (2000) - LMI in Control (DISC course)
 * =================================================================== */

/* --- Matrix representation --- */
typedef struct {
    double* data;      /* column-major storage: data[i + j*n] */
    int     rows, cols;
    bool    is_symmetric;
} Matrix;

/* --- LMI term: a symmetric matrix F_i --- */
typedef struct {
    int     id;
    Matrix* Fi;        /* symmetric matrix coefficient */
    bool    is_constant; /* F0 is the constant term */
} LMITerm;

/* --- LMI: F(x) = F0 + sum x_i*F_i > 0 --- */
typedef struct {
    char*    name;
    LMITerm* terms;     /* F0, F1, ..., Fm */
    int      m;          /* number of decision variables */
    int      n;          /* matrix dimension (n x n) */
    double*  x;          /* current decision variable values */
    double*  x_opt;      /* optimal solution (if found) */
    double   objective;  /* objective value */
    bool     feasible;
} LinearMatrixInequality;

/* --- Lyapunov LMI: A'P + PA < 0, P > 0 --- */
typedef struct {
    Matrix* A;      /* system matrix */
    int     n;
    Matrix* P;      /* Lyapunov matrix (solution) */
    bool    stable; /* A is Hurwitz iff LMI feasible */
    double  alpha;  /* decay rate margin */
} LyapunovLMI;

/* --- LMI feasibility result --- */
typedef struct {
    bool    is_feasible;
    double* solution;    /* decision variables */
    int     n_vars;
    double  min_eigenvalue;  /* lambda_min(F(x)) */
    double  gap;              /* optimality gap */
    int     iterations;
} LMIFeasibility;

/* ===== Matrix Operations ===== */
Matrix*  lmi_mat_create(int rows, int cols);
void     lmi_mat_free(Matrix* M);
void     lmi_mat_set(Matrix* M, int i, int j, double v);
double   lmi_mat_get(Matrix* M, int i, int j);
Matrix*  lmi_mat_copy(Matrix* M);
void     lmi_mat_print(Matrix* M);
void     lmi_mat_print_sparse(Matrix* M, double tol);

/* ===== Linear Algebra ===== */
double   lmi_mat_trace(Matrix* M);
double   lmi_mat_det(Matrix* M);
double   lmi_mat_det_2x2(Matrix* M);
double   lmi_mat_det_3x3(Matrix* M);
void     lmi_mat_add(Matrix* C, Matrix* A, Matrix* B);
void     lmi_mat_sub(Matrix* C, Matrix* A, Matrix* B);
void     lmi_mat_scale(Matrix* C, Matrix* A, double s);
void     lmi_mat_mul(Matrix* C, Matrix* A, Matrix* B);
void     lmi_mat_transpose(Matrix* At, Matrix* A);
bool     lmi_mat_is_symmetric(Matrix* A, double tol);
bool     lmi_mat_is_positive_definite(Matrix* A);
double   lmi_mat_min_eigenvalue(Matrix* A);
double   lmi_mat_max_eigenvalue(Matrix* A);
int      lmi_mat_cholesky(Matrix* A, Matrix* L);
void     lmi_mat_identity(Matrix* I);
Matrix*  lmi_mat_identity_create(int n);
void     lmi_mat_zeros(Matrix* M);
void     lmi_mat_copy_from(Matrix* dst, Matrix* src);

/* ===== LMI Operations ===== */
LinearMatrixInequality* lmi_create(const char* name, int n, int m);
void     lmi_free(LinearMatrixInequality* lmi);
void     lmi_set_F0(LinearMatrixInequality* lmi, Matrix* F0);
void     lmi_set_Fi(LinearMatrixInequality* lmi, int i, Matrix* Fi);
void     lmi_set_x(LinearMatrixInequality* lmi, double* x);
Matrix*  lmi_evaluate(LinearMatrixInequality* lmi);
double   lmi_evaluate_entry(LinearMatrixInequality* lmi, int r, int c);
void     lmi_print(LinearMatrixInequality* lmi);

#endif

int     lmi_mat_ldl(Matrix* A, Matrix* L, Matrix* D);
int     lmi_mat_invert_spd(Matrix* A, Matrix* Ainv);
double  lmi_mat_cond(Matrix* A);
int     lmi_mat_solve(Matrix* A, double* b, double* x);
Matrix* lmi_mat_kron(Matrix* A, Matrix* B);
void    lmi_mat_vec(Matrix* A, double* v);
Matrix* lmi_sylvester_solve(Matrix* A, Matrix* B, Matrix* C);

void lmi_mat_qr(Matrix* A, Matrix* Q, Matrix* R);
int lmi_mat_eigen_qr(Matrix* A, double* eigenvalues, int max_iter);
double lmi_mat_rayleigh_quotient(Matrix* A, double* v, int max_iter);
void lmi_mat_gershgorin(Matrix* A, double* lb, double* ub);
Matrix* lmi_mat_expm_pade(Matrix* A, int p, int q);

int lmi_mat_lu(Matrix* A, Matrix* L, Matrix* U, int* pivot);
void lmi_mat_lu_solve(Matrix* L, Matrix* U, int* pivot, double* b, double* x);
Matrix* lmi_mat_sign(Matrix* A, int max_iter);
Matrix* lmi_mat_sqrtm(Matrix* A, int max_iter);
double lmi_mat_gershgorin_min(Matrix* A);
double lmi_mat_gershgorin_max(Matrix* A);
double lmi_mat_frobenius_norm(Matrix* M);
double lmi_mat_frobenius_dist(Matrix* A, Matrix* B);
Matrix* lmi_mat_mean(Matrix** mats, int n_mats);
void lmi_mat_row_means(Matrix* A, double* means);
void lmi_mat_col_means(Matrix* A, double* means);
