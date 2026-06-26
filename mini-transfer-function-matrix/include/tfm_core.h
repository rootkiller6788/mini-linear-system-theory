#ifndef TFM_CORE_H
#define TFM_CORE_H

#include <stdbool.h>
#include <stddef.h>

/* ============================================================================
 * Transfer Function Matrix ? Core Types
 *
 * Transfer functions represent the input-output relationship of linear
 * time-invariant (LTI) systems in the Laplace domain:
 *   G(s) = Y(s) / U(s) = C(sI - A)^{-1}B + D
 *
 * For MIMO systems, G(s) is a p*m matrix of rational transfer functions.
 *
 * Based on:
 *   Kailath ? "Linear Systems" (1980)
 *   Rosenbrock ? "State-Space and Multivariable Theory" (1970)
 *   Maciejowski ? "Multivariable Feedback Design" (1989)
 *   Skogestad & Postlethwaite ? "Multivariable Feedback Control" (2005)
 * ============================================================================ */

/* --- Constants --- */
#define TFM_EPSILON 1e-12
#define TFM_MAX_DIM  64
#define TFM_MAX_POLY 32  /* Max polynomial degree */

/* --- Complex Number --- */
typedef struct {
    double re;
    double im;
} TFMComplex;

/* --- Polynomial: p(s) = c0 + c1*s + c2*s^2 + ... + cn*s^n --- */
typedef struct {
    double* coeff;      /* [c0, c1, ..., cn] */
    int     degree;     /* Highest power with non-zero coefficient */
    int     capacity;
} TFMPolynomial;

/* --- Transfer Function: G(s) = num(s) / den(s) --- */
typedef struct {
    TFMPolynomial* num;
    TFMPolynomial* den;
    bool           is_proper;    /* degree(num) <= degree(den) */
    bool           is_strictly_proper; /* degree(num) < degree(den) */
    double         dc_gain;      /* G(0) = num(0)/den(0), if proper */
} TFMTransferFunction;

/* --- Matrix with real entries --- */
typedef struct {
    double* data;
    int     rows;
    int     cols;
    int     capacity;
} TFMMatrix;

/* --- Transfer Function Matrix: G(s) = [g_ij(s)] --- */
typedef struct {
    TFMTransferFunction*** entries;  /* rows x cols matrix of TFs */
    int     rows;                    /* p = number of outputs */
    int     cols;                    /* m = number of inputs */
    bool    is_square;
    bool    is_proper;               /* All entries proper */
    bool    is_stable;               /* All poles in LHP */
} TFMSystem;

/* --- State-Space System: xdot=Ax+Bu, y=Cx+Du --- */
typedef struct {
    TFMMatrix* A;       /* n x n system matrix */
    TFMMatrix* B;       /* n x m input matrix */
    TFMMatrix* C;       /* p x n output matrix */
    TFMMatrix* D;       /* p x m feedthrough matrix */
    int n;              /* State dimension */
    int m;              /* Input dimension */
    int p;              /* Output dimension */
} TFMSStateSpace;

/* --- Pole/Zero --- */
typedef struct {
    TFMComplex value;
    int        multiplicity;
    bool       is_transmission;   /* Transmission zero vs invariant zero */
    double     damping;
    double     natural_frequency;
} TFMPoleZero;

/* --- Pole/Zero Map --- */
typedef struct {
    TFMPoleZero* poles;
    int          n_poles;
    TFMPoleZero* zeros;
    int          n_zeros;
    bool         is_minimum_phase;   /* All zeros in LHP */
    bool         is_stable;          /* All poles in LHP */
    double       stability_margin;
} TFMPoleZeroMap;

/* ===================================================================
 * Polynomial API
 * =================================================================== */

TFMPolynomial* tfm_poly_create(int degree);
TFMPolynomial* tfm_poly_create_from(const double* coeff, int degree);
void           tfm_poly_free(TFMPolynomial* p);
TFMPolynomial* tfm_poly_clone(const TFMPolynomial* p);
void           tfm_poly_set(TFMPolynomial* p, int i, double val);
double         tfm_poly_get(const TFMPolynomial* p, int i);
int            tfm_poly_degree(const TFMPolynomial* p);
double         tfm_poly_eval(const TFMPolynomial* p, double s);
TFMComplex     tfm_poly_eval_complex(const TFMPolynomial* p, TFMComplex s);
void           tfm_poly_trim(TFMPolynomial* p);  /* Remove trailing zeros */
void           tfm_poly_print(const TFMPolynomial* p);

/* Polynomial arithmetic */
TFMPolynomial* tfm_poly_add(const TFMPolynomial* a, const TFMPolynomial* b);
TFMPolynomial* tfm_poly_sub(const TFMPolynomial* a, const TFMPolynomial* b);
TFMPolynomial* tfm_poly_mul(const TFMPolynomial* a, const TFMPolynomial* b);
TFMPolynomial* tfm_poly_scale(const TFMPolynomial* a, double s);
TFMPolynomial* tfm_poly_derivative(const TFMPolynomial* a);
TFMPolynomial* tfm_poly_integral(const TFMPolynomial* a);

/* Polynomial roots via companion matrix eigenvalues */
bool           tfm_poly_roots(const TFMPolynomial* p, TFMComplex* roots, int max_roots);

/* ===================================================================
 * Transfer Function API
 * =================================================================== */

TFMTransferFunction* tfm_tf_create(int num_degree, int den_degree);
TFMTransferFunction* tfm_tf_create_from_poly(const TFMPolynomial* num,
                                               const TFMPolynomial* den);
void                 tfm_tf_free(TFMTransferFunction* tf);
TFMTransferFunction* tfm_tf_clone(const TFMTransferFunction* tf);
double               tfm_tf_eval(const TFMTransferFunction* tf, double s);
TFMComplex           tfm_tf_eval_complex(const TFMTransferFunction* tf, TFMComplex s);
void                 tfm_tf_normalize(TFMTransferFunction* tf);  /* Make monic den */
double               tfm_tf_dc_gain(const TFMTransferFunction* tf);
void                 tfm_tf_print(const TFMTransferFunction* tf);

/* TF arithmetic */
TFMTransferFunction* tfm_tf_add(const TFMTransferFunction* a, const TFMTransferFunction* b);
TFMTransferFunction* tfm_tf_sub(const TFMTransferFunction* a, const TFMTransferFunction* b);
TFMTransferFunction* tfm_tf_mul(const TFMTransferFunction* a, const TFMTransferFunction* b);
TFMTransferFunction* tfm_tf_div(const TFMTransferFunction* a, const TFMTransferFunction* b);
TFMTransferFunction* tfm_tf_scale(const TFMTransferFunction* tf, double s);
TFMTransferFunction* tfm_tf_feedback(const TFMTransferFunction* forward,
                                       const TFMTransferFunction* feedback);

/* Standard forms */
TFMTransferFunction* tfm_tf_create_first_order(double K, double tau, double delay);
TFMTransferFunction* tfm_tf_create_second_order(double K, double wn, double zeta);
TFMTransferFunction* tfm_tf_create_integrator(double K);
TFMTransferFunction* tfm_tf_create_pid(double Kp, double Ki, double Kd);

/* ===================================================================
 * Matrix API
 * =================================================================== */

TFMMatrix* tfm_mat_create(int rows, int cols);
TFMMatrix* tfm_mat_create_from(const double* data, int rows, int cols);
void       tfm_mat_free(TFMMatrix* m);
void       tfm_mat_set(TFMMatrix* m, int i, int j, double val);
double     tfm_mat_get(const TFMMatrix* m, int i, int j);
void       tfm_mat_set_all(TFMMatrix* m, const double* data);
TFMMatrix* tfm_mat_clone(const TFMMatrix* m);
TFMMatrix* tfm_mat_identity(int n);
void       tfm_mat_zero(TFMMatrix* m);
void       tfm_mat_print(const TFMMatrix* m, const char* name);

/* Matrix operations */
TFMMatrix* tfm_mat_add(const TFMMatrix* a, const TFMMatrix* b);
TFMMatrix* tfm_mat_sub(const TFMMatrix* a, const TFMMatrix* b);
TFMMatrix* tfm_mat_mul(const TFMMatrix* a, const TFMMatrix* b);
TFMMatrix* tfm_mat_scale(const TFMMatrix* a, double s);
TFMMatrix* tfm_mat_transpose(const TFMMatrix* a);
TFMMatrix* tfm_mat_inverse(const TFMMatrix* a);
double     tfm_mat_determinant(const TFMMatrix* a);
double     tfm_mat_trace(const TFMMatrix* a);
int        tfm_mat_rank(const TFMMatrix* a);

/* Polynomial matrix: matrix with polynomial entries */
TFMPolynomial* tfm_mat_char_poly(const TFMMatrix* a); /* det(sI - A) */

/* Extended matrix utilities */
double     tfm_mat_norm_frobenius(const TFMMatrix* a);
double     tfm_mat_norm_infinity(const TFMMatrix* a);
bool       tfm_mat_is_symmetric(const TFMMatrix* a);
bool       tfm_mat_is_diagonal(const TFMMatrix* a);
double     tfm_mat_condition_number(const TFMMatrix* a);
double     tfm_mat_max_eigenvalue_estimate(const TFMMatrix* a);
TFMMatrix* tfm_mat_kronecker_product(const TFMMatrix* a, const TFMMatrix* b);
TFMMatrix* tfm_mat_hadamard_product(const TFMMatrix* a, const TFMMatrix* b);
TFMMatrix* tfm_mat_solve_lyapunov(const TFMMatrix* A, const TFMMatrix* Q);
TFMMatrix* tfm_mat_controllability(const TFMMatrix* A, const TFMMatrix* B);
TFMMatrix* tfm_mat_observability(const TFMMatrix* A, const TFMMatrix* C);
bool       tfm_sys_is_controllable(const TFMMatrix* A, const TFMMatrix* B);
bool       tfm_sys_is_observable(const TFMMatrix* A, const TFMMatrix* C);

/* ===================================================================
 * Complex Number API
 * =================================================================== */

TFMComplex tfm_complex(double re, double im);
TFMComplex tfm_cadd(TFMComplex a, TFMComplex b);
TFMComplex tfm_csub(TFMComplex a, TFMComplex b);
TFMComplex tfm_cmul(TFMComplex a, TFMComplex b);
TFMComplex tfm_cdiv(TFMComplex a, TFMComplex b);
double     tfm_cabs(TFMComplex a);
double     tfm_carg(TFMComplex a);
TFMComplex tfm_cexp(TFMComplex a);
TFMComplex tfm_csqrt(TFMComplex a);

/* ===================================================================
 * State-Space API
 * =================================================================== */

TFMSStateSpace* tfm_ss_create(int n, int m, int p);
void            tfm_ss_free(TFMSStateSpace* ss);
void            tfm_ss_print(const TFMSStateSpace* ss);
bool            tfm_ss_is_stable(const TFMSStateSpace* ss);

#endif
