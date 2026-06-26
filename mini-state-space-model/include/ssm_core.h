#ifndef SSM_CORE_H
#define SSM_CORE_H

#include <stdbool.h>
#include <stddef.h>

/* ==============================================================
 * ssm_core.h - State-Space Model Core Types
 *
 * Linear Time-Invariant (LTI) State-Space Model:
 *   dx/dt = A*x + B*u    (state equation)
 *   y     = C*x + D*u    (output equation)
 *
 * where:
 *   x ? R^n  : state vector (n = order)
 *   u ? R^m  : input vector (m = inputs)
 *   y ? R^p  : output vector (p = outputs)
 *   A ? R^{n?n}  : system matrix
 *   B ? R^{n?m}  : input matrix
 *   C ? R^{p?n}  : output matrix
 *   D ? R^{p?m}  : feedthrough matrix
 *
 * References:
 *   Kalman (1960) A New Approach to Linear Filtering
 *   Ogata (2010) Modern Control Engineering
 *   Chen (1999) Linear System Theory and Design
 *   Kailath (1980) Linear Systems
 * ============================================================== */

/* --- System Type --- */
typedef enum {
    SSM_CONTINUOUS = 0,    /* dx/dt = Ax + Bu */
    SSM_DISCRETE = 1,      /* x[k+1] = Ax[k] + Bu[k] */
    SSM_SAMPLED_DATA = 2   /* Continuous with discrete-time controller */
} SSM_SystemType;

/* --- Matrix Representation (row-major, flat array) --- */
typedef struct {
    double* data;
    int rows;
    int cols;
} SSM_Matrix;

/* --- Vector --- */
typedef struct {
    double* data;
    int size;
} SSM_Vector;

/* --- State-Space Model --- */
typedef struct {
    char* name;
    SSM_SystemType type;
    int n_states;        /* n = order of the system */
    int n_inputs;         /* m */
    int n_outputs;        /* p */
    SSM_Matrix* A;        /* n x n system matrix */
    SSM_Matrix* B;        /* n x m input matrix */
    SSM_Matrix* C;        /* p x n output matrix */
    SSM_Matrix* D;        /* p x m feedthrough matrix */
    double* x;            /* Current state (size n) */
    double* x0;           /* Initial state */
    double t;             /* Current time (continuous) or step (discrete) */
    double dt;            /* Sample time (discrete only) */
    bool is_SISO;         /* Single-input single-output convenience flag */
} SSM_Model;

/* --- Time Response Data --- */
typedef struct {
    double* t;            /* Time vector */
    double* y;            /* Output(s): p * n_points in row-major */
    double* x;            /* States: n * n_points in row-major */
    int n_points;
    int n_outputs;
    int n_states;
} SSM_Response;

/* ==============================================================
 * Matrix/Vector API
 * ============================================================== */

SSM_Matrix* ssm_matrix_create(int rows, int cols);
void ssm_matrix_free(SSM_Matrix* m);
SSM_Matrix* ssm_matrix_copy(const SSM_Matrix* m);
void ssm_matrix_set(SSM_Matrix* m, int row, int col, double val);
double ssm_matrix_get(const SSM_Matrix* m, int row, int col);
void ssm_matrix_fill(SSM_Matrix* m, double val);
SSM_Matrix* ssm_matrix_eye(int n);
SSM_Matrix* ssm_matrix_zeros(int rows, int cols);
SSM_Matrix* ssm_matrix_add(const SSM_Matrix* a, const SSM_Matrix* b);
SSM_Matrix* ssm_matrix_sub(const SSM_Matrix* a, const SSM_Matrix* b);
SSM_Matrix* ssm_matrix_mul(const SSM_Matrix* a, const SSM_Matrix* b);
SSM_Matrix* ssm_matrix_scale(const SSM_Matrix* m, double scalar);
SSM_Matrix* ssm_matrix_transpose(const SSM_Matrix* m);
double ssm_matrix_det_2x2(const SSM_Matrix* m);
double ssm_matrix_det_3x3(const SSM_Matrix* m);
double ssm_matrix_trace(const SSM_Matrix* m);
double ssm_matrix_norm_frobenius(const SSM_Matrix* m);
void ssm_matrix_print(const SSM_Matrix* m, const char* name);

SSM_Vector* ssm_vector_create(int size);
void ssm_vector_free(SSM_Vector* v);
void ssm_vector_set(SSM_Vector* v, int idx, double val);
double ssm_vector_get(const SSM_Vector* v, int idx);
double ssm_vector_norm(const SSM_Vector* v);
double ssm_vector_dot(const SSM_Vector* a, const SSM_Vector* b);
void ssm_vector_print(const SSM_Vector* v, const char* name);

/* ==============================================================
 * State-Space Model API
 * ============================================================== */

SSM_Model* ssm_create(const char* name, SSM_SystemType type,
                       int n_states, int n_inputs, int n_outputs);
void ssm_free(SSM_Model* sys);
void ssm_print(const SSM_Model* sys);
void ssm_set_initial_state(SSM_Model* sys, const double* x0);
void ssm_reset(SSM_Model* sys);
int ssm_order(const SSM_Model* sys);
bool ssm_is_SISO(const SSM_Model* sys);
bool ssm_is_MIMO(const SSM_Model* sys);
bool ssm_is_square(const SSM_Model* sys);
bool ssm_is_strictly_proper(const SSM_Model* sys);

/* --- Accessors --- */
void ssm_set_A(SSM_Model* sys, int row, int col, double val);
void ssm_set_B(SSM_Model* sys, int row, int col, double val);
void ssm_set_C(SSM_Model* sys, int row, int col, double val);
void ssm_set_D(SSM_Model* sys, int row, int col, double val);
double ssm_get_A(const SSM_Model* sys, int row, int col);
double ssm_get_B(const SSM_Model* sys, int row, int col);
double ssm_get_C(const SSM_Model* sys, int row, int col);
double ssm_get_D(const SSM_Model* sys, int row, int col);

/* --- Common Model Constructors --- */
SSM_Model* ssm_integrator(const char* name);
SSM_Model* ssm_first_order(const char* name, double tau, double gain);
SSM_Model* ssm_second_order(const char* name, double wn, double zeta,
                             double gain);
SSM_Model* ssm_double_integrator(const char* name);
SSM_Model* ssm_dc_motor(const char* name, double R, double L,
                         double J, double B, double Kt, double Ke);

/* --- State update (one step) --- */
void ssm_step_ct(SSM_Model* sys, const double* u, double dt);
void ssm_step_dt(SSM_Model* sys, const double* u);
void ssm_output(const SSM_Model* sys, const double* u, double* y);

#endif
