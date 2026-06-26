#ifndef GST_CORE_H
#define GST_CORE_H
#include <stdbool.h>
#include <stddef.h>

/* Core linear algebra types for state observer design */

typedef struct { double* data; int rows; int cols; } Matrix;
typedef struct { double* data; int n; } Vector;

typedef struct {
    Matrix* A; Matrix* B; Matrix* C; Matrix* D;
    int n_states; int n_inputs; int n_outputs;
    bool is_continuous;
    double dt; /* for discrete-time systems */
} StateSpace;

typedef struct {
    double* eigenvalues_real;
    double* eigenvalues_imag;
    int n;
} EigenResult;

/* Matrix operations */
Matrix* mat_create(int rows, int cols);
Matrix* mat_create_identity(int n);
Matrix* mat_create_zero(int rows, int cols);
Matrix* mat_create_from_data(int rows, int cols, const double* data);
void mat_free(Matrix* m);
Matrix* mat_copy(const Matrix* m);
Matrix* mat_add(const Matrix* a, const Matrix* b);
Matrix* mat_sub(const Matrix* a, const Matrix* b);
Matrix* mat_mul(const Matrix* a, const Matrix* b);
Matrix* mat_transpose(const Matrix* m);
Matrix* mat_inverse(const Matrix* m);
double mat_det(const Matrix* m);
double mat_trace(const Matrix* m);
Matrix* mat_scale(const Matrix* m, double scalar);
void mat_set(Matrix* m, int i, int j, double v);
double mat_get(const Matrix* m, int i, int j);
void mat_print(const Matrix* m, const char* name);

/* Vector operations */
Vector* vec_create(int n);
void vec_free(Vector* v);
Vector* vec_mat_mul(const Matrix* m, const Vector* v);
double vec_norm(const Vector* v);
double vec_dot(const Vector* a, const Vector* b);

/* State Space */
StateSpace* ss_create(int n_states, int n_inputs, int n_outputs, bool continuous);
void ss_free(StateSpace* ss);
Matrix* ss_controllability(const StateSpace* ss);
Matrix* ss_observability(const StateSpace* ss);
int ss_rank(const Matrix* m);
bool ss_is_observable(const StateSpace* ss);

/* Eigenvalue computation (2x2 and power iteration for larger) */
EigenResult* mat_eigen_2x2(const Matrix* m);
EigenResult* mat_eigen_power_iteration(const Matrix* m, int max_iter);
void eigen_free(EigenResult* e);
bool mat_is_stable(const Matrix* A, bool continuous);

/* Solve Ax=b via Gaussian elimination */
Vector* mat_solve(const Matrix* A, const Vector* b);

#endif
