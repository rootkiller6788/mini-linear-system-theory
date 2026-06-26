#ifndef STATE_SPACE_CORE_H
#define STATE_SPACE_CORE_H
#include <stdbool.h>
#include <stddef.h>

typedef struct { int rows, cols; double* data; } Matrix;
typedef struct { int n; Matrix* A; Matrix* B; Matrix* C; Matrix* D; } SSModel;
Matrix* mat_create(int rows, int cols);
void mat_free(Matrix* m);
Matrix* mat_copy(const Matrix* m);
Matrix* mat_add(const Matrix* a, const Matrix* b);
Matrix* mat_sub(const Matrix* a, const Matrix* b);
Matrix* mat_mul(const Matrix* a, const Matrix* b);
Matrix* mat_transpose(const Matrix* m);
Matrix* mat_inverse(const Matrix* m);
double mat_det(const Matrix* m);
double mat_trace(const Matrix* m);
int mat_rank(const Matrix* m);
void mat_print(const Matrix* m, const char* name);
Matrix* mat_identity(int n);
Matrix* mat_zeros(int r, int c);
double* mat_eigenvalues(const Matrix* m, int* n_ev);
SSModel* ss_create(int n, int m, int p);
void ss_free(SSModel* ss);
Matrix* ss_controllability_matrix(const SSModel* ss);
bool ss_is_controllable(const SSModel* ss);
void ss_print(const SSModel* ss);
#define MAT_EPS 1e-12
#define MAT_MAX_SIZE 64
double mat_cond(const Matrix* m);
void mat_balance(Matrix* A);
void mat_hessenberg(Matrix* A,Matrix** Q);
Matrix* mat_care(const Matrix* A,const Matrix* B,const Matrix* Q,const Matrix* R,int max_iter,double tol);
Matrix* mat_step_response(const SSModel* ss,double t);
Matrix* mat_solve_lyapunov(const Matrix* A,const Matrix* Q);
double mat_norm(const Matrix* m,const char* type);
Matrix* mat_schur_complement(const Matrix* A,const Matrix* B,const Matrix* C,const Matrix* D);
Matrix* mat_power(const Matrix* A,int k);
bool mat_lu_decomposition(Matrix* A,int* pivot);
double* mat_lu_solve(Matrix* A,double* b,int* pivot);
void mat_qr_decomposition(const Matrix* A,Matrix** Q,Matrix** R);
Matrix* mat_expm(const Matrix* A,double t);
Matrix* mat_kronecker(const Matrix* a,const Matrix* b);
bool mat_is_square(const Matrix* m);
double mat_get(const Matrix* m,int i,int j);
void mat_set(Matrix* m,int i,int j,double v);
int mat_controllability_staircase(const SSModel* ss,Matrix** T,Matrix** Ac,Matrix** Bc);
Matrix* mat_gramian(const Matrix* A,const Matrix* B,const char* type);
#endif
