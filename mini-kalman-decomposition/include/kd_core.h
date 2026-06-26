#ifndef KD_CORE_H
#define KD_CORE_H
#include <stdbool.h>
#include <stddef.h>

/* ============================================================================
 * Kalman Decomposition — Core Types
 *
 * R.E. Kalman (1960, 1963): The state space of any linear time-invariant
 * system x'=Ax+Bu, y=Cx+Du decomposes into four orthogonal subspaces:
 *
 *   CO  : Controllable + Observable (minimal realization)
 *   COb : Controllable + Unobservable
 *   CbO : Uncontrollable + Observable
 *   CbOb: Uncontrollable + Unobservable
 *
 * Only the CO subsystem appears in the input-output transfer function.
 * ============================================================================ */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    double* data;
    int rows;
    int cols;
    int capacity;
} KDMatrix;

/* Linear state-space system: x' = Ax + Bu, y = Cx + Du */
typedef struct {
    KDMatrix* A;   /* n×n system matrix */
    KDMatrix* B;   /* n×m input matrix */
    KDMatrix* C;   /* p×n output matrix */
    KDMatrix* D;   /* p×m feedthrough matrix */
    int n;         /* State dimension */
    int m;         /* Input dimension */
    int p;         /* Output dimension */
} KDSystem;

/* Decomposition subspace labels */
typedef enum {
    KD_SUBSPACE_CO  = 0,  /* Controllable + Observable */
    KD_SUBSPACE_COb = 1,  /* Controllable + Unobservable */
    KD_SUBSPACE_CbO = 2,  /* Uncontrollable + Observable */
    KD_SUBSPACE_CbOb= 3,  /* Uncontrollable + Unobservable */
    KD_NUM_SUBSPACES = 4
} KDSubspace;

/* Kalman decomposition result */
typedef struct {
    KDSystem* original;
    KDSystem* transformed;
    KDMatrix* T;           /* n×n similarity transform */
    KDMatrix* Tinv;        /* n×n inverse transform */

    int dims[4];           /* Dimension of each subspace */
    int* perm;             /* Permutation: perm[i] = new index of original state i */
    int n_co;              /* Dimension of CO subspace */

    /* Extracted CO subsystem */
    KDMatrix* A_co;
    KDMatrix* B_co;
    KDMatrix* C_co;
} KalmanDecomposition;

/* Controllability/Observability results */
typedef struct {
    bool is_controllable;
    bool is_observable;
    bool is_stabilizable;
    bool is_detectable;
    int rank_ctrb;
    int rank_obs;
    int* uncontrollable_modes;
    int* unobservable_modes;
    int n_uncontrollable;
    int n_unobservable;
} KDProperties;

/* --- Core API --- */
KDMatrix* kd_matrix_create(int rows, int cols);
void kd_matrix_free(KDMatrix* m);
void kd_matrix_set(KDMatrix* m, int i, int j, double val);
double kd_matrix_get(KDMatrix* m, int i, int j);
KDMatrix* kd_matrix_eye(int n);
KDMatrix* kd_matrix_zeros(int rows, int cols);
KDMatrix* kd_matrix_copy(KDMatrix* src);
void kd_matrix_print(KDMatrix* m);
void kd_matrix_print_sub(KDMatrix* m, int r0, int c0, int rows, int cols);

/* System API */
KDSystem* kd_system_create(int n, int m, int p);
void kd_system_free(KDSystem* sys);
void kd_system_set_A(KDSystem* sys, int i, int j, double val);
void kd_system_set_B(KDSystem* sys, int i, int j, double val);
void kd_system_set_C(KDSystem* sys, int i, int j, double val);
void kd_system_print(KDSystem* sys);
KDSystem* kd_system_copy(KDSystem* src);

/* Matrix operations */
KDMatrix* kd_matrix_mul(KDMatrix* A, KDMatrix* B);
KDMatrix* kd_matrix_add(KDMatrix* A, KDMatrix* B);
KDMatrix* kd_matrix_sub(KDMatrix* A, KDMatrix* B);
KDMatrix* kd_matrix_transpose(KDMatrix* A);
KDMatrix* kd_matrix_inverse(KDMatrix* A);
int kd_matrix_rank(KDMatrix* M);
double kd_matrix_det(KDMatrix* M);
KDMatrix* kd_matrix_concat_horiz(KDMatrix* A, KDMatrix* B);
KDMatrix* kd_matrix_concat_vert(KDMatrix* A, KDMatrix* B);
#endif
