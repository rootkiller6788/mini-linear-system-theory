#ifndef LMI_SCHUR_H
#define LMI_SCHUR_H
#include "lmi_core.h"

/* ===================================================================
 * Schur Complement Theory
 *
 * For symmetric M = [A B; B' C] with C > 0:
 *   M > 0  <=>  C > 0  AND  A - B*C^{-1}*B' > 0
 *
 * The Schur complement S = A - B*C^{-1}*B' converts a larger
 * matrix inequality into two smaller ones, enabling efficient
 * LMI formulation of many control problems.
 *
 * Applications: Lyapunov stability, H2/Hinf control, Kalman
 * filtering, dissipativity analysis.
 * =================================================================== */

/* --- Block matrix [A B; B' C] --- */
typedef struct {
    Matrix* A; Matrix* B; Matrix* C;
    int     n; /* dim of A */
    int     m; /* dim of C */
} BlockMatrix;

/* --- Schur complement result --- */
typedef struct {
    Matrix* S;    /* Schur complement: A - B*inv(C)*B' */
    bool    C_pd;  /* Is C positive definite? */
    bool    M_pd;  /* Is M = [A B; B' C] positive definite? */
    double  cond_C; /* Condition number of C */
} SchurResult;

BlockMatrix*  schur_block_create(Matrix* A, Matrix* B, Matrix* C);
void          schur_block_free(BlockMatrix* bm);
SchurResult*  schur_compute(BlockMatrix* bm);
void          schur_result_free(SchurResult* sr);
bool          schur_check_pd(BlockMatrix* bm);
double        schur_cond_upper_bound(BlockMatrix* bm);
Matrix*       schur_complement_matrix(Matrix* A, Matrix* B, Matrix* C);
void          schur_print(SchurResult* sr);

/* --- Riccati LMI via Schur --- */
Matrix*       schur_riccati_lmi(Matrix* A, Matrix* B, Matrix* Q, Matrix* R);

#endif

Matrix* schur_generalized(Matrix* A, Matrix* B, Matrix* C, Matrix* D);
bool    schur_diagonal_dominance(BlockMatrix* bm);
double  schur_smw_determinant(Matrix* A, Matrix* U, Matrix* V);
