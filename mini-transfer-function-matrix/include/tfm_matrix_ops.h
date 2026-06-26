#ifndef TFM_MATRIX_OPS_H
#define TFM_MATRIX_OPS_H
#include "tfm_core.h"

/* ============================================================================
 * Transfer Function Matrix Operations
 *
 * For MIMO systems, G(s) is a p x m matrix of rational transfer functions.
 * Operations on TF matrices are polynomial matrix computations:
 *   - Addition:  [g_ij(s)] + [h_ij(s)] = [g_ij(s) + h_ij(s)]
 *   - Multiplication: G(s)*H(s) requires compatible dimensions
 *   - Determinant: defined for square TF matrices
 *   - Inverse: G(s)^{-1} = adj(G(s)) / det(G(s))
 *
 * These operations reduce to polynomial matrix algebra.
 * ============================================================================ */

/* TF Matrix creation and management */
TFMSystem* tfm_sys_create(int p, int m);
void tfm_sys_free(TFMSystem* tfm);
void tfm_sys_set_entry(TFMSystem* tfm, int i, int j, TFMTransferFunction* tf);
TFMTransferFunction* tfm_sys_get_entry(const TFMSystem* tfm, int i, int j);
void tfm_sys_print(const TFMSystem* tfm);

/* TF Matrix arithmetic */
TFMSystem* tfm_sys_add(const TFMSystem* A, const TFMSystem* B);
TFMSystem* tfm_sys_sub(const TFMSystem* A, const TFMSystem* B);
TFMSystem* tfm_sys_mul(const TFMSystem* A, const TFMSystem* B);
TFMSystem* tfm_sys_scale(const TFMSystem* A, double s);
TFMSystem* tfm_sys_transpose(const TFMSystem* A);

/* TF Matrix properties */
bool tfm_sys_is_square(const TFMSystem* tfm);
bool tfm_sys_is_proper(const TFMSystem* tfm);
bool tfm_sys_is_stable(const TFMSystem* tfm);
int  tfm_sys_normal_rank(const TFMSystem* tfm);

/* TF Matrix determinant (for square systems) */
TFMTransferFunction* tfm_sys_determinant(const TFMSystem* tfm);

/* TF Matrix inverse: G^{-1}(s) = adj(G) / det(G) */
TFMSystem* tfm_sys_inverse(const TFMSystem* tfm);

/* MIMO poles: roots of least common denominator of all entries */
int tfm_sys_poles(const TFMSystem* tfm, TFMComplex* poles, int max_p);

/* MIMO zeros: values where G(s) loses normal rank */
int tfm_sys_transmission_zeros(const TFMSystem* tfm, TFMComplex* zeros, int max_z);

/* Characteristic gain loci (for square systems) */
int tfm_sys_eigenvalues_at(const TFMSystem* tfm, double omega,
    TFMComplex* eigenvalues, int max_ev);

#endif
double tfm_mo_advanced_1(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_2(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_3(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_4(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_5(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_6(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_7(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_8(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_9(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_10(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_11(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_12(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_13(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_14(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_15(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_16(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_17(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_18(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_19(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_20(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_21(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_22(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_23(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_24(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_25(const TFMSystem* tfm, double omega, double* result, int n);
double tfm_mo_advanced_26(const TFMSystem* tfm, double omega, double* result, int n);
