#ifndef KD_CANONICAL_H
#define KD_CANONICAL_H
#include "kd_core.h"

/* ============================================================================
 * Canonical Forms — Controller, Observer, and Modal Forms
 *
 * Controller Canonical Form (CCF):
 *   Ac = [0 1 0 ... 0; 0 0 1 ... 0; ...; -a0 -a1 ... -a_{n-1}]
 *   Bc = [0; 0; ...; 1]
 *
 * Observer Canonical Form (OCF):
 *   Ao = [0 0 ... -a0; 1 0 ... -a1; 0 1 ... -a2; ...]
 *   Co = [0 0 ... 1]
 *
 * Modal (Diagonal/Jordan) Canonical Form:
 *   Am = diag(lambda_1, ..., lambda_n) or Jordan blocks
 *
 * These forms are useful for:
 *   - Pole placement design
 *   - State observer design
 *   - Understanding system structure
 * ============================================================================ */

/* Controller canonical form for SISO system */
KDSystem* kd_controller_canonical(KDSystem* sys);
bool kd_is_controller_canonical(KDSystem* sys);

/* Observer canonical form for SISO system */
KDSystem* kd_observer_canonical(KDSystem* sys);
bool kd_is_observer_canonical(KDSystem* sys);

/* Modal (diagonal) canonical form: A = PDP^{-1} */
KDSystem* kd_modal_canonical(KDSystem* sys);
bool kd_is_modal_canonical(KDSystem* sys);

/* Companion matrix from coefficients */
KDMatrix* kd_companion_matrix(double* coeffs, int n);

/* Extract characteristic polynomial coefficients */
double* kd_char_poly(KDMatrix* A, int* degree);
void kd_char_poly_free(double* coeffs);

/* Eigenvalue computation (QR algorithm for small matrices) */
double* kd_eigenvalues(KDMatrix* A, int* n_eig);
void kd_eigenvalues_free(double* ev);

/* Check if two systems are similar (same eigenvalues, same I/O behavior) */
bool kd_are_similar(KDSystem* sys1, KDSystem* sys2);
#endif
