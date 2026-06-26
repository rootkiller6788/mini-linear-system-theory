#ifndef TFM_POLES_ZEROS_H
#define TFM_POLES_ZEROS_H

#include "tfm_core.h"

/* ============================================================================
 * Poles and Zeros of Transfer Functions and MIMO Systems
 *
 * SISO: poles = roots of denominator, zeros = roots of numerator
 *
 * MIMO poles: roots of the pole polynomial (Smith-McMillan denominator)
 * MIMO zeros: transmission zeros (where G(s) loses rank)
 *
 * Based on:
 *   Rosenbrock ? "State-Space and Multivariable Theory" (1970)
 *   MacFarlane & Karcanias ? "Poles and Zeros of Linear Multivariable Systems" (1976)
 *   Kailath ? "Linear Systems" (1980), Chapter 6
 * ============================================================================ */

/* --- Smith-McMillan Form --- */
typedef struct {
    TFMPolynomial** diagonal;   /* Diagonal polynomials ?_i(s)/?_i(s) */
    int*            epsilon;    /* Numerator polynomials as arrays */
    int             n_diag;     /* Number of diagonal entries */
    int             rank;       /* Normal rank of G(s) */
    TFMPolynomial*  pole_polynomial;   /* Product of all ?_i */
    TFMPolynomial*  zero_polynomial;   /* Product of all ?_i */
    bool            is_computed;
} TFMSmithMcMillan;

/* --- System Poles/Zeros --- */
typedef struct {
    TFMPoleZeroMap* siso_map;      /* For SISO systems */
    TFMSmithMcMillan* smith_form;  /* For MIMO systems */
    int             n_transmission_zeros;
    TFMComplex*     transmission_zeros;
    bool            is_siso;
} TFMSystemPolesZeros;

/* ===================================================================
 * SISO Poles and Zeros
 * =================================================================== */

/* Find poles (roots of denominator) of a SISO transfer function */
TFMPoleZeroMap* tfm_siso_poles_zeros(const TFMTransferFunction* tf);
void            tfm_pzmap_free(TFMPoleZeroMap* map);
void            tfm_pzmap_print(const TFMPoleZeroMap* map);

/* Check stability: all poles have Re(s) < 0 */
bool tfm_is_stable_siso(const TFMTransferFunction* tf);
bool tfm_is_minimum_phase_siso(const TFMTransferFunction* tf);

/* ===================================================================
 * MIMO Poles and Zeros
 * =================================================================== */

/* Compute poles and transmission zeros for MIMO system */
TFMSystemPolesZeros* tfm_mimo_poles_zeros(const TFMSystem* tfm);
void                 tfm_syspz_free(TFMSystemPolesZeros* spz);
void                 tfm_syspz_print(const TFMSystemPolesZeros* spz);

/* Transmission zeros: values of s where G(s) loses normal rank */
int tfm_transmission_zeros(const TFMSystem* tfm, TFMComplex* zeros, int max_z);

/* Invariant zeros: eigenvalues of (A - ?I) restricted to nullspace of [C; B] */
int tfm_invariant_zeros(const TFMSStateSpace* ss, TFMComplex* zeros, int max_z);

/* ===================================================================
 * Smith-McMillan Form
 * =================================================================== */

/* Compute Smith-McMillan form of a transfer function matrix */
TFMSmithMcMillan* tfm_smith_mcmillan(const TFMSystem* tfm);
void              tfm_smith_free(TFMSmithMcMillan* sm);
void              tfm_smith_print(const TFMSmithMcMillan* sm);

/* Extract poles and zeros from Smith-McMillan form */
int tfm_smith_poles(const TFMSmithMcMillan* sm, TFMComplex* poles, int max_p);
int tfm_smith_zeros(const TFMSmithMcMillan* sm, TFMComplex* zeros, int max_z);

/* Normal rank of G(s) */
int tfm_normal_rank(const TFMSystem* tfm);

/* ===================================================================
 * Stability Analysis
 * =================================================================== */

bool tfm_is_stable_mimo(const TFMSystem* tfm);
bool tfm_is_minimum_phase_mimo(const TFMSystem* tfm);
double tfm_stability_margin(const TFMSystem* tfm);  /* Min distance to j? axis */

#endif
