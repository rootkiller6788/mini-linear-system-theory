#ifndef TFM_CONVERSION_H
#define TFM_CONVERSION_H

#include "tfm_core.h"

/* ============================================================================
 * Conversions Between State-Space and Transfer Function Representations
 *
 * Key formula: G(s) = C(sI - A)^{-1}B + D = C*adj(sI-A)*B/det(sI-A) + D
 *
 * Also implements Matrix Fraction Descriptions (MFD):
 *   Right MFD: G(s) = N_R(s) * D_R(s)^{-1}
 *   Left MFD:  G(s) = D_L(s)^{-1} * N_L(s)
 *
 * Based on:
 *   Kailath ? "Linear Systems" (1980), Chapter 6
 *   Chen ? "Linear System Theory and Design" (1999), Chapter 4
 * ============================================================================ */

/* --- Conversion Result --- */
typedef struct {
    TFMSystem*   tf_matrix;         /* Transfer function matrix G(s) */
    TFMPolynomial* common_denominator; /* det(sI-A), shared by all entries */
    bool         is_minimal;        /* Was the SS realization minimal? */
} TFMConversion;

/* --- Matrix Fraction Description --- */
typedef struct {
    TFMMatrix** num_matrices;    /* N_R(s) or N_L(s): polynomial matrices */
    TFMMatrix** den_matrices;    /* D_R(s) or D_L(s): polynomial matrices */
    int         degree;          /* Maximum polynomial degree */
    bool        is_right;        /* True = right MFD, false = left MFD */
    bool        is_coprime;      /* Are N and D coprime? */
    int         rows, cols;
} TFMMFD;

/* ===================================================================
 * State-Space to Transfer Function
 * =================================================================== */

/* Convert SISO state-space to transfer function using Leverrier's algorithm */
TFMTransferFunction* tfm_ss2tf_siso(const TFMSStateSpace* ss);

/* Convert MIMO state-space to transfer function matrix
 * G(s) = C * (sI-A)^{-1} * B + D
 * Uses Faddeev-Leverrier algorithm for (sI-A)^{-1} */
TFMSystem* tfm_ss2tf_mimo(const TFMSStateSpace* ss);

/* Get common denominator (characteristic polynomial) */
TFMPolynomial* tfm_ss_char_poly(const TFMSStateSpace* ss);

/* ===================================================================
 * Transfer Function to State-Space (Realization)
 * =================================================================== */

/* Controllable canonical form realization for SISO transfer function */
TFMSStateSpace* tfm_tf2ss_controllable(const TFMTransferFunction* tf);

/* Observable canonical form realization for SISO transfer function */
TFMSStateSpace* tfm_tf2ss_observable(const TFMTransferFunction* tf);

/* Minimal realization (poles with zero cancellation removed) */
TFMSStateSpace* tfm_tf2ss_minimal(const TFMTransferFunction* tf);

/* ===================================================================
 * Matrix Fraction Descriptions (MFD)
 * =================================================================== */

/* Compute right MFD: G(s) = N_R(s) * D_R(s)^{-1} */
TFMMFD* tfm_right_mfd(const TFMSystem* tfm);

/* Compute left MFD: G(s) = D_L(s)^{-1} * N_L(s) */
TFMMFD* tfm_left_mfd(const TFMSystem* tfm);

void tfm_mfd_free(TFMMFD* mfd);
void tfm_mfd_print(const TFMMFD* mfd);

/* ===================================================================
 * Similarity Transform
 * =================================================================== */

/* Apply similarity transform: A' = T*A*T^{-1}, B' = T*B, C' = C*T^{-1} */
TFMSStateSpace* tfm_ss_similarity(const TFMSStateSpace* ss, const TFMMatrix* T);

#endif
