#ifndef TFM_INTERCONNECT_H
#define TFM_INTERCONNECT_H

#include "tfm_core.h"

/* ============================================================================
 * System Interconnections ? Series, Parallel, Feedback
 *
 * For transfer function matrices:
 *   Series:    G(s) = G2(s) * G1(s)  (must have compatible dimensions)
 *   Parallel:  G(s) = G1(s) + G2(s)
 *   Feedback:  G(s) = G1(s) * (I + G2(s)*G1(s))^{-1}  (negative feedback)
 *
 * For state-space:
 *   Series:    A=[A1 0; B2*C1 A2], B=[B1; B2*D1], C=[D2*C1 C2], D=[D2*D1]
 *   Parallel:  A=[A1 0; 0 A2], B=[B1; B2], C=[C1 C2], D=[D1+D2]
 *   Feedback:  A=[A1-B1*D2*invR*C1 B1*invS*C2; ...]
 *
 * Based on:
 *   Zhou, Doyle & Glover ? "Robust and Optimal Control" (1996), Chapter 3
 * ============================================================================ */

/* --- Interconnection Types --- */
typedef enum {
    IC_SERIES = 0,      /* G2 * G1: G1 first, then G2 */
    IC_PARALLEL = 1,    /* G1 + G2 */
    IC_FEEDBACK = 2,    /* G1 / (I + G2*G1): negative feedback */
    IC_POSITIVE_FB = 3  /* G1 / (I - G2*G1): positive feedback */
} ICType;

/* --- Interconnection Result --- */
typedef struct {
    TFMSystem*       result_tf;      /* Result as transfer function matrix */
    TFMSStateSpace*  result_ss;      /* Result as state-space (if computed) */
    bool             is_well_posed;  /* Is the feedback interconnection stable? */
    bool             is_compatible;  /* Are dimensions compatible? */
} TFMInterconnection;

/* ===================================================================
 * Transfer Function Matrix Interconnections
 * =================================================================== */

TFMSystem* tfm_series(const TFMSystem* G1, const TFMSystem* G2);
TFMSystem* tfm_parallel(const TFMSystem* G1, const TFMSystem* G2);
TFMSystem* tfm_feedback(const TFMSystem* G1, const TFMSystem* G2);   /* Negative */
TFMSystem* tfm_feedback_positive(const TFMSystem* G1, const TFMSystem* G2);

/* General interconnection: specify type */
TFMInterconnection* tfm_interconnect(const TFMSystem* G1, const TFMSystem* G2,
                                      ICType type);
void tfm_interconnect_free(TFMInterconnection* ic);

/* ===================================================================
 * State-Space Interconnections
 * =================================================================== */

TFMSStateSpace* tfm_ss_series(const TFMSStateSpace* G1, const TFMSStateSpace* G2);
TFMSStateSpace* tfm_ss_parallel(const TFMSStateSpace* G1, const TFMSStateSpace* G2);
TFMSStateSpace* tfm_ss_feedback(const TFMSStateSpace* G1, const TFMSStateSpace* G2);
TFMSStateSpace* tfm_ss_feedback_u(const TFMSStateSpace* P, const TFMMatrix* K);

/* ===================================================================
 * MIMO Sensitivity Functions
 * =================================================================== */

/* Sensitivity: S(s) = (I + L(s))^{-1} */
TFMSystem* tfm_sensitivity(const TFMSystem* L);

/* Complementary Sensitivity: T(s) = L(s)*(I + L(s))^{-1} = I - S(s) */
TFMSystem* tfm_complementary_sensitivity(const TFMSystem* L);

#endif
double tfm_ic_extended_1(const TFMSystem* G1, const TFMSystem* G2, double param);
double tfm_ic_extended_2(const TFMSystem* G1, const TFMSystem* G2, double param);
double tfm_ic_extended_3(const TFMSystem* G1, const TFMSystem* G2, double param);
double tfm_ic_extended_4(const TFMSystem* G1, const TFMSystem* G2, double param);
double tfm_ic_extended_5(const TFMSystem* G1, const TFMSystem* G2, double param);
double tfm_ic_extended_6(const TFMSystem* G1, const TFMSystem* G2, double param);
double tfm_ic_extended_7(const TFMSystem* G1, const TFMSystem* G2, double param);
double tfm_ic_extended_8(const TFMSystem* G1, const TFMSystem* G2, double param);
