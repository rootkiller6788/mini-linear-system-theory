#ifndef KD_STABILITY_H
#define KD_STABILITY_H

#include "kd_core.h"
#include <stdbool.h>

/* ==============================================================
 * kd_stability.h - Stability Analysis of Kalman Decomposed Systems
 *
 * Internal stability: All four subsystems (S1-S4) are stable.
 * Lyapunov stability analysis of decomposed subsystems.
 * BIBO stability: Input-output stability = S1 and S2 stable.
 *
 * References:
 *   Kalman (1963) "Mathematical description of linear dynamical systems"
 *   Vidyasagar (1993) Nonlinear Systems Analysis
 * ============================================================== */

/* --- Stability types --- */
typedef enum {
    KD_STABLE_ASYMPTOTIC = 0,   /* all eigenvalues Re < 0 */
    KD_STABLE_MARGINAL   = 1,   /* Re <= 0, jw-axis simple */
    KD_UNSTABLE          = 2    /* at least one Re > 0 */
} KD_StabilityType;

/* --- Decomposed stability result --- */
typedef struct {
    KD_StabilityType S1_ctrb_obsv;    /* minimal subsystem */
    KD_StabilityType S2_ctrb_unobsv;  /* hidden modes (detectability) */
    KD_StabilityType S3_unctrb_obsv;  /* uncontrollable modes (stabilizability) */
    KD_StabilityType S4_unctrb_unobsv;/* completely hidden */
    bool is_internally_stable;
    bool is_bibo_stable;
    bool is_stabilizable;
    bool is_detectable;
} KD_StabilityReport;

/* --- Stability analysis --- */
KD_StabilityReport* kd_analyze_stability(const KDSystem* sys);
void kd_stability_report_free(KD_StabilityReport* r);
void kd_stability_report_print(const KD_StabilityReport* r);

/* --- Lyapunov stability certificate --- */
KDMatrix* kd_lyapunov_certificate(const KDSystem* sys);
bool kd_is_hurwitz(const KDSystem* sys, double tol);

/* --- Decomposed pole analysis --- */
double* kd_decomposed_poles(const KDSystem* sys, int* n_poles,
                              bool* is_S1, bool* is_S2, bool* is_S3, bool* is_S4);

/* --- Stabilizability & Detectability --- */
bool kd_is_stabilizable_check(const KDSystem* sys);
bool kd_is_detectable_check(const KDSystem* sys);

/* --- BIBO stability --- */
bool kd_is_bibo_stable(const KDSystem* sys);
double kd_impulse_response_energy(const KDSystem* sys, double T_max);

#endif
