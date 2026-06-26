#ifndef LMI_SYNTHESIS_H
#define LMI_SYNTHESIS_H

#include "lmi_core.h"
#include <stdbool.h>

/* ==============================================================
 * lmi_synthesis.h - KYP Lemma, H-infinity Synthesis & Multi-Objective LMI
 *
 * Kalman-Yakubovich-Popov (KYP) Lemma:
 *   Connects frequency domain inequalities to LMI constraints.
 *   G(s) = C*(sI-A)^{-1}*B + D is SPR iff exists P > 0 such that
 *   [A'*P + P*A   P*B - C']  < 0
 *   [B'*P - C     -(D+D')  ]
 *
 * H-infinity Control via LMI (bounded real lemma):
 *   ||G(s)||_inf < gamma iff exists P > 0 such that
 *   [A'*P + P*A   P*B    C'   ]  < 0
 *   [B'*P        -gamma*I D'  ]
 *   [C            D      -gamma*I]
 *
 * Mixed H2/H-infinity:
 *   Multi-objective: minimize H2 cost subject to H-inf constraint.
 *
 * References:
 *   Boyd, El Ghaoui, Feron & Balakrishnan (1994) "LMI in System
 *     and Control Theory" (SIAM)
 *   Gahinet & Apkarian (1994) "A linear matrix inequality approach
 *     to H-infinity control"
 *   Scherer, Gahinet & Chilali (1997) "Multiobjective output-feedback
 *     control via LMI optimization"
 * ============================================================== */

/* --- KYP Lemma --- */
typedef struct {
    LMI_Matrix* P;            /* Lyapunov solution */
    bool is_spr;              /* strictly positive real */
    bool is_passive;          /* passive (PR) */
    double passivity_index;   /* maximum nu: G + nu*I is PR */
} LMI_KYP;

LMI_KYP* lmi_kyp_check(const LMI_Matrix* A, const LMI_Matrix* B,
                        const LMI_Matrix* C, const LMI_Matrix* D);
void lmi_kyp_free(LMI_KYP* kyp);

/* --- Bounded Real Lemma (H-infinity norm check) --- */
typedef struct {
    double gamma;             /* H-infinity norm upper bound */
    LMI_Matrix* P;            /* Lyapunov solution */
    bool feasible;            /* whether gamma is achievable */
} LMI_BRL;

LMI_BRL* lmi_bounded_real(const LMI_Matrix* A, const LMI_Matrix* B,
                           const LMI_Matrix* C, const LMI_Matrix* D,
                           double gamma_guess);
void lmi_brl_free(LMI_BRL* brl);

/* --- H-infinity State Feedback Synthesis --- */
typedef struct {
    LMI_Matrix* K;            /* state feedback gain */
    double gamma_opt;         /* optimal H-infinity performance */
    bool feasible;
    int iterations;
} LMI_HinfStateFeedback;

LMI_HinfStateFeedback* lmi_hinf_state_feedback(const LMI_Matrix* A,
                                                 const LMI_Matrix* B,
                                                 const LMI_Matrix* C,
                                                 const LMI_Matrix* D,
                                                 double gamma_target);
void lmi_hinf_sf_free(LMI_HinfStateFeedback* hinf);

/* --- Mixed H2/H-infinity --- */
typedef struct {
    LMI_Matrix* K;            /* controller gain */
    double h2_cost;           /* H2 performance */
    double hinf_cost;         /* H-infinity performance */
    double gamma_bound;       /* H-inf constraint */
    bool feasible;
} LMI_MixedH2Hinf;

LMI_MixedH2Hinf* lmi_mixed_h2_hinf(const LMI_Matrix* A, const LMI_Matrix* B,
                                    const LMI_Matrix* C1, const LMI_Matrix* D11,
                                    const LMI_Matrix* C2, const LMI_Matrix* D21,
                                    double gamma);
void lmi_mixed_free(LMI_MixedH2Hinf* m);

/* --- D-Stability: regional pole placement via LMI --- */
typedef enum {
    LMI_D_HALF_PLANE = 0,     /* Re(s) < -alpha */
    LMI_D_CONIC     = 1,      /* conic sector: |Im(s)| < -tan(theta)*Re(s) */
    LMI_D_DISK      = 2,      /* |s + q| < r */
    LMI_D_STRIP     = 3       /* -beta < Re(s) < -alpha */
} LMI_DRegion;

typedef struct {
    LMI_Matrix* K;
    bool feasible;
    double alpha, theta, q, r, beta;  /* D-region parameters */
    int region_type;
} LMI_DStability;

LMI_DStability* lmi_d_stability(const LMI_Matrix* A, const LMI_Matrix* B,
                                 LMI_DRegion region, double param1, double param2);
void lmi_d_stability_free(LMI_DStability* ds);

/* --- Schur Complement Utility --- */
bool lmi_is_schur_stable(const LMI_Matrix* M, double tol);
LMI_Matrix* lmi_schur_complement(const LMI_Matrix* M11, const LMI_Matrix* M12,
                                  const LMI_Matrix* M21, const LMI_Matrix* M22);

#endif
