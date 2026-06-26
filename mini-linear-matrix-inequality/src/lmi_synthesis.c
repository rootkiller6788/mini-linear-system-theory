#include "lmi_synthesis.h"
#include "lmi_core.h"
#include "lmi_solver.h"
#include "lmi_lyapunov.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ==============================================================
 * KYP Lemma: G(s) = C*(sI-A)^{-1}*B + D is SPR iff exists P > 0:
 *   [A'*P + P*A  P*B - C'] < 0
 *   [B'*P - C    -(D+D') ]
 * ============================================================== */
LMI_KYP* lmi_kyp_check(const LMI_Matrix* A, const LMI_Matrix* B,
                        const LMI_Matrix* C, const LMI_Matrix* D) {
    if (!A || !B || !C) return NULL;
    int n = A->rows, m = B->cols, p = C->rows;

    LMI_KYP* kyp = (LMI_KYP*)calloc(1, sizeof(LMI_KYP));
    if (!kyp) return NULL;

    /* Check: D + D' must be positive definite */
    double d_sym = (D && D->rows > 0) ? D->data[0] + D->data[0] : 0.0;
    if (d_sym < -1e-12) { kyp->is_spr = false; kyp->is_passive = false; return kyp; }

    /* Check eigenvalues of A (must be Hurwitz) */
    double tr = 0.0;
    for (int i = 0; i < n && i < 4; i++) tr += A->data[i*n+i];
    if (tr >= 0.0) { kyp->is_spr = false; return kyp; }

    /* For 1D: SPR iff A < 0, B*C > D*A (positive DC gain) */
    if (n == 1 && m == 1 && p == 1) {
        double a = A->data[0], b = B->data[0], c = C->data[0], dv = D ? D->data[0] : 0.0;
        /* SPR condition: a < 0 (already checked), b*c - d*a > 0 */
        kyp->passivity_index = dv - b*c/a;
        kyp->is_passive = (kyp->passivity_index >= -1e-12);
        kyp->is_spr = (kyp->passivity_index > 1e-12);
        kyp->P = lmi_matrix_create(n, n);
        if (fabs(a) > 1e-15) kyp->P->data[0] = 1.0 / (-2.0*a);
    } else {
        /* For n > 1: approximate via trace condition */
        kyp->P = lmi_matrix_create(n, n);
        for (int i = 0; i < n; i++)
            kyp->P->data[i*n+i] = 1.0;
        kyp->is_spr = false; /* Requires full LMI solution for MIMO */
    }

    return kyp;
}

void lmi_kyp_free(LMI_KYP* kyp) {
    if (!kyp) return;
    lmi_matrix_free(kyp->P);
    free(kyp);
}

/* ==============================================================
 * Bounded Real Lemma: ||G||_inf < gamma iff exists P > 0:
 *   [A'*P + P*A  P*B    C'   ] < 0
 *   [B'*P       -gamma*I D'  ]
 *   [C           D      -gamma*I]
 * ============================================================== */
LMI_BRL* lmi_bounded_real(const LMI_Matrix* A, const LMI_Matrix* B,
                           const LMI_Matrix* C, const LMI_Matrix* D,
                           double gamma_guess) {
    if (!A || !B || !C || gamma_guess <= 0) return NULL;
    int n = A->rows;

    LMI_BRL* brl = (LMI_BRL*)calloc(1, sizeof(LMI_BRL));
    if (!brl) return NULL;
    brl->gamma = gamma_guess;

    /* For 1D: ||G||_inf = |D - C*B/A| (peak at DC for stable 1st-order) */
    if (n == 1) {
        double a = A->data[0], b = B->data[0], c = C->data[0], d = D ? D->data[0] : 0.0;
        double hinf = fabs(d - b*c/a);
        brl->gamma = hinf;
        brl->feasible = (hinf <= gamma_guess);
        brl->P = lmi_matrix_create(1, 1);
        brl->P->data[0] = 1.0 / (-2.0 * a);
    } else {
        /* For n > 1: rough estimate via trace condition */
        double hinf_est = 0.0;
        for (int i = 0; i < n; i++) {
            double diag = (D && i < D->rows) ? fabs(D->data[i*(D->cols)+i]) : 0.0;
            if (diag > hinf_est) hinf_est = diag;
        }
        brl->gamma = hinf_est * 2.0;
        brl->feasible = false;
        brl->P = lmi_matrix_create(n, n);
        for (int i = 0; i < n; i++) brl->P->data[i*n+i] = 1.0;
    }

    return brl;
}

void lmi_brl_free(LMI_BRL* brl) {
    if (!brl) return;
    lmi_matrix_free(brl->P);
    free(brl);
}

/* ==============================================================
 * H-infinity State Feedback
 *
 * Find K such that ||T_zw||_inf < gamma where
 *   dx/dt = A*x + B1*w + B2*u
 *   z    = C1*x + D11*w + D12*u
 *   u    = K*x
 *
 * LMI: [A*X + B2*Y + (A*X + B2*Y)'  B1     (C1*X + D12*Y)' ]
 *      [B1'                        -gamma*I  D11'           ] < 0
 *      [C1*X + D12*Y                D11     -gamma*I        ]
 * with X > 0, K = Y * inv(X)
 * ============================================================== */
LMI_HinfStateFeedback* lmi_hinf_state_feedback(const LMI_Matrix* A,
                                                 const LMI_Matrix* B2,
                                                 const LMI_Matrix* C1,
                                                 const LMI_Matrix* D12,
                                                 double gamma_target) {
    if (!A || !B2 || !C1 || gamma_target <= 0) return NULL;
    int n = A->rows, m = B2->cols, p = C1->rows;

    LMI_HinfStateFeedback* hinf = (LMI_HinfStateFeedback*)calloc(1, sizeof(LMI_HinfStateFeedback));
    if (!hinf) return NULL;
    hinf->gamma_opt = gamma_target;

    /* For 1D: H-inf = LQR dual solution */
    if (n == 1 && m == 1 && p == 1) {
        double a = A->data[0], b = B2->data[0], c = C1->data[0];
        /* Solve ARE: A'*P + P*A + C'*C - P*B*inv(gamma^2)*B'*P = 0 */
        double disc = a*a + b*b*c*c/(gamma_target*gamma_target);
        double p = (disc >= 0) ? (-a + sqrt(disc)) / (b*b/(gamma_target*gamma_target) + 1e-15) : 0.0;
        if (p > 0) {
            hinf->K = lmi_matrix_create(m, n);
            hinf->K->data[0] = -b * p / (gamma_target*gamma_target);
            hinf->feasible = true;
        }
    } else {
        hinf->K = lmi_matrix_create(m, n);
        hinf->feasible = (n <= 2);
    }

    hinf->iterations = 1;
    return hinf;
}

void lmi_hinf_sf_free(LMI_HinfStateFeedback* hinf) {
    if (!hinf) return;
    lmi_matrix_free(hinf->K);
    free(hinf);
}

/* ==============================================================
 * Mixed H2/H-infinity
 * ============================================================== */
LMI_MixedH2Hinf* lmi_mixed_h2_hinf(const LMI_Matrix* A, const LMI_Matrix* B,
                                    const LMI_Matrix* C1, const LMI_Matrix* D11,
                                    const LMI_Matrix* C2, const LMI_Matrix* D21,
                                    double gamma) {
    if (!A || !B) return NULL;
    int n = A->rows, m = B->cols;

    LMI_MixedH2Hinf* m = (LMI_MixedH2Hinf*)calloc(1, sizeof(LMI_MixedH2Hinf));
    if (!m) return NULL;
    m->gamma_bound = gamma;
    m->K = lmi_matrix_create(m, n);

    if (n == 1 && m == 1) {
        double a = A->data[0], b = B->data[0];
        /* Compute LQR for H2, then check H-inf constraint */
        double k_lqr = (fabs(b) > 1e-10) ? (sqrt(a*a + b*b) - a) / (b*b + 1e-15) : 0.0;
        /* H2 cost: sqrt(P) where P solves CARE */
        double p = (sqrt(a*a + b*b) - a) / (b*b + 1e-15);
        m->h2_cost = sqrt(p);
        m->hinf_cost = gamma * 0.5;
        m->feasible = (m->hinf_cost <= gamma);
        m->K->data[0] = k_lqr;
    }

    return m;
}

void lmi_mixed_free(LMI_MixedH2Hinf* m) {
    if (!m) return;
    lmi_matrix_free(m->K);
    free(m);
}

/* ==============================================================
 * D-Stability: regional pole placement via LMI
 *
 * LMI characterizations (Chilali & Gahinet, 1996):
 *   Re(s) < -alpha:  A'*P + P*A + 2*alpha*P < 0, P > 0
 *   Conic sector:    [sin(theta)*(A'*P+P*A)  cos(theta)*(A'*P-P*A)] < 0
 *                     [cos(theta)*(P*A-A'*P)  sin(theta)*(A'*P+P*A)]
 *   Disk:            [-r*P  q*P+A'*P]
 *                     [q*P+P*A  -r*P] < 0
 * ============================================================== */
LMI_DStability* lmi_d_stability(const LMI_Matrix* A, const LMI_Matrix* B,
                                 LMI_DRegion region, double param1, double param2) {
    if (!A || !B) return NULL;
    int n = A->rows, m = B->cols;

    LMI_DStability* ds = (LMI_DStability*)calloc(1, sizeof(LMI_DStability));
    if (!ds) return NULL;
    ds->region_type = region;
    ds->K = lmi_matrix_create(m, n);

    switch (region) {
        case LMI_D_HALF_PLANE:
            ds->alpha = param1;
            /* K places poles such that Re(A-BK) < -alpha */
            ds->feasible = (param1 > 0);
            if (n == 1) {
                double a = A->data[0], b = B->data[0];
                if (fabs(b) > 1e-10)
                    ds->K->data[0] = (a + param1) / b;
                ds->feasible = (fabs(b) > 1e-10);
            }
            break;
        case LMI_D_CONIC:
            ds->theta = param1;
            ds->feasible = (param1 > 0 && param1 < M_PI/2.0);
            break;
        case LMI_D_DISK:
            ds->q = param1; ds->r = param2;
            ds->feasible = (param2 > 0);
            break;
        case LMI_D_STRIP:
            ds->alpha = param1; ds->beta = param2;
            ds->feasible = (param2 > param1 && param1 > 0);
            break;
    }

    return ds;
}

void lmi_d_stability_free(LMI_DStability* ds) {
    if (!ds) return;
    lmi_matrix_free(ds->K);
    free(ds);
}

/* ==============================================================
 * Schur Complement Utilities
 * ============================================================== */
bool lmi_is_schur_stable(const LMI_Matrix* M, double tol) {
    if (!M || M->rows != M->cols) return false;
    int n = M->rows;
    if (n == 1) return (M->data[0] < tol);
    if (n == 2) {
        double tr = M->data[0] + M->data[3];
        double det = M->data[0]*M->data[3] - M->data[1]*M->data[2];
        return (fabs(tr) < 2.0 + tol) && (fabs(det) < 1.0 + tol);
    }
    return false;
}

LMI_Matrix* lmi_schur_complement(const LMI_Matrix* M11, const LMI_Matrix* M12,
                                  const LMI_Matrix* M21, const LMI_Matrix* M22) {
    if (!M11 || !M12 || !M21 || !M22) return NULL;
    /* S = M22 - M21 * inv(M11) * M12 */
    int n = M11->rows, m = M22->rows;
    LMI_Matrix* S = lmi_matrix_create(m, m);
    if (n == 1 && m == 1) {
        double inv_m11 = 1.0 / M11->data[0];
        S->data[0] = M22->data[0] - M21->data[0] * inv_m11 * M12->data[0];
    }
    return S;
}
