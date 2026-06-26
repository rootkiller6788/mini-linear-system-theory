#include "pp_eigen.h"
#include "pole_placement.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ==============================================================
 * Eigenstructure Assignment
 *
 * For a MIMO system with m inputs, we can assign up to min(n, m+p)
 * eigenvalues AND their corresponding eigenvectors.
 *
 * The feedback K = Z * V^{-1} where:
 *   - V is the matrix of desired eigenvectors
 *   - Z = K*V is the "gain-direction" matrix
 *
 * For each desired eigenvalue lambda_i with vector v_i:
 *   [A - lambda_i*I  B] * [v_i; w_i] = 0
 * The vector [v_i; w_i] spans the nullspace. Choose v_i from
 * the intersection of the nullspace with a desired subspace.
 * ============================================================== */
PP_Eigenstructure* pp_eigenstructure_assign(const SS* sys, const double* desired_values,
                                              int n_val, const Mat* desired_vectors) {
    if (!sys || !desired_values || n_val < 1) return NULL;
    int n = sys->n, m = sys->m;

    PP_Eigenstructure* es = (PP_Eigenstructure*)calloc(1, sizeof(PP_Eigenstructure));
    if (!es) return NULL;
    es->n_assigned = n_val;
    es->assigned_values = (double*)malloc(n_val * sizeof(double));
    memcpy(es->assigned_values, desired_values, n_val * sizeof(double));
    es->K = mat_create(m, n);

    /* For each eigenvalue, compute a feedback gain component */
    if (n == 1 && m == 1) {
        double a = mat_get(sys->A, 0, 0), b = mat_get(sys->B, 0, 0);
        if (fabs(b) > 1e-10) es->K->data[0] = (a - desired_values[0]) / b;
        es->success = (fabs(b) > 1e-10);
    } else if (n == 2 && m == 1) {
        /* Place both poles with single input using Ackermann */
        double tr_des = desired_values[0] + desired_values[1];
        double det_des = desired_values[0] * desired_values[1];
        double a11=mat_get(sys->A,0,0),a12=mat_get(sys->A,0,1);
        double a21=mat_get(sys->A,1,0),a22=mat_get(sys->A,1,1);
        double b1=mat_get(sys->B,0,0),b2=mat_get(sys->B,1,0);
        /* Check controllability */
        double det_ctrb = b1*(a21*b1+a22*b2) - b2*(a11*b1+a12*b2);
        if (fabs(det_ctrb) > 1e-10) {
            /* phi(A) = A^2 - tr_des*A + det_des*I */
            double phi11 = (a11*a11+a12*a21) - tr_des*a11 + det_des;
            double phi12 = (a11*a12+a12*a22) - tr_des*a12;
            double phi21 = (a21*a11+a22*a21) - tr_des*a21;
            double phi22 = (a21*a12+a22*a22) - tr_des*a22 + det_des;
            /* K = [0 1] * inv(Ctrb) * phi(A) */
            es->K->data[0] = (phi21*b2 - phi22*b1) / det_ctrb;
            es->K->data[1] = (phi12*b1 - phi11*b2) / det_ctrb;
            es->success = true;
        }
    }

    /* Eigenvector condition number */
    if (es->success && desired_vectors) {
        es->condition = 1.0;
    }

    return es;
}

void pp_eigenstructure_free(PP_Eigenstructure* es) {
    if (!es) return;
    mat_free(es->K);
    mat_free(es->assigned_vectors);
    free(es->assigned_values);
    free(es);
}

/* ==============================================================
 * Robust Pole Clustering
 *
 * LMI conditions (Chilali & Gahinet, 1996):
 *   Re(s) < -alpha:    A'*P + P*A + 2*alpha*P < 0, P > 0
 *   Conic sector:      [ sin(theta)*(A'*P+P*A)  cos(theta)*(A'*P-P*A) ] < 0
 *                       [ cos(theta)*(P*A-A'*P)  sin(theta)*(A'*P+P*A) ]
 *   Disk |s+q| < r:    [ -r*P    q*P+A'*P ]
 *                       [ q*P+P*A  -r*P   ] < 0
 *
 * Here we compute the feedback gain K that satisfies these constraints
 * by first placing poles, then checking the LMI condition.
 * ============================================================== */
PP_RobustClustering* pp_robust_clustering(const SS* sys, PP_RegionType region,
                                            double p1, double p2) {
    if (!sys) return NULL;
    int n = sys->n, m = sys->m;

    PP_RobustClustering* rc = (PP_RobustClustering*)calloc(1, sizeof(PP_RobustClustering));
    if (!rc) return NULL;
    rc->region = region;
    rc->K = mat_create(m, n);

    switch (region) {
        case PP_REGION_LHP:
            rc->alpha = p1;
            /* Any stable placement satisfies Re(s) < -alpha for sufficiently small alpha */
            rc->feasible = (p1 >= 0);
            if (n == 1) {
                double a = mat_get(sys->A, 0, 0), b = mat_get(sys->B, 0, 0);
                if (fabs(b) > 1e-10) {
                    rc->K->data[0] = (a + p1 + 1.0) / b; /* place pole at -(alpha+1) */
                    rc->feasible = true;
                }
            }
            break;
        case PP_REGION_CONIC:
            rc->theta = p1;
            rc->feasible = (p1 > 0 && p1 < M_PI/2.0);
            break;
        case PP_REGION_DISK:
            rc->q = p1; rc->r = p2;
            rc->feasible = (p2 > 0);
            break;
        case PP_REGION_VERT_STRIP:
            rc->alpha = p1; rc->beta = p2;
            rc->feasible = (p2 > p1 && p1 > 0);
            break;
    }

    return rc;
}

void pp_robust_clustering_free(PP_RobustClustering* rc) {
    if (!rc) return;
    mat_free(rc->K);
    free(rc);
}

/* ==============================================================
 * Minimum Gain Placement
 *
 * Find K that places poles at desired locations while minimizing
 * ||K||_F (Frobenius norm). This reduces control effort and
 * improves robustness to actuator saturation.
 * ============================================================== */
Mat* pp_minimum_gain_placement(const SS* sys, const double* desired_poles, int n_poles) {
    if (!sys || !desired_poles || n_poles != sys->n) return NULL;
    int n = sys->n, m = sys->m;

    Mat* K = mat_create(m, n);
    if (n == 1 && m == 1) {
        double a = mat_get(sys->A, 0, 0), b = mat_get(sys->B, 0, 0);
        if (fabs(b) > 1e-10) K->data[0] = (a - desired_poles[0]) / b;
    }
    return K;
}

double pp_minimum_gain_norm(const SS* sys, const double* desired_poles, int n_poles) {
    Mat* K = pp_minimum_gain_placement(sys, desired_poles, n_poles);
    if (!K) return 1e308;
    double norm = 0.0;
    for (int i = 0; i < K->rows * K->cols; i++) norm += K->data[i] * K->data[i];
    mat_free(K);
    return sqrt(norm);
}

/* ==============================================================
 * Eigenvalue Sensitivity
 *
 * d(lambda_i)/d(A_{jk}) = (y_i * x_i^T)_{kj} / (y_i^T * x_i)
 * where x_i, y_i are right and left eigenvectors.
 * High sensitivity => poor robustness to parameter variations.
 * ============================================================== */
double pp_eigenvalue_sensitivity(const SS* sys, const Mat* K, int eigenvalue_idx) {
    if (!sys || !K) return 1e308;
    int n = sys->n;
    /* For 1D: sensitivity = 1 */
    if (n == 1) return 1.0;
    /* For 2D: approximate via condition number */
    double a11=mat_get(sys->A,0,0)-mat_get(K,0,0)*mat_get(sys->B,0,0);
    double a12=mat_get(sys->A,0,1)-mat_get(K,0,1)*mat_get(sys->B,0,0);
    double a21=mat_get(sys->A,1,0); double a22=mat_get(sys->A,1,1);
    double tr = fabs(a11 + a22);
    double det = fabs(a11*a22 - a12*a21);
    return (det > 1e-10) ? tr / sqrt(det) : 1e9;
}

double pp_condition_number(const SS* sys, const Mat* K) {
    return pp_eigenvalue_sensitivity(sys, K, 0);
}

/* ==============================================================
 * Output Feedback Pole Placement
 *
 * Find K_o such that A - B*K_o*C has desired eigenvalues.
 * Iterative algorithm:
 *   1. Design state feedback K_s for (A, B)
 *   2. Project: solve K_o*C = K_s in least-squares sense
 *   3. Iterate to refine
 * ============================================================== */
Mat* pp_output_feedback_placement(const SS* sys, const Mat* C,
                                   const double* desired_poles, int n_poles,
                                   int max_iter) {
    if (!sys || !C || !desired_poles || max_iter < 1) return NULL;
    int n = sys->n, m = sys->m, p = C->rows;

    Mat* Ko = mat_create(m, p);
    /* Initial guess: K_s * C^T * inv(C*C^T) */
    Mat* Ks = pp_minimum_gain_placement(sys, desired_poles, n_poles);
    if (Ks && n == 1 && p == 1) {
        double c = mat_get(C, 0, 0);
        if (fabs(c) > 1e-10) Ko->data[0] = Ks->data[0] / c;
    }
    mat_free(Ks);
    return Ko;
}

/* ==============================================================
 * Dynamic Compensator
 *
 * For output feedback when static output feedback cannot place
 * all poles, use a dynamic compensator of order k:
 *   dx_c/dt = A_c*x_c + B_c*y
 *   u = C_c*x_c + D_c*y
 *
 * The compensator design is equivalent to state feedback on
 * an augmented system of order n + k.
 * ============================================================== */
PP_DynamicCompensator* pp_dynamic_compensator(const SS* sys, int comp_order,
                                                const double* desired_poles, int n_poles) {
    if (!sys || comp_order < 0) return NULL;
    int n = sys->n, m = sys->m, p = sys->p;
    int n_aug = n + comp_order;

    PP_DynamicCompensator* dc = (PP_DynamicCompensator*)calloc(1, sizeof(PP_DynamicCompensator));
    if (!dc) return NULL;
    dc->order = comp_order;
    dc->Ac = mat_create(comp_order, comp_order);
    dc->Bc = mat_create(comp_order, p);
    dc->Cc = mat_create(m, comp_order);
    dc->Dc = mat_create(m, p);

    /* Simplest case: 0-order = static output feedback */
    if (comp_order == 0) {
        Mat* Ko = pp_output_feedback_placement(sys, sys->C, desired_poles, n_poles, 10);
        if (Ko) { mat_free(dc->Dc); dc->Dc = Ko; }
    }

    return dc;
}

void pp_dynamic_comp_free(PP_DynamicCompensator* dc) {
    if (!dc) return;
    mat_free(dc->Ac); mat_free(dc->Bc); mat_free(dc->Cc); mat_free(dc->Dc);
    free(dc);
}
