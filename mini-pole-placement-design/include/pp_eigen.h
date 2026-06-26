#ifndef PP_EIGEN_H
#define PP_EIGEN_H

#include "state_space_core.h"
#include <stdbool.h>

/* ==============================================================
 * pp_eigen.h - Eigenstructure Assignment & Robust Pole Clustering
 *
 * Eigenstructure assignment:
 *   Beyond eigenvalue placement, assigns eigenvectors to shape
 *   the transient response. For MIMO systems with m inputs,
 *   min(n, m+p) eigenvalues and their eigenvectors can be assigned.
 *
 * Robust pole clustering (LMI regions):
 *   Places closed-loop poles in specified LMI regions of the
 *   complex plane for guaranteed damping, settling time, etc.
 *
 * Minimum-gain pole placement:
 *   Finds state feedback K that places poles and minimizes ||K||.
 *
 * References:
 *   Kautsky, Nichols & Van Dooren (1985) "Robust pole assignment
 *     in linear state feedback"
 *   Chilali & Gahinet (1996) "H-infinity design with pole
 *     placement constraints: an LMI approach"
 *   Tits & Yang (1996) "Globally convergent algorithms for robust
 *     pole assignment by state feedback"
 * ============================================================== */

/* --- Eigenstructure assignment --- */
typedef struct {
    Mat* K;                  /* feedback gain */
    double* assigned_values; /* assigned eigenvalues */
    Mat* assigned_vectors;   /* assigned eigenvectors */
    int n_assigned;
    double condition;        /* eigenvector condition number */
    bool success;
} PP_Eigenstructure;

/* --- Robust pole clustering --- */
typedef enum {
    PP_REGION_LHP = 0,       /* Re(s) < -alpha */
    PP_REGION_CONIC = 1,     /* damping >= cos(theta) */
    PP_REGION_DISK = 2,      /* |s + q| < r */
    PP_REGION_VERT_STRIP = 3 /* -beta < Re(s) < -alpha */
} PP_RegionType;

typedef struct {
    Mat* K;
    PP_RegionType region;
    double alpha, beta, theta, q, r;
    bool feasible;
} PP_RobustClustering;

/* --- Eigenstructure assignment --- */
PP_Eigenstructure* pp_eigenstructure_assign(const SS* sys, const double* desired_values,
                                              int n_val, const Mat* desired_vectors);
void pp_eigenstructure_free(PP_Eigenstructure* es);

/* --- Robust pole clustering --- */
PP_RobustClustering* pp_robust_clustering(const SS* sys, PP_RegionType region,
                                            double p1, double p2);
void pp_robust_clustering_free(PP_RobustClustering* rc);

/* --- Minimum gain placement --- */
Mat* pp_minimum_gain_placement(const SS* sys, const double* desired_poles, int n_poles);
double pp_minimum_gain_norm(const SS* sys, const double* desired_poles, int n_poles);

/* --- Eigenvalue sensitivity --- */
double pp_eigenvalue_sensitivity(const SS* sys, const Mat* K, int eigenvalue_idx);
double pp_condition_number(const SS* sys, const Mat* K);

/* --- Output feedback pole placement --- */
Mat* pp_output_feedback_placement(const SS* sys, const Mat* C,
                                   const double* desired_poles, int n_poles,
                                   int max_iter);

/* --- Dynamic compensator --- */
typedef struct {
    Mat* Ac; Mat* Bc; Mat* Cc; Mat* Dc;
    int order;
} PP_DynamicCompensator;

PP_DynamicCompensator* pp_dynamic_compensator(const SS* sys, int comp_order,
                                                const double* desired_poles, int n_poles);
void pp_dynamic_comp_free(PP_DynamicCompensator* dc);

#endif
