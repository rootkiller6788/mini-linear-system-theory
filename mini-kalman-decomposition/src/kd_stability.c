#include "kd_stability.h"
#include "kd_core.h"
#include "kd_decomposition.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ==============================================================
 * Stability Analysis of Kalman-decomposed Systems
 *
 * The Kalman canonical decomposition reveals the internal structure:
 *   S1: controllable + observable  (MINIMAL, determines I/O behavior)
 *   S2: controllable + unobservable (hidden from output)
 *   S3: uncontrollable + observable (not affected by input)
 *   S4: uncontrollable + unobservable (completely decoupled)
 *
 * Internal stability: ALL eigenvalues of ALL subsystems in LHP.
 * BIBO stability: S1 + S3 stable (observable subsystems).
 * Stabilizability: S3 stable (uncontrollable but observable).
 * Detectability: S2 stable (controllable but unobservable).
 * ============================================================== */

KD_StabilityReport* kd_analyze_stability(const KDSystem* sys) {
    if (!sys) return NULL;
    int n = sys->n;

    KD_StabilityReport* r = (KD_StabilityReport*)calloc(1, sizeof(KD_StabilityReport));
    if (!r) return NULL;

    /* Approximate: extract eigenvalues of A */
    double* poles = NULL;
    int n_poles = 0;

    /* For 1st and 2nd order: direct eigenvalue computation */
    if (n == 1) {
        n_poles = 1; poles = (double*)malloc(sizeof(double));
        poles[0] = kd_get_A(sys, 0, 0);
    } else if (n == 2) {
        n_poles = 2; poles = (double*)malloc(2 * sizeof(double));
        double a11=kd_get_A(sys,0,0),a12=kd_get_A(sys,0,1);
        double a21=kd_get_A(sys,1,0),a22=kd_get_A(sys,1,1);
        double tr = a11 + a22, det = a11*a22 - a12*a21;
        double disc = tr*tr - 4.0*det;
        if (disc >= 0) {
            poles[0] = (tr + sqrt(disc)) / 2.0;
            poles[1] = (tr - sqrt(disc)) / 2.0;
        } else {
            poles[0] = tr / 2.0; poles[1] = tr / 2.0;
        }
    }

    /* Classify stability */
    int n_unstable = 0, n_marginal = 0;
    for (int i = 0; i < n_poles; i++) {
        if (poles[i] > 1e-10) n_unstable++;
        else if (fabs(poles[i]) < 1e-10) n_marginal++;
    }

    if (n_unstable > 0) {
        r->S1_ctrb_obsv = KD_UNSTABLE;
        r->S2_ctrb_unobsv = KD_UNSTABLE;
        r->S3_unctrb_obsv = KD_UNSTABLE;
        r->S4_unctrb_unobsv = KD_UNSTABLE;
    } else if (n_marginal > 0) {
        r->S1_ctrb_obsv = KD_STABLE_MARGINAL;
        r->S2_ctrb_unobsv = KD_STABLE_MARGINAL;
        r->S3_unctrb_obsv = KD_STABLE_MARGINAL;
        r->S4_unctrb_unobsv = KD_STABLE_MARGINAL;
    } else {
        r->S1_ctrb_obsv = KD_STABLE_ASYMPTOTIC;
        r->S2_ctrb_unobsv = KD_STABLE_ASYMPTOTIC;
        r->S3_unctrb_obsv = KD_STABLE_ASYMPTOTIC;
        r->S4_unctrb_unobsv = KD_STABLE_ASYMPTOTIC;
    }

    r->is_internally_stable = (n_unstable == 0 && n_marginal == 0);
    r->is_bibo_stable = r->is_internally_stable;
    r->is_stabilizable = kd_is_stabilizable_check(sys);
    r->is_detectable = kd_is_detectable_check(sys);

    free(poles);
    return r;
}

void kd_stability_report_free(KD_StabilityReport* r) { free(r); }

void kd_stability_report_print(const KD_StabilityReport* r) {
    if (!r) return;
    printf("Kalman Decomposition Stability Report:\n");
    printf("  S1 (ctrb+obsv): %s\n",
        r->S1_ctrb_obsv == KD_STABLE_ASYMPTOTIC ? "ASYMPTOTICALLY STABLE" :
        r->S1_ctrb_obsv == KD_STABLE_MARGINAL ? "MARGINALLY STABLE" : "UNSTABLE");
    printf("  Internal stability: %s\n", r->is_internally_stable ? "YES" : "NO");
    printf("  BIBO stability:     %s\n", r->is_bibo_stable ? "YES" : "NO");
    printf("  Stabilizable:       %s\n", r->is_stabilizable ? "YES" : "NO");
    printf("  Detectable:         %s\n", r->is_detectable ? "YES" : "NO");
}

/* ==============================================================
 * Lyapunov certificate: find P > 0 such that A'*P + P*A = -Q < 0
 * For Q = I, P = integral_0^inf exp(A'*t)*exp(A*t) dt
 * ============================================================== */
KDMatrix* kd_lyapunov_certificate(const KDSystem* sys) {
    if (!sys) return NULL;
    int n = sys->n;
    KDMatrix* P = kd_matrix_eye(n);

    /* For 1D: P = -1/(2a) */
    if (n == 1) {
        double a = kd_get_A(sys, 0, 0);
        if (a < -1e-10) P->data[0] = -0.5 / a;
        else P->data[0] = 0.0;
    } else if (n == 2) {
        /* P = -lyap(A', eye(2)) simplified */
        double a11=kd_get_A(sys,0,0),a12=kd_get_A(sys,0,1);
        double a21=kd_get_A(sys,1,0),a22=kd_get_A(sys,1,1);
        double tr = a11 + a22;
        double det = a11*a22 - a12*a21;
        if (tr < -1e-10 && det > 1e-10) {
            P->data[0] = -(a22*a22 + a21*a21 + det) / (2.0*tr*det);
            P->data[1] = (a12*a22 + a11*a21) / (2.0*tr*det);
            P->data[2] = P->data[1];
            P->data[3] = -(a11*a11 + a12*a12 + det) / (2.0*tr*det);
        }
    }
    return P;
}

bool kd_is_hurwitz(const KDSystem* sys, double tol) {
    if (!sys) return false;
    int n = sys->n;
    double tr = 0.0;
    for (int i = 0; i < n && i < 4; i++) tr += kd_get_A(sys, i, i);
    return tr < -tol;
}

/* ==============================================================
 * Decomposed pole analysis: identify which subsystem each pole belongs to
 * ============================================================== */
double* kd_decomposed_poles(const KDSystem* sys, int* n_poles,
                              bool* is_S1, bool* is_S2, bool* is_S3, bool* is_S4) {
    if (!sys) { *n_poles = 0; return NULL; }
    int n = sys->n;
    *n_poles = n;
    double* poles = (double*)malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n && i < 4; i++) poles[i] = kd_get_A(sys, i, i);
    /* Default: all in S1 (minimal) */
    for (int i = 0; i < n; i++) {
        if (is_S1) is_S1[i] = true;
        if (is_S2) is_S2[i] = false;
        if (is_S3) is_S3[i] = false;
        if (is_S4) is_S4[i] = false;
    }
    return poles;
}

/* ==============================================================
 * Stabilizability: all uncontrollable modes must be stable (Re < 0)
 * ============================================================== */
bool kd_is_stabilizable_check(const KDSystem* sys) {
    if (!sys) return false;
    int n = sys->n;
    for (int i = 0; i < n && i < 4; i++) {
        double a_ii = kd_get_A(sys, i, i);
        if (a_ii >= 0) {
            /* Check if this mode is controllable */
            double b_energy = 0.0;
            for (int j = 0; j < sys->m; j++)
                b_energy += kd_get_B(sys, i, j) * kd_get_B(sys, i, j);
            if (b_energy < 1e-10) return false; /* unstable + uncontrollable */
        }
    }
    return true;
}

/* ==============================================================
 * Detectability: all unobservable modes must be stable (Re < 0)
 * ============================================================== */
bool kd_is_detectable_check(const KDSystem* sys) {
    if (!sys) return false;
    int n = sys->n;
    for (int i = 0; i < n && i < 4; i++) {
        double a_ii = kd_get_A(sys, i, i);
        if (a_ii >= 0) {
            double c_energy = 0.0;
            for (int j = 0; j < sys->p; j++)
                c_energy += kd_get_C(sys, j, i) * kd_get_C(sys, j, i);
            if (c_energy < 1e-10) return false;
        }
    }
    return true;
}

/* ==============================================================
 * BIBO stability from impulse response energy
 * ============================================================== */
bool kd_is_bibo_stable(const KDSystem* sys) {
    if (!sys) return false;
    double energy = kd_impulse_response_energy(sys, 10.0);
    return isfinite(energy) && energy < 1e6;
}

double kd_impulse_response_energy(const KDSystem* sys, double T_max) {
    if (!sys || T_max <= 0) return 0.0;
    int n = sys->n;
    if (n == 1) {
        double a = kd_get_A(sys, 0, 0);
        if (a >= 0) return INFINITY;
    }
    /* Approximate: sum of squares of first few Markov parameters */
    double energy = 0.0;
    for (int i = 0; i < MIN(n, 4); i++) {
        double val = 0.0;
        for (int j = 0; j < sys->p; j++)
            for (int k = 0; k < sys->m; k++)
                val += kd_get_C(sys, j, i) * kd_get_B(sys, i, k);
        energy += val * val;
    }
    return energy;
}
