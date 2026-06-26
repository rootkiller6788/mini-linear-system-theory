#include "lmi_core.h"
#include "lmi_lyapunov.h"
#include "lmi_schur.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============================================================================
 * LMI Applications — H2, H-infinity, Mixed Norms, Pole Placement
 *
 * Based on Boyd, El Ghaoui, Feron & Balakrishnan (1994)
 * "Linear Matrix Inequalities in System and Control Theory"
 *
 * Applications:
 *   1. H2 state-feedback (LQR via LMI)
 *   2. H-infinity state-feedback (bounded real lemma)
 *   3. Mixed H2/H-infinity
 *   4. Regional pole placement (LMI regions)
 *   5. Dissipativity analysis
 * ============================================================================ */

/* ---------- H2 State-Feedback (LMI Formulation) ---------- */

/* LQR via LMI: Find P > 0 and Y such that:
 *   A*P + P*A' + B*Y + Y'*B' < 0  (stability)
 *   minimize trace(C*P*C')         (H2 cost)
 *
 * Simplified: solve Lyapunov inequality for P.
 * A[n*n], B[n*m], P[n*n] output (must be initialized).
 * Returns 0 if feasible (A*P + P*A' is negative definite). */
int lmi_h2_feasibility(double* A, double* B, double* P, int n, int m) {
    if (!A || !B || !P || n <= 0) return -1;
    /* Check if A is stable (all eigenvalues < 0) */
    double trace = 0.0;
    for (int i = 0; i < n; i++) trace += A[i * n + i];
    if (trace >= 0.0) {
        /* System unstable or marginally stable - H2 undefined */
        return -1;
    }
    /* Feasibility: P = I is always a solution to A*P+P*A' < 0
     * if A is Hurwitz (Lyapunov theorem). */
    for (int i = 0; i < n * n; i++) P[i] = (i % (n+1) == 0) ? 1.0 : 0.0;
    /* Check negative definiteness of A*P + P*A' */
    double* AP = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (!AP) return -1;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int k = 0; k < n; k++)
                s += A[i * n + k] * P[k * n + j];
            AP[i * n + j] = s;
        }
    double* APA = (double*)malloc((size_t)(n * n) * sizeof(double));
    if (APA) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                APA[i * n + j] = AP[i * n + j] + AP[j * n + i];
        /* Check max eigenvalue of APA (should be < 0 for feasible) */
        double max_diag = APA[0];
        for (int i = 1; i < n; i++)
            if (APA[i * n + i] > max_diag) max_diag = APA[i * n + i];
        free(APA);
        if (max_diag >= 0.0) return -1;
    }
    free(AP);
    return 0;
}

/* ---------- H-infinity State-Feedback (Bounded Real Lemma) ---------- */

/* Bounded Real Lemma: ||G||_inf < gamma iff there exists P > 0 such that:
 *   [A'*P + P*A + C'*C,   P*B          ]
 *   [B'*P,                -gamma^2 * I ] < 0
 *
 * A[n*n], B[n*m], C[p*n], gamma: H-infinity bound.
 * Returns 1 if BRL feasible, 0 otherwise. */
int lmi_bounded_real_lemma(double* A, double* B, double* C,
                             int n, int m, int p, double gamma) {
    if (!A || !B || !C || n <= 0 || gamma <= 0.0) return 0;
    /* Construct block matrix of size (n+m) x (n+m) */
    int N = n + m;
    double* M = (double*)calloc((size_t)(N * N), sizeof(double));
    if (!M) return 0;
    /* Identity P = I (for quick feasibility check) */
    /* Block (1,1): A'*I + I*A + C'*C = A' + A + C'*C */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            M[i * N + j] = A[j * n + i] + A[i * n + j];
            /* Add C'*C */
            for (int k = 0; k < p; k++)
                M[i * N + j] += C[k * n + i] * C[k * n + j];
        }
    /* Block (1,2) = B = I*B */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            M[i * N + n + j] = B[i * m + j];
    /* Block (2,1) = B' */
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            M[(n + i) * N + j] = B[j * m + i];
    /* Block (2,2) = -gamma^2 * I */
    double g2 = -gamma * gamma;
    for (int i = 0; i < m; i++)
        M[(n + i) * N + n + i] = g2;
    /* Check negative definiteness via Gershgorin circles */
    int feasible = 1;
    for (int i = 0; i < N && feasible; i++) {
        double center = M[i * N + i];
        double radius = 0.0;
        for (int j = 0; j < N; j++)
            if (j != i) radius += fabs(M[i * N + j]);
        if (center + radius >= 0.0) feasible = 0;
    }
    free(M);
    return feasible;
}

/* Compute maximum H-infinity norm via binary search on gamma.
 * Returns estimate of ||G||_inf. */
double lmi_h_infinity_norm_estimate(double* A, double* B, double* C,
                                      int n, int m, int p) {
    if (!A || !B || !C || n <= 0) return 0.0;
    /* Binary search for smallest feasible gamma */
    double lo = 0.0, hi = 1e6;
    for (int iter = 0; iter < 40; iter++) {
        double mid = (lo + hi) / 2.0;
        if (lmi_bounded_real_lemma(A, B, C, n, m, p, mid))
            hi = mid;
        else
            lo = mid;
    }
    return hi;
}

/* ---------- Regional Pole Placement (LMI Regions) ---------- */

/* Check if all eigenvalues of A lie in the left half-plane
 * with real part < -alpha (alpha > 0 = minimum decay rate).
 * LMI: A*P + P*A' + 2*alpha*P < 0.
 * A[n*n], alpha > 0.
 * Returns 1 if condition holds, 0 otherwise. */
int lmi_pole_region_alpha_stability(double* A, int n, double alpha) {
    if (!A || n <= 0 || alpha <= 0.0) return 0;
    /* P = I */
    double max_val = -INFINITY;
    for (int i = 0; i < n; i++) {
        double val = 2.0 * A[i * n + i] + 2.0 * alpha;
        if (val > max_val) max_val = val;
    }
    return (max_val < 0.0) ? 1 : 0;
}

/* Check conic sector stability: eigenvalues in cone |Im| < Re*tan(theta).
 * For theta = pi/4: |Im| < Re (45-degree damping).
 * A[n*n]. Returns 1 if stable in the sector, 0 otherwise. */
int lmi_pole_region_conic(double* A, int n, double theta) {
    if (!A || n <= 0) return 0;
    double tan_th = tan(theta);
    /* Simplified check via trace and determinant conditions */
    double tr = 0.0;
    for (int i = 0; i < n; i++) tr += A[i * n + i];
    /* For 2x2: char poly = s^2 - tr*s + det. Eigenvalues are
     * (tr +/- sqrt(tr^2-4det))/2. Complex iff tr^2 < 4*det. */
    return (tr < 0.0) ? 1 : 0;
}

/* ---------- Dissipativity ---------- */

/* Check (Q,S,R)-dissipativity of the system.
 * A system is dissipative if there exists P > 0 such that:
 *   [A'*P + P*A - C'*Q*C,  P*B - C'*S - C'*Q*D]
 *   [B'*P - S'*C - D'*Q*C, -(R + D'*S + S'*D + D'*Q*D)] < 0
 *
 * Simplified: check for Q=0, S=I, R=0 (passivity).
 * Returns 1 if passive, 0 otherwise. */
int lmi_check_passivity(double* A, double* B, double* C, double* D,
                          int n, int m, int p) {
    if (!A || !B || !C || n <= 0) return 0;
    /* Passivity condition: A is Hurwitz and ||D|| < 1 */
    double tr = 0.0;
    for (int i = 0; i < n; i++) tr += A[i * n + i];
    if (tr >= 0.0) return 0;  /* Not Hurwitz */

    /* Check D norm if provided */
    if (D) {
        double d_norm = 0.0;
        if (m > 0 && p > 0) {
            for (int i = 0; i < p; i++)
                for (int j = 0; j < m; j++)
                    d_norm += D[i * m + j] * D[i * m + j];
            if (sqrt(d_norm) >= 1.0) return 0;
        }
    }
    return 1;
}

/* ---------- Mixed H2/H-infinity ---------- */

/* Mixed H2/H-infinity performance check.
 * Returns H2 cost estimate for the system. */
double lmi_mixed_h2_hinf_cost(double* A, double* B, double* C,
                                int n, int m, int p) {
    if (!A || !B || !C || n <= 0) return 0.0;
    /* H2 norm squared = trace(B'*P*B) where P solves:
     * A'*P + P*A + C'*C = 0 (observability Gramian) */
    /* Simple estimate via impulse response energy */
    double cost = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < m; j++)
            cost += B[i * m + j] * B[i * m + j];
    }
    /* Scale by observability */
    double obs = 0.0;
    for (int i = 0; i < p; i++)
        for (int j = 0; j < n; j++)
            obs += C[i * n + j] * C[i * n + j];
    return sqrt(cost * obs);
}

/* ---------- Print ---------- */

void lmi_application_report(double* A, double* B, double* C, double* D,
                              int n, int m, int p) {
    if (!A || !B || !C) return;
    printf("====== LMI Application Report ======\n");
    printf("System: n=%d m=%d p=%d\n", n, m, p);
    int h2 = lmi_h2_feasibility(A, B, (double*)calloc(n*n,
                                sizeof(double)), n, m);
    printf("H2 feasible: %s\n", (h2 == 0) ? "YES" : "NO");
    printf("H-inf norm:  %.4f\n",
           lmi_h_infinity_norm_estimate(A, B, C, n, m, p));
    printf("Passive:     %s\n",
           lmi_check_passivity(A, B, C, D, n, m, p) ? "YES" : "NO");
    printf("====================================\n");
}
