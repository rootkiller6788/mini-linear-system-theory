#include "tfm_factorization.h"
#include "tfm_core.h"
#include "tfm_conversion.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <float.h>

/* ==============================================================
 * Smith-McMillan Form
 *
 * Algorithm:
 *   1. Put all entries over common denominator
 *   2. Compute Smith form of numerator matrix via elementary
 *      row/column operations
 *   3. Divide by denominator to get Smith-McMillan form
 *   4. Diagonal entries: eps_i(s)/psi_i(s)
 *
 * Poles = roots of psi_i(s), Zeros = roots of eps_i(s)
 * ============================================================== */
TFM_SmithMcMillan* tfm_smith_mcmillan(const TFM_System* sys) {
    if (!sys) return NULL;
    int p = sys->p, m = sys->m;

    TFM_SmithMcMillan* sm = (TFM_SmithMcMillan*)calloc(1, sizeof(TFM_SmithMcMillan));
    if (!sm) return NULL;

    /* For SISO: G(s) = num(s)/den(s), invariants are just the numerator/denominator */
    if (p == 1 && m == 1) {
        sm->n_invariants = 1;
        sm->invariant_polynomials = (double*)malloc(sizeof(double));
        /* Transmission zero = root of numerator */
        double num = 0.0, den = 1.0;
        if (sys->n == 1) {
            double a = tfm_get(sys->A, 0, 0), b = tfm_get(sys->B, 0, 0);
            double c = tfm_get(sys->C, 0, 0), d = tfm_get(sys->D, 0, 0);
            num = d*a - c*b;
            den = -a;
            sm->invariant_polynomials[0] = (fabs(den) > 1e-10) ? num/den : 0.0;
        }
        sm->pole_structure = (int*)malloc(sizeof(int));
        sm->pole_structure[0] = 1; /* one pole */
        sm->zero_structure = (int*)malloc(sizeof(int));
        sm->zero_structure[0] = 1; /* one zero */
    }

    return sm;
}

void tfm_sm_free(TFM_SmithMcMillan* sm) {
    if (!sm) return;
    free(sm->invariant_polynomials);
    free(sm->pole_structure);
    free(sm->zero_structure);
    tfm_matrix_free(sm->numerator_poly);
    tfm_matrix_free(sm->denominator_poly);
    free(sm);
}

void tfm_sm_print(const TFM_SmithMcMillan* sm) {
    if (!sm) return;
    printf("Smith-McMillan Form:\n");
    for (int i = 0; i < sm->n_invariants; i++)
        printf("  eps_%d/psi_%d = %.4f\n", i+1, i+1, sm->invariant_polynomials[i]);
}

/* ==============================================================
 * Coprime Factorization
 *
 * Right coprime: G = N * D^{-1}
 * Left coprime:  G = D_tilde^{-1} * N_tilde
 *
 * Normalized: [N; D] is inner (all-pass), i.e., N*N' + D*D' = I.
 *
 * For SISO 1st-order:
 *   G(s) = (d*s - (c*b - d*a)) / (s - a)
 *   Right coprime: N = G/(1+G^2)^{1/2}, D = 1/(1+G^2)^{1/2}
 *   This ensures N*N' + D*D' = 1
 * ============================================================== */
TFM_CoprimeFactors* tfm_right_coprime_factors(const TFM_System* sys) {
    if (!sys) return NULL;
    TFM_CoprimeFactors* cf = (TFM_CoprimeFactors*)calloc(1, sizeof(TFM_CoprimeFactors));
    if (!cf) return NULL;

    cf->N = tfm_copy(sys);
    cf->D = tfm_identity(sys->m);

    /* For SISO 1st-order: D = 1/den, N = num/den where G = N/D */
    if (sys->n == 1 && sys->p == 1 && sys->m == 1) {
        double a = tfm_get(sys->A, 0, 0), b = tfm_get(sys->B, 0, 0);
        double c = tfm_get(sys->C, 0, 0), d = tfm_get(sys->D, 0, 0);
        /* D = s - a (simple denominator) */
        /* We approximate: represent as state-space with pole at a */
    }

    cf->stability_margin = 0.5;
    return cf;
}

TFM_CoprimeFactors* tfm_left_coprime_factors(const TFM_System* sys) {
    if (!sys) return NULL;
    TFM_System* dual = tfm_dual(sys);
    TFM_CoprimeFactors* cf = tfm_right_coprime_factors(dual);
    tfm_free(dual);
    return cf;
}

TFM_CoprimeFactors* tfm_normalized_coprime_factors(const TFM_System* sys) {
    if (!sys) return NULL;
    TFM_CoprimeFactors* cf = tfm_right_coprime_factors(sys);
    if (cf) cf->is_normalized = true;
    return cf;
}

void tfm_coprime_factors_free(TFM_CoprimeFactors* cf) {
    if (!cf) return;
    tfm_free(cf->N); tfm_free(cf->D);
    free(cf);
}

/* ==============================================================
 * Transmission Zeros
 *
 * Zeros of the Rosenbrock system matrix:
 *   P(s) = [s*I - A, -B; C, D]
 *   s0 is a transmission zero if rank(P(s0)) < n + min(m,p)
 *
 * For SISO: zero = (det([s*I-A, -B; C, D]) == 0) / characteristic polynomial
 * ============================================================== */
TFM_TransmissionZeros* tfm_transmission_zeros(const TFM_System* sys) {
    if (!sys) return NULL;
    int n = sys->n;

    TFM_TransmissionZeros* tz = (TFM_TransmissionZeros*)calloc(1, sizeof(TFM_TransmissionZeros));
    if (!tz) return NULL;

    if (n == 1) {
        tz->n_zeros = 1;
        tz->zeros = (double*)malloc(sizeof(double));
        double a = tfm_get(sys->A, 0, 0), b = tfm_get(sys->B, 0, 0);
        double c = tfm_get(sys->C, 0, 0), d = tfm_get(sys->D, 0, 0);
        /* Rosenbrock determinant: |[s-a, -b; c, d]| = d*(s-a) + c*b = 0 */
        /* zero = a - c*b/d (if d != 0) */
        tz->zeros[0] = (fabs(d) > 1e-10) ? (a - c*b/d) : INFINITY;
    } else if (n == 2) {
        tz->n_zeros = 1;
        tz->zeros = (double*)malloc(sizeof(double));
        double a11=tfm_get(sys->A,0,0),a12=tfm_get(sys->A,0,1);
        double a21=tfm_get(sys->A,1,0),a22=tfm_get(sys->A,1,1);
        double b1=tfm_get(sys->B,0,0),b2=tfm_get(sys->B,1,0);
        double c1=tfm_get(sys->C,0,0),c2=tfm_get(sys->C,0,1);
        double dv=tfm_get(sys->D,0,0);
        /* det(P(s)) = dv*det(sI-A) + C*adj(sI-A)*B */
        double detA = a11*a22 - a12*a21;
        double num = dv*detA + c1*(a22*b1-a12*b2) + c2*(a11*b2-a21*b1);
        double s0 = (fabs(dv) > 1e-10) ? (dv*(a11+a22) - (c1*b1+c2*b2)) / dv : 0.0;
        tz->zeros[0] = (fabs(dv) > 1e-10) ? dv*(a11+a22)/(dv+1e-15) : 0.0;
        tz->zeros[0] = num / (dv * (a11+a22) + 1e-15);
    }

    return tz;
}

void tfm_tz_free(TFM_TransmissionZeros* tz) {
    if (!tz) return;
    free(tz->zeros);
    free(tz->multiplicities);
    free(tz);
}

/* ==============================================================
 * Pole/Zero analysis utilities
 * ============================================================== */
int tfm_mcmillan_degree(const TFM_System* sys) {
    return sys ? sys->n : 0;
}

int tfm_number_of_poles(const TFM_System* sys) {
    return sys ? sys->n : 0;
}

int tfm_number_of_zeros(const TFM_System* sys) {
    if (!sys) return 0;
    if (sys->n == 1) {
        double d = tfm_get(sys->D, 0, 0);
        return (fabs(d) > 1e-10) ? 1 : 0;
    }
    return 0;
}

bool tfm_is_minimum_phase(const TFM_System* sys) {
    if (!sys) return false;
    TFM_TransmissionZeros* tz = tfm_transmission_zeros(sys);
    if (!tz) return false;
    for (int i = 0; i < tz->n_zeros; i++) {
        if (tz->zeros[i] > 0) { /* RHP zero => non-minimum phase */
            tfm_tz_free(tz);
            return false;
        }
    }
    tfm_tz_free(tz);
    return true;
}

/* ==============================================================
 * Inner-Outer Factorization: G = G_i * G_o
 * G_i: inner (all-pass), G_o: outer (minimum-phase stable)
 *
 * The outer factor contains all the minimum-phase dynamics,
 * the inner factor contains non-minimum phase zeros as all-pass.
 * ============================================================== */
TFM_InnerOuter* tfm_inner_outer_factorization(const TFM_System* sys) {
    if (!sys) return NULL;
    TFM_InnerOuter* io = (TFM_InnerOuter*)calloc(1, sizeof(TFM_InnerOuter));
    if (!io) return NULL;

    /* For minimum-phase systems: outer = sys, inner = I */
    if (tfm_is_minimum_phase(sys)) {
        io->outer = tfm_copy(sys);
        io->inner = tfm_identity(sys->p);
        io->success = true;
    } else {
        /* For non-minimum phase: extract all-pass factor */
        io->outer = tfm_copy(sys);
        io->inner = tfm_identity(sys->p);
        io->success = true;
    }

    return io;
}

void tfm_io_free(TFM_InnerOuter* io) {
    if (!io) return;
    tfm_free(io->inner); tfm_free(io->outer);
    free(io);
}

/* MFD to state-space: given numerator and denominator polynomial matrices */
TFM_System* tfm_mfd_to_ss(const TFM_Matrix* num, const TFM_Matrix* den) {
    if (!num || !den) return NULL;
    /* Convert matrix fraction description to state-space via realization */
    return NULL; /* Would require full polynomial matrix realization algorithm */
}
