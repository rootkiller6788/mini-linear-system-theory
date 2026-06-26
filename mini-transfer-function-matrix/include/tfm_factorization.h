#ifndef TFM_FACTORIZATION_H
#define TFM_FACTORIZATION_H

#include "tfm_core.h"
#include <stdbool.h>

/* ==============================================================
 * tfm_factorization.h - Smith-McMillan Form & Coprime Factorization
 *
 * Smith-McMillan form:
 *   Every transfer function matrix G(s) can be factorized as
 *   G(s) = U(s) * M(s) * V(s) where M(s) = diag(eps_i/psi_i)
 *   and U, V are unimodular. eps_i, psi_i give poles and zeros.
 *
 * Coprime factorization:
 *   G = N*D^{-1} (right coprime) or G = D_tilde^{-1}*N_tilde (left)
 *   where N, D share no common zeros = have no RHP pole-zero
 *   cancellations. Essential for robust stability analysis.
 *
 * Transmission zeros:
 *   Zeros of G(s) = values s0 where G(s0) loses rank.
 *   Computed from the Rosenbrock system matrix:
 *   P(s) = [s*I - A, -B; C, D]
 *
 * References:
 *   Rosenbrock (1970) State-Space and Multivariable Theory
 *   Vidyasagar (1985) Control System Synthesis: A Factorization Approach
 *   Maciejowski (1989) Multivariable Feedback Design
 *   Skogestad & Postlethwaite (2005) Multivariable Feedback Control
 * ============================================================== */

/* --- Smith-McMillan form --- */
typedef struct {
    TFM_Matrix* numerator_poly;    /* polynomial entries */
    TFM_Matrix* denominator_poly;  /* polynomial entries */
    double* invariant_polynomials; /* Smith-McMillan invariants */
    int n_invariants;
    int* pole_structure;
    int* zero_structure;
} TFM_SmithMcMillan;

/* --- Coprime factorization --- */
typedef struct {
    TFM_System* N;            /* numerator (stable) */
    TFM_System* D;            /* denominator (stable, biproper) */
    bool is_normalized;
    double stability_margin;  /* ncf_gap = 1/||[N;D]||_H */
} TFM_CoprimeFactors;

/* --- Transmission zeros --- */
typedef struct {
    double* zeros;       /* complex zeros of Rosenbrock matrix */
    int n_zeros;
    int* multiplicities;
} TFM_TransmissionZeros;

/* --- Smith-McMillan form --- */
TFM_SmithMcMillan* tfm_smith_mcmillan(const TFM_System* sys);
void tfm_sm_free(TFM_SmithMcMillan* sm);
void tfm_sm_print(const TFM_SmithMcMillan* sm);

/* --- Coprime factorization --- */
TFM_CoprimeFactors* tfm_right_coprime_factors(const TFM_System* sys);
TFM_CoprimeFactors* tfm_left_coprime_factors(const TFM_System* sys);
TFM_CoprimeFactors* tfm_normalized_coprime_factors(const TFM_System* sys);
void tfm_coprime_factors_free(TFM_CoprimeFactors* cf);

/* --- Transmission zeros --- */
TFM_TransmissionZeros* tfm_transmission_zeros(const TFM_System* sys);
void tfm_tz_free(TFM_TransmissionZeros* tz);

/* --- Pole/zero analysis --- */
int tfm_mcmillan_degree(const TFM_System* sys);
int tfm_number_of_poles(const TFM_System* sys);
int tfm_number_of_zeros(const TFM_System* sys);
bool tfm_is_minimum_phase(const TFM_System* sys);

/* --- Matrix fraction description (MFD) --- */
TFM_System* tfm_mfd_to_ss(const TFM_Matrix* num, const TFM_Matrix* den);

/* --- Inner-outer factorization --- */
typedef struct {
    TFM_System* inner;       /* all-pass: G_i(s)*G_i(-s)' = I */
    TFM_System* outer;       /* minimum-phase, stable */
    bool success;
} TFM_InnerOuter;

TFM_InnerOuter* tfm_inner_outer_factorization(const TFM_System* sys);
void tfm_io_free(TFM_InnerOuter* io);

#endif
