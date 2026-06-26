#ifndef KD_REDUCTION_H
#define KD_REDUCTION_H

#include "kd_core.h"
#include <stdbool.h>

/* ==============================================================
 * kd_reduction.h - Model Order Reduction & Approximation
 *
 * Hankel-norm approximation:
 *   Optimal approximation in the Hankel norm. Given a stable
 *   system G(s) of order n, find Gr(s) of order k < n minimizing
 *   ||G - Gr||_H, the Hankel norm of the error system.
 *
 * Balanced truncation:
 *   Remove states with smallest Hankel singular values.
 *   Error bound (Glover 1984): ||G - Gr||_inf <= 2*sum(sigma_{k+1:n})
 *
 * Modal truncation:
 *   Keep dominant eigenvalues. Fast/slow decomposition.
 *
 * Coprime factorization:
 *   Normalized left/right coprime factorization for robust stability.
 *
 * References:
 *   Glover (1984) "All optimal Hankel-norm approximations of
 *     linear multivariable systems"
 *   Moore (1981) "Principal component analysis in linear systems"
 *   Varga (1991) "Balancing-free square-root algorithm"
 *   Zhou, Doyle & Glover (1996) Robust and Optimal Control
 * ============================================================== */

/* --- Hankel-norm approximation --- */
typedef struct {
    KD_System* reduced;        /* reduced-order system */
    double* hankel_sv;         /* Hankel singular values */
    int n_hsv;
    double hankel_error;       /* ||G - Gr||_H */
    double linf_error_bound;   /* ||G - Gr||_inf <= ... */
    int reduced_order;
} KD_HankelApprox;

/* --- Balanced truncation --- */
typedef struct {
    KD_System* reduced;
    double* hankel_sv;
    int n_hsv;
    double error_bound;        /* 2*sum truncated HSVs */
    double relative_error;
    int reduced_order;
    bool preserves_stability;
} KD_BalancedReduction;

/* --- Coprime factorization --- */
typedef struct {
    KD_System* N;              /* numerator factor */
    KD_System* M;              /* denominator factor */
    bool is_normalized;        /* normalized coprime factorization */
    double stability_margin;   /* max 1/||[N;M]||_inf */
} KD_CoprimeFactors;

/* --- Hankel-norm Approximation --- */
KD_HankelApprox* kd_hankel_norm_approx(const KD_System* sys, int k);
void kd_hankel_approx_free(KD_HankelApprox* ha);

/* --- Balanced Truncation --- */
KD_BalancedReduction* kd_balanced_truncation_order(const KD_System* sys, int r);
void kd_balanced_reduction_free(KD_BalancedReduction* br);

/* --- Modal Truncation --- */
KD_System* kd_modal_truncation(const KD_System* sys, int r, bool keep_fast);

/* --- Coprime Factorization --- */
KD_CoprimeFactors* kd_normalized_coprime_factors(const KD_System* sys);
void kd_coprime_factors_free(KD_CoprimeFactors* cf);

/* --- Error bounds --- */
double kd_hinf_error_bound(const KD_System* sys, int r);
double kd_h2_error_bound(const KD_System* sys, int r);

/* --- Frequency-weighted reduction --- */
KD_System* kd_frequency_weighted_reduction(const KD_System* sys, int r,
                                             double weight_freq);

/* --- Minimum degree estimation --- */
int kd_estimate_order(const double* impulse_response, int n_samples, double tol);
int kd_hankel_rank(const double* markov_params, int n_params, double tol);

#endif
