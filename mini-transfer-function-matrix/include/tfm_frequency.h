#ifndef TFM_FREQUENCY_H
#define TFM_FREQUENCY_H

#include "tfm_core.h"

/* ============================================================================
 * Frequency Response ? Bode, Nyquist, Singular Values
 *
 * For SISO: G(j?) = |G(j?)| * e^{j*arg(G(j?))}
 * For MIMO: ?_i(G(j?)) = singular values of G(j?)
 *
 * Based on:
 *   Ogata ? "Modern Control Engineering" (2010), Chapter 8
 *   Skogestad & Postlethwaite ? "Multivariable Feedback Control" (2005)
 * ============================================================================ */

/* --- Frequency Point --- */
typedef struct {
    double   omega;        /* Frequency in rad/s */
    double   magnitude;    /* |G(j?)| */
    double   magnitude_db; /* 20*log10(|G(j?)|) */
    double   phase_deg;    /* arg(G(j?)) in degrees */
    double   real_part;
    double   imag_part;
} TFMFrequencyPoint;

/* --- Frequency Response (SISO) --- */
typedef struct {
    TFMFrequencyPoint* points;
    int     n_points;
    double  omega_min;
    double  omega_max;
    bool    is_log_spaced;
    /* Derived metrics */
    double  dc_gain;
    double  bandwidth;         /* Frequency where magnitude drops to -3dB */
    double  peak_magnitude;    /* Maximum magnitude (resonance peak) */
    double  peak_frequency;    /* Frequency of peak magnitude */
    double  phase_margin;      /* Phase margin (degrees) */
    double  gain_margin;       /* Gain margin (dB) */
    double  delay_margin;      /* PM / ?_crossover */
} TFMFrequencyResponse;

/* --- Singular Value Frequency Response (MIMO) --- */
typedef struct {
    double* sigma_max;     /* Maximum singular value at each freq */
    double* sigma_min;     /* Minimum singular value at each freq */
    double* frequencies;
    int     n_points;
    double  omega_min, omega_max;
    /* Derived */
    double  h_inf_norm;    /* Maximum over ? of ?_max(G(j?)) */
    double  bandwidth;     /* Frequency where ?_max drops to -3dB */
    double  condition_number_peak; /* Max ?_max/?_min */
} TFMSingularValueResponse;

/* ===================================================================
 * SISO Frequency Response
 * =================================================================== */

TFMFrequencyResponse* tfm_freq_response(const TFMTransferFunction* tf,
    double omega_min, double omega_max, int n_points, bool log_scale);
void tfm_freq_free(TFMFrequencyResponse* fr);

/* Get frequency point at specific ? */
TFMFrequencyPoint tfm_freq_at(const TFMTransferFunction* tf, double omega);

/* Compute bandwidth */
double tfm_find_bandwidth(const TFMTransferFunction* tf);

/* Compute stability margins (gain and phase margin) */
void tfm_stability_margins(const TFMTransferFunction* tf, double loop_gain,
    double* gain_margin_db, double* phase_margin_deg, double* crossover_freq);

/* ===================================================================
 * MIMO Frequency Response (Singular Values)
 * =================================================================== */

TFMSingularValueResponse* tfm_sigma_response(const TFMSystem* tfm,
    double omega_min, double omega_max, int n_points, bool log_scale);
void tfm_sigma_free(TFMSingularValueResponse* svr);

/* H-infinity norm: sup_? ?_max(G(j?)) */
double tfm_hinf_norm(const TFMSystem* tfm);

/* Singular value decomposition at a specific frequency */
void tfm_svd_at(const TFMSystem* tfm, double omega,
    double* singular_values, int max_sv);

/* ===================================================================
 * Utility
 * =================================================================== */

/* Print Bode table */
void tfm_print_bode(const TFMFrequencyResponse* fr);
void tfm_print_sigma(const TFMSingularValueResponse* svr);

/* Find gain/phase crossover frequencies */
double tfm_find_gain_crossover(const TFMTransferFunction* tf, double loop_gain);
double tfm_find_phase_crossover(const TFMTransferFunction* tf, double loop_gain);

#endif
