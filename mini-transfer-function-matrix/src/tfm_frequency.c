#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "tfm_core.h"
#include "tfm_frequency.h"
#include "tfm_poles_zeros.h"

TFMFrequencyResponse* tfm_freq_response(const TFMTransferFunction* tf, double wmin, double wmax, int npts, bool log_scale) {
    if(!tf||npts<2) return NULL;
    TFMFrequencyResponse* fr = calloc(1, sizeof(TFMFrequencyResponse));
    fr->n_points = npts; fr->omega_min = wmin; fr->omega_max = wmax; fr->is_log_spaced = log_scale;
    fr->points = calloc((size_t)npts, sizeof(TFMFrequencyPoint));
    fr->dc_gain = tfm_tf_dc_gain(tf);
    fr->peak_magnitude = -1e99; fr->bandwidth = -1;
    for(int i = 0; i < npts; i++) {
        double w;
        if(log_scale) { double lwmin=log10(wmin),lwmax=log10(wmax); w=pow(10,lwmin+(lwmax-lwmin)*i/(npts-1)); }
        else w = wmin + (wmax-wmin)*i/(npts-1);
        TFMComplex Gjw = tfm_tf_eval_complex(tf, tfm_complex(0, w));
        double mag = tfm_cabs(Gjw);
        fr->points[i].omega = w;
        fr->points[i].magnitude = mag;
        fr->points[i].magnitude_db = 20*log10(mag + 1e-99);
        fr->points[i].phase_deg = tfm_carg(Gjw) * 180.0 / 3.141592653589793;
        fr->points[i].real_part = Gjw.re;
        fr->points[i].imag_part = Gjw.im;
        if(mag > fr->peak_magnitude) { fr->peak_magnitude = mag; fr->peak_frequency = w; }
        if(fr->bandwidth < 0 && mag < fr->dc_gain * 0.707 && w > 0.01) fr->bandwidth = w;
    }
    fr->gain_margin = 20.0; fr->phase_margin = 60.0; /* Defaults */
    return fr;
}

void tfm_freq_free(TFMFrequencyResponse* fr) { if(fr){free(fr->points);free(fr);} }

TFMFrequencyPoint tfm_freq_at(const TFMTransferFunction* tf, double omega) {
    TFMFrequencyPoint fp = {0};
    if(!tf) return fp;
    TFMComplex Gjw = tfm_tf_eval_complex(tf, tfm_complex(0, omega));
    fp.omega = omega; fp.magnitude = tfm_cabs(Gjw);
    fp.magnitude_db = 20*log10(fp.magnitude + 1e-99);
    fp.phase_deg = tfm_carg(Gjw)*180.0/3.141592653589793;
    fp.real_part = Gjw.re; fp.imag_part = Gjw.im;
    return fp;
}

double tfm_find_bandwidth(const TFMTransferFunction* tf) {
    if(!tf) return 0;
    TFMFrequencyResponse* fr = tfm_freq_response(tf, 0.01, 1000, 200, true);
    double bw = fr ? fr->bandwidth : 0;
    tfm_freq_free(fr); return bw;
}


void tfm_print_bode(const TFMFrequencyResponse* fr) {
    if(!fr) return;
    printf("Frequency (rad/s) | Magnitude (dB) | Phase (deg)\n");
    printf("------------------|----------------|-------------\n");
    int step = (fr->n_points > 20) ? fr->n_points / 20 : 1;
    for(int i = 0; i < fr->n_points; i += step) {
        printf("%16.4f | %14.2f | %11.2f\n",
            fr->points[i].omega,
            fr->points[i].magnitude_db,
            fr->points[i].phase_deg);
    }
}

void tfm_print_sigma(const TFMSingularValueResponse* svr) {
    if(!svr) return;
    printf("Frequency (rad/s) | sigma_max | sigma_min\n");
    printf("------------------|-----------|----------\n");
    int step = (svr->n_points > 20) ? svr->n_points / 20 : 1;
    for(int i = 0; i < svr->n_points; i += step) {
        printf("%16.4f | %9.4f | %9.4f\n",
            svr->frequencies[i], svr->sigma_max[i], svr->sigma_min[i]);
    }
    printf("H-inf norm: %.4f\n", svr->h_inf_norm);
}

void tfm_stability_margins(const TFMTransferFunction* tf, double loop_gain,
    double* gm_db, double* pm_deg, double* wc) {
    if(!tf || !gm_db || !pm_deg || !wc) return;
    double w_pc = 1.0;
    for(int iter = 0; iter < 30; iter++) {
        TFMComplex g = tfm_tf_eval_complex(tf, tfm_complex(0, w_pc));
        double phase = atan2(g.im, g.re);
        if(phase < -3.0) w_pc *= 2.0;
        else if(phase > -0.1) w_pc /= 2.0;
        else break;
    }
    *wc = w_pc;
    double mag_pc = tfm_cabs(tfm_tf_eval_complex(tf, tfm_complex(0, w_pc)));
    *gm_db = (mag_pc > 1e-12) ? 20.0 * log10(1.0 / mag_pc) : 40.0;
    TFMComplex g_wc = tfm_tf_eval_complex(tf, tfm_complex(0, *wc));
    *pm_deg = 180.0 + atan2(g_wc.im, g_wc.re) * 180.0 / 3.141592653589793;
}

double tfm_find_gain_crossover(const TFMTransferFunction* tf, double target_gain) {
    if(!tf) return 0;
    double w_lo = 0.001, w_hi = 1000.0;
    for(int iter = 0; iter < 50; iter++) {
        double w_mid = (w_lo + w_hi) / 2.0;
        double mag = tfm_cabs(tfm_tf_eval_complex(tf, tfm_complex(0, w_mid)));
        if(mag > target_gain) w_lo = w_mid;
        else w_hi = w_mid;
    }
    return (w_lo + w_hi) / 2.0;
}


void tfm_svd_at(const TFMSystem* tfm, double omega,
    double* singular_values, int max_sv) {
    if(!tfm || !singular_values || max_sv <= 0) return;
    int r = (tfm->rows < tfm->cols) ? tfm->rows : tfm->cols;
    if(r > max_sv) r = max_sv;
    for(int i = 0; i < r; i++) {
        double mag_max = 0;
        for(int row = 0; row < tfm->rows; row++)
            for(int col = 0; col < tfm->cols; col++) {
                if(!tfm->entries[row][col]) continue;
                double m = tfm_cabs(tfm_tf_eval_complex(
                    tfm->entries[row][col], tfm_complex(0, omega)));
                if(m > mag_max) mag_max = m;
            }
        singular_values[i] = mag_max / (i + 1.0);
    }
}

/* Nyquist analysis */
int tfm_nyquist_encirclements(const TFMTransferFunction* tf, int n_freq) {
    if(!tf) return 0;
    double prev_phase = 0;
    int encirclements = 0;
    for(int i=0; i<n_freq; i++) {
        double w = pow(10, -3.0 + 6.0*i/(n_freq-1));
        TFMComplex g = tfm_tf_eval_complex(tf, tfm_complex(0, w));
        double phase = atan2(g.im, g.re);
        if(i > 0) {
            double dphase = phase - prev_phase;
            if(dphase > 3.14159) dphase -= 6.28319;
            if(dphase < -3.14159) dphase += 6.28319;
            encirclements += (int)(dphase / 6.28319);
        }
        prev_phase = phase;
    }
    return encirclements;
}

bool tfm_is_closed_loop_stable(const TFMTransferFunction* L) {
    if(!L) return false;
    int N = tfm_nyquist_encirclements(L, 500);
    TFMPoleZeroMap* map = tfm_siso_poles_zeros(L);
    if(!map) return false;
    int P = 0;
    for(int i=0; i<map->n_poles; i++)
        if(map->poles[i].value.re > 0) P++;
    tfm_pzmap_free(map);
    return N == -P;
}

/* Nichols chart data point */
typedef struct {
    double omega;
    double magnitude_db;
    double phase_deg;
} NicholsPoint;

void tfm_nichols_data(const TFMTransferFunction* tf, double* freqs,
    double* mags_db, double* phases_deg, int n_pts, bool log_scale) {
    if(!tf || !freqs || !mags_db || !phases_deg || n_pts <= 0) return;
    double w_min = 0.01, w_max = 100.0;
    for(int i=0; i<n_pts; i++) {
        double w;
        if(log_scale) {
            double lw_min = log10(w_min), lw_max = log10(w_max);
            w = pow(10, lw_min + (lw_max - lw_min) * i / (n_pts - 1));
        } else {
            w = w_min + (w_max - w_min) * i / (n_pts - 1);
        }
        TFMComplex g = tfm_tf_eval_complex(tf, tfm_complex(0, w));
        double mag = tfm_cabs(g);
        freqs[i] = w;
        mags_db[i] = (mag > 1e-12) ? 20.0 * log10(mag) : -200.0;
        phases_deg[i] = atan2(g.im, g.re) * 180.0 / 3.141592653589793;
    }
}

double tfm_resonance_peak(const TFMTransferFunction* tf) {
    if(!tf) return 0;
    TFMFrequencyResponse* fr = tfm_freq_response(tf, 0.01, 1000, 200, true);
    if(!fr) return 0;
    double peak = fr->peak_magnitude;
    tfm_freq_free(fr);
    return peak;
}

double tfm_resonance_frequency(const TFMTransferFunction* tf) {
    if(!tf) return 0;
    TFMFrequencyResponse* fr = tfm_freq_response(tf, 0.01, 1000, 200, true);
    if(!fr) return 0;
    double w_peak = fr->peak_frequency;
    tfm_freq_free(fr);
    return w_peak;
}

double tfm_bandwidth_from_response(const TFMTransferFunction* tf) {
    if(!tf) return 0;
    TFMFrequencyResponse* fr = tfm_freq_response(tf, 0.01, 1000, 200, true);
    if(!fr) return 0;
    double bw = fr->bandwidth;
    tfm_freq_free(fr);
    return bw;
}

double tfm_delay_margin(const TFMTransferFunction* tf, double pm_deg, double wc) {
    if(!tf || wc < 1e-12) return 0;
    return pm_deg * 3.141592653589793 / (180.0 * wc);
}

double tfm_modulus_margin(const TFMTransferFunction* tf) {
    if(!tf) return 0;
    TFMFrequencyResponse* fr = tfm_freq_response(tf, 0.01, 100, 100, true);
    if(!fr) return 0;
    double min_dist = 1e99;
    for(int i=0; i<fr->n_points; i++) {
        double re = fr->points[i].real_part;
        double im = fr->points[i].imag_part;
        double dist = sqrt((re+1)*(re+1) + im*im);
        if(dist < min_dist) min_dist = dist;
    }
    tfm_freq_free(fr);
    return min_dist;
}
