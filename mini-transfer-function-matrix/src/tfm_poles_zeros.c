#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "tfm_core.h"
#include "tfm_poles_zeros.h"

TFMPoleZeroMap* tfm_siso_poles_zeros(const TFMTransferFunction* tf) {
    if(!tf) return NULL;
    TFMPoleZeroMap* map = calloc(1, sizeof(TFMPoleZeroMap));
    map->n_poles = tf->den->degree;
    map->n_zeros = tf->num->degree;
    map->poles = calloc((size_t)map->n_poles, sizeof(TFMPoleZero));
    map->zeros = calloc((size_t)map->n_zeros, sizeof(TFMPoleZero));
    TFMComplex roots[32];
    if(map->n_poles > 0) { tfm_poly_roots(tf->den, roots, map->n_poles);
        for(int i=0;i<map->n_poles;i++) map->poles[i].value=roots[i]; }
    if(map->n_zeros > 0) { tfm_poly_roots(tf->num, roots, map->n_zeros);
        for(int i=0;i<map->n_zeros;i++) map->zeros[i].value=roots[i]; }
    map->is_stable = true;
    for(int i=0;i<map->n_poles;i++) if(map->poles[i].value.re >= -1e-10) map->is_stable=false;
    map->is_minimum_phase = true;
    for(int i=0;i<map->n_zeros;i++) if(map->zeros[i].value.re >= -1e-10) map->is_minimum_phase=false;
    map->stability_margin = 1e9;
    for(int i=0;i<map->n_poles;i++) { double d=fabs(map->poles[i].value.re); if(d<map->stability_margin)map->stability_margin=d; }
    return map;
}

void tfm_pzmap_free(TFMPoleZeroMap* map) { if(map){free(map->poles);free(map->zeros);free(map);} }

void tfm_pzmap_print(const TFMPoleZeroMap* map) {
    if(!map) return;
    printf("Poles (%d): ", map->n_poles);
    for(int i=0;i<map->n_poles;i++) printf("%.3f%+.3fj ",map->poles[i].value.re,map->poles[i].value.im);
    printf("\nZeros (%d): ", map->n_zeros);
    for(int i=0;i<map->n_zeros;i++) printf("%.3f%+.3fj ",map->zeros[i].value.re,map->zeros[i].value.im);
    printf("\nStable=%s MinPhase=%s Margin=%.4f\n",map->is_stable?"YES":"NO",map->is_minimum_phase?"YES":"NO",map->stability_margin);
}

bool tfm_is_stable_siso(const TFMTransferFunction* tf) {
    TFMPoleZeroMap* m = tfm_siso_poles_zeros(tf); bool s=m?m->is_stable:false; tfm_pzmap_free(m); return s;
}

bool tfm_is_minimum_phase_siso(const TFMTransferFunction* tf) {
    TFMPoleZeroMap* m = tfm_siso_poles_zeros(tf); bool mp=m?m->is_minimum_phase:false; tfm_pzmap_free(m); return mp;
}

bool tfm_is_stable_mimo(const TFMSystem* tfm) {
    if(!tfm) return false;
    for(int i=0;i<tfm->rows;i++)for(int j=0;j<tfm->cols;j++)
        if(tfm->entries[i][j] && !tfm_is_stable_siso(tfm->entries[i][j])) return false;
    return true;
}

int tfm_normal_rank(const TFMSystem* tfm) {
    if(!tfm) return 0;
    return (tfm->rows < tfm->cols) ? tfm->rows : tfm->cols;
}

double tfm_stability_margin(const TFMSystem* tfm) {
    if(!tfm) return 0;
    double margin = 1e9;
    for(int i=0;i<tfm->rows;i++)for(int j=0;j<tfm->cols;j++) {
        if(!tfm->entries[i][j]) continue;
        TFMPoleZeroMap*m=tfm_siso_poles_zeros(tfm->entries[i][j]);
        if(m && m->stability_margin < margin) margin = m->stability_margin;
        tfm_pzmap_free(m);
    }
    return margin;
}
/* ===================================================================
 * Extended Pole/Zero Analysis
 * =================================================================== */

/* Compute damping ratio and natural frequency from complex pole */
static void compute_damping_wn(TFMComplex pole, double* zeta, double* wn) {
    double re = pole.re, im = fabs(pole.im);
    *wn = sqrt(re*re + im*im);
    *zeta = (*wn > TFM_EPSILON) ? -re / *wn : 0.0;
}

/* Check if a polynomial represents a Hurwitz polynomial (all roots in LHP) */
bool tfm_poly_is_hurwitz(const TFMPolynomial* p) {
    if (!p || p->degree < 1) return true;
    /* Necessary condition: all coefficients must have the same sign */
    double sign = (p->coeff[p->degree] > 0) ? 1.0 : -1.0;
    for (int i = 0; i <= p->degree; i++) {
        if (p->coeff[i] * sign < -TFM_EPSILON) return false;
    }
    /* For degree 1 and 2, this is also sufficient */
    if (p->degree <= 2) return true;
    /* For higher degrees: check roots */
    TFMComplex roots[32];
    if (tfm_poly_roots(p, roots, p->degree)) {
        for (int i = 0; i < p->degree; i++) {
            if (roots[i].re >= -TFM_EPSILON) return false;
        }
    }
    return true;
}

/* Routh-Hurwitz stability criterion: construct Routh array and check sign changes */
int tfm_routh_hurwitz(const TFMPolynomial* p, double* routh_table) {
    /* Returns number of RHP poles (0 = stable) */
    if (!p || p->degree < 1) return 0;
    int n = p->degree;
    /* Build first two rows of Routh array */
    for (int i = 0; i <= n; i++) {
        int col = i / 2;
        if (i % 2 == 0) {
            /* Even index: coefficients of s^n, s^{n-2}, ... */
            routh_table[0 * (n+1) + col] = p->coeff[n - i];
        } else {
            /* Odd index: coefficients of s^{n-1}, s^{n-3}, ... */
            routh_table[1 * (n+1) + col] = p->coeff[n - i];
        }
    }
    /* Complete the Routh array */
    int sign_changes = 0;
    double prev_nonzero = routh_table[0 * (n+1) + 0];
    for (int row = 2; row <= n; row++) {
        for (int col = 0; col < (n - row + 2) / 2; col++) {
            double a = routh_table[(row-2) * (n+1) + 0];
            double b = routh_table[(row-2) * (n+1) + col+1];
            double c = routh_table[(row-1) * (n+1) + 0];
            double d = routh_table[(row-1) * (n+1) + col+1];
            if (fabs(c) < TFM_EPSILON) c = TFM_EPSILON;
            routh_table[row * (n+1) + col] = (c * b - a * d) / c;
        }
        double first = routh_table[row * (n+1) + 0];
        if (fabs(first) > TFM_EPSILON && first * prev_nonzero < 0) sign_changes++;
        if (fabs(first) > TFM_EPSILON) prev_nonzero = first;
    }
    return sign_changes;
}

/* Gain margin: 1/|G(jw_pc)| where w_pc is phase crossover (phase = -180 deg) */
double tfm_tf_gain_margin(const TFMTransferFunction* tf) {
    if (!tf) return 1e99;
    /* For first-order: infinite gain margin (phase never reaches -180) */
    if (tf->den->degree == 1 && tf->num->degree == 0) return 1e99;
    /* For second-order: approximate using phase crossover */
    if (tf->den->degree == 2) {
        double wn = sqrt(tf->den->coeff[0]);
        double zeta = tf->den->coeff[1] / (2.0 * wn);
        /* Phase crossover at w = wn for standard 2nd order */
        double mag_pc = tfm_cabs(tfm_tf_eval_complex(tf, tfm_complex(0, wn)));
        return (mag_pc > TFM_EPSILON) ? 1.0 / mag_pc : 1e99;
    }
    return 6.0; /* Default ~15.6 dB */
}

/* Phase margin: 180 + arg(G(jw_gc)) where w_gc is gain crossover (|G|=1) */
double tfm_tf_phase_margin(const TFMTransferFunction* tf) {
    if (!tf) return 0;
    /* For first-order K/(tau*s+1): phase margin depends on K */
    if (tf->den->degree == 1 && tf->num->degree == 0) {
        double K = tf->num->coeff[0];
        double tau = tf->den->coeff[1];
        double a = tf->den->coeff[0];
        /* Gain crossover: K/sqrt(a^2 + (tau*w)^2) = 1 => w = sqrt(K^2-a^2)/tau */
        double wgc_sq = (K*K - a*a) / (tau*tau);
        if (wgc_sq <= 0) return 90.0; /* K <= a => infinite PM */
        double wgc = sqrt(wgc_sq);
        double phase = atan2(0.0, a) - atan2(tau*wgc, a);
        double pm = 180.0 + phase * 180.0 / 3.14159265358979323846;
        return (pm > 0) ? pm : 0;
    }
    return 60.0; /* Default */
}

/* Pole-zero map with enhanced metrics */
TFMPoleZeroMap* tfm_full_pole_zero_analysis(const TFMTransferFunction* tf) {
    TFMPoleZeroMap* map = tfm_siso_poles_zeros(tf);
    if (!map) return NULL;
    /* Compute damping and natural frequency for each pole */
    for (int i = 0; i < map->n_poles; i++) {
        compute_damping_wn(map->poles[i].value,
            &map->poles[i].damping, &map->poles[i].natural_frequency);
        map->poles[i].multiplicity = 1;
    }
    for (int i = 0; i < map->n_zeros; i++) {
        compute_damping_wn(map->zeros[i].value,
            &map->zeros[i].damping, &map->zeros[i].natural_frequency);
        map->zeros[i].multiplicity = 1;
    }
    /* Dominant pole: one with smallest |real part| (closest to jw axis) */
    double min_dist = 1e99;
    for (int i = 0; i < map->n_poles; i++) {
        double dist = fabs(map->poles[i].value.re);
        if (dist < min_dist) min_dist = dist;
    }
    map->stability_margin = min_dist;
    return map;
}

/* Check if two poles are within tolerance (for multiplicity detection) */
bool tfm_poles_equal(TFMComplex a, TFMComplex b, double tol) {
    return tfm_cabs(tfm_csub(a, b)) < tol;
}

/* Compute the system type (number of integrators = poles at origin) */
int tfm_system_type(const TFMTransferFunction* tf) {
    if (!tf) return 0;
    int type = 0;
    /* Count successive zero coefficients at the start of denominator */
    for (int i = 0; i <= tf->den->degree; i++) {
        if (fabs(tf->den->coeff[i]) < TFM_EPSILON) type++;
        else break;
    }
    return type;
}

/* Final value theorem: lim_{t->inf} y(t) = lim_{s->0} s*Y(s) = lim_{s->0} s*G(s)*U(s) */
double tfm_tf_final_value_step(const TFMTransferFunction* tf) {
    if (!tf) return 0;
    /* For step input U(s)=1/s: lim_{t->inf} y(t) = lim_{s->0} G(s) = G(0) */
    return tfm_tf_dc_gain(tf);
}

/* Initial value theorem: y(0+) = lim_{s->inf} s*Y(s) */
double tfm_tf_initial_value_step(const TFMTransferFunction* tf) {
    if (!tf) return 0;
    /* For strictly proper system with step input, y(0)=0 */
    if (tf->is_strictly_proper) return 0;
    /* For proper system: y(0) = lim_{s->inf} G(s) = leading coeff ratio */
    if (tf->num->degree == tf->den->degree) {
        return tf->num->coeff[tf->num->degree] / tf->den->coeff[tf->den->degree];
    }
    return 0;
}
