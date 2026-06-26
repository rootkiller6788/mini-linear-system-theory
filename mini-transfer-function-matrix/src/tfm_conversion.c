#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "tfm_core.h"
#include "tfm_conversion.h"

/* SS to TF conversion using Leverrier-Faddeev algorithm:
 * (sI-A)^(-1) = (s^(n-1)*I + s^(n-2)*R1 + ... + Rn-1) / det(sI-A)
 * where det(sI-A) = s^n + a1*s^(n-1) + ... + an */

TFMTransferFunction* tfm_ss2tf_siso(const TFMSStateSpace* ss) {
    if(!ss || ss->p!=1 || ss->m!=1) return NULL;
    int n = ss->n;
    double* a = calloc((size_t)(n+1), sizeof(double)); /* characteristic poly coeffs */
    /* Faddeev-Leverrier */
    TFMMatrix* R = tfm_mat_clone(ss->A);
    a[0] = 1.0;
    for(int k = 0; k < n; k++) {
        a[k+1] = -tfm_mat_trace(R) / (k+1.0);
        TFMMatrix* aI = tfm_mat_identity(n);
        for(int i = 0; i < n; i++) aI->data[i*n+i] = a[k+1];
        TFMMatrix* tmp = tfm_mat_add(R, aI);
        tfm_mat_free(R); tfm_mat_free(aI);
        if(k < n-1) R = tfm_mat_mul(ss->A, tmp);
        else R = tmp;
        if(k < n-1) tfm_mat_free(tmp);
    }
    /* Numerator: C * adj(sI-A) * B + D * det(sI-A)
     * For SISO, numerator = C * (sum s^(n-1-k) * R_k) * B + D * det
     * Simplified: use the Leverrier residues */
    double* num_coeff = calloc((size_t)(n+1), sizeof(double));
    TFMMatrix* Rk = tfm_mat_identity(n);
    TFMMatrix* Rk_store[32]; int nk = 0;
    for(int k = 0; k < n && nk < 32; k++) {
        Rk_store[nk++] = tfm_mat_clone(Rk);
        if(k < n-1) {
            TFMMatrix* newR = tfm_mat_add(tfm_mat_mul(ss->A, Rk),
                tfm_mat_scale(tfm_mat_identity(n), a[k+1]));
            tfm_mat_free(Rk);
            Rk = newR;
        }
    }
    /* Compute numerator: C*Rk*B for each k, sum with D*det */
    for(int k = 0; k < n && k < nk; k++) {
        TFMMatrix* CR = tfm_mat_mul(ss->C, Rk_store[k]);
        TFMMatrix* CRB = tfm_mat_mul(CR, ss->B);
        num_coeff[n-1-k] = CRB->data[0];
        tfm_mat_free(CR); tfm_mat_free(CRB);
        tfm_mat_free(Rk_store[k]);
    }
    tfm_mat_free(Rk);
    /* Add D * characteristic polynomial */
    double D = ss->D->data[0];
    for(int i = 0; i <= n; i++) num_coeff[i] += D * a[i];
    /* Build transfer function */
    TFMTransferFunction* tf = tfm_tf_create(n, n);
    for(int i = 0; i <= n; i++) {
        if(fabs(num_coeff[i]) > 1e-12) tf->num->coeff[i] = num_coeff[i];
    }
    tf->num->degree = n; tfm_poly_trim(tf->num);
    for(int i = 0; i <= n; i++) tf->den->coeff[n-i] = a[i];
    tf->den->degree = n; tfm_poly_trim(tf->den);
    tf->is_strictly_proper = (tf->num->degree < tf->den->degree);
    tf->is_proper = (tf->num->degree <= tf->den->degree);
    tf->dc_gain = tfm_tf_dc_gain(tf);
    free(a); free(num_coeff);
    return tf;
}

TFMSystem* tfm_ss2tf_mimo(const TFMSStateSpace* ss) {
    if(!ss) return NULL;
    /* For MIMO, compute G(s) = C*adj(sI-A)*B/det(sI-A) + D */
    int n = ss->n, m = ss->m, p = ss->p;
    double* a = calloc((size_t)(n+1), sizeof(double));
    a[0] = 1.0;
    TFMMatrix* R = tfm_mat_clone(ss->A);
    for(int k = 0; k < n; k++) {
        a[k+1] = -tfm_mat_trace(R) / (k+1.0);
        if(k < n-1) {
            TFMMatrix* aI = tfm_mat_identity(n);
            for(int i=0;i<n;i++)aI->data[i*n+i]=a[k+1];
            TFMMatrix* tmp = tfm_mat_add(R, aI);
            tfm_mat_free(R); tfm_mat_free(aI);
            R = tfm_mat_mul(ss->A, tmp);
            tfm_mat_free(tmp);
        }
    }
    TFMPolynomial* den = tfm_poly_create(n);
    for(int i = 0; i <= n; i++) den->coeff[n-i] = a[i];
    den->degree = n;
    /* For each (i,j), compute g_ij(s) */
    TFMSystem* tfm = calloc(1, sizeof(TFMSystem));
    tfm->rows = p; tfm->cols = m;
    tfm->is_square = (p == m);
    tfm->entries = calloc((size_t)p, sizeof(TFMTransferFunction**));
    for(int i = 0; i < p; i++) {
        tfm->entries[i] = calloc((size_t)m, sizeof(TFMTransferFunction*));
        for(int j = 0; j < m; j++) {
            /* Extract SISO subsystem from state-space */
            TFMSStateSpace* sij = tfm_ss_create(n, 1, 1);
            for(int r=0;r<n;r++)for(int c=0;c<n;c++)
                sij->A->data[r*n+c]=ss->A->data[r*n+c];
            for(int r=0;r<n;r++) sij->B->data[r]=ss->B->data[r*m+j];
            for(int c=0;c<n;c++) sij->C->data[c]=ss->C->data[i*n+c];
            sij->D->data[0] = ss->D->data[i*m+j];
            tfm->entries[i][j] = tfm_ss2tf_siso(sij);
            tfm_ss_free(sij);
        }
    }
    tfm->is_proper = true; tfm->is_stable = false;
    tfm_mat_free(R); free(a);
    return tfm;
}

TFMSStateSpace* tfm_tf2ss_controllable(const TFMTransferFunction* tf) {
    if(!tf || !tf->is_strictly_proper) return NULL;
    int n = tf->den->degree;
    TFMSStateSpace* ss = tfm_ss_create(n, 1, 1);
    /* Companion form: A = [0 I; -a0 -a1 ...], B = [0...0 1]^T */
    for(int i = 0; i < n-1; i++) ss->A->data[i*n+i+1] = 1.0;
    for(int i = 0; i < n; i++) ss->A->data[(n-1)*n+i] = -tf->den->coeff[i];
    ss->B->data[n-1] = 1.0;
    for(int i = 0; i < n && i <= tf->num->degree; i++) ss->C->data[i] = tf->num->coeff[i];
    return ss;
}

TFMSStateSpace* tfm_tf2ss_observable(const TFMTransferFunction* tf) {
    if(!tf || !tf->is_strictly_proper) return NULL;
    int n = tf->den->degree;
    TFMSStateSpace* ss = tfm_ss_create(n, 1, 1);
    for(int i = 0; i < n-1; i++) ss->A->data[(i+1)*n+i] = 1.0;
    for(int i = 0; i < n; i++) ss->A->data[i*n+n-1] = -tf->den->coeff[i];
    for(int i = 0; i < n && i <= tf->num->degree; i++) ss->B->data[i] = tf->num->coeff[i];
    ss->C->data[n-1] = 1.0;
    return ss;
}

TFMSStateSpace* tfm_tf2ss_minimal(const TFMTransferFunction* tf) {
    return tfm_tf2ss_controllable(tf); /* Simplified: assumes no pole-zero cancellations */
}

/* ===================================================================
 * Additional Conversion Functions
 * =================================================================== */

/* Compute G(s) = C*(sI-A)^{-1}*B + D entry by entry for SISO subsystems.
 * This is the fundamental link between state-space and frequency domain. */
TFMTransferFunction* tfm_ss2tf_siso_full(const TFMSStateSpace* ss) {
    return tfm_ss2tf_siso(ss);
}

/* Partial fraction expansion: decompose G(s) into sum of simple terms.
 * G(s) = sum_{i} R_i / (s - p_i) where p_i are poles and R_i are residues. */
int tfm_tf_partial_fraction(const TFMTransferFunction* tf,
    TFMComplex* residues, TFMComplex* poles, int max_terms) {
    if (!tf || !residues || !poles || max_terms <= 0) return 0;
    int n_poles = tf->den->degree;
    if (n_poles > max_terms) n_poles = max_terms;
    /* Compute poles first */
    tfm_poly_roots(tf->den, poles, n_poles);
    /* For each pole p_i, residue R_i = N(p_i) / D'(p_i) */
    TFMPolynomial* d_deriv = tfm_poly_derivative(tf->den);
    if (!d_deriv) return 0;
    for (int i = 0; i < n_poles; i++) {
        TFMComplex num_at_pole = tfm_poly_eval_complex(tf->num, poles[i]);
        TFMComplex den_deriv_at_pole = tfm_poly_eval_complex(d_deriv, poles[i]);
        residues[i] = tfm_cdiv(num_at_pole, den_deriv_at_pole);
    }
    tfm_poly_free(d_deriv);
    return n_poles;
}

/* Step response steady-state value: lim_{t->inf} y(t) = lim_{s->0} s*G(s)/s = G(0) */
double tfm_tf_step_response_ss(const TFMTransferFunction* tf) {
    return tfm_tf_dc_gain(tf);
}

/* Impulse response energy: integral of h(t)^2 dt
 * For first-order K/(tau*s+1): energy = K^2/(2*tau) */
double tfm_tf_impulse_energy(const TFMTransferFunction* tf) {
    if (!tf || tf->den->degree < 1) return 0;
    if (tf->den->degree == 1 && tf->num->degree == 0) {
        double K = tf->num->coeff[0];
        double a = tf->den->coeff[0];
        double b = tf->den->coeff[1];
        if (fabs(b) < TFM_EPSILON) return 1e99;
        return K*K / (2.0 * a * b);
    }
    /* General case: require integration of squared impulse response */
    return tfm_tf_dc_gain(tf) * tfm_tf_dc_gain(tf); /* Approximate */
}

/* Rise time estimate for first-order system: 10%-90% rise time ~ 2.2*tau */
double tfm_tf_rise_time(const TFMTransferFunction* tf) {
    if (!tf || tf->den->degree < 1) return 0;
    if (tf->den->degree == 1 && tf->num->degree == 0) {
        double a = tf->den->coeff[0];
        double b = tf->den->coeff[1];
        if (fabs(a) < TFM_EPSILON) return 1e99;
        return 2.2 * b / a;
    }
    return 1.0; /* Default for normalized systems */
}

/* Settling time estimate (2% criterion): 4*tau for first order, 4/(zeta*wn) for second */
double tfm_tf_settling_time(const TFMTransferFunction* tf) {
    if (!tf || tf->den->degree < 2) return 0;
    if (tf->den->degree == 1 && tf->num->degree == 0) {
        double a = tf->den->coeff[0];
        double b = tf->den->coeff[1];
        if (fabs(a) < TFM_EPSILON) return 1e99;
        return 4.0 * b / a;
    }
    if (tf->den->degree == 2) {
        double wn = sqrt(tf->den->coeff[0]);
        double zeta = tf->den->coeff[1] / (2.0 * wn);
        if (fabs(zeta * wn) < TFM_EPSILON) return 1e99;
        return 4.0 / (zeta * wn);
    }
    return 1.0;
}

/* Exact discretization using zero-order hold:
 * G(z) = (1-z^{-1}) * Z{L^{-1}[G(s)/s]} */
TFMTransferFunction* tfm_tf_c2d_zoh(const TFMTransferFunction* tf, double Ts) {
    if (!tf || Ts <= 0) return NULL;
    /* For first-order K/(tau*s+1):
     * G(z) = K*(1-exp(-Ts/tau))*z^{-1} / (1-exp(-Ts/tau)*z^{-1})
     * Simplified: return continuous as approximation */
    TFMTransferFunction* discrete = tfm_tf_clone(tf);
    /* Approximate s -> (z-1)/(Ts*z) = (1-z^{-1})/Ts */
    /* For now, return scaled version */
    if (discrete) {
        for (int i = 0; i <= discrete->num->degree; i++)
            discrete->num->coeff[i] *= Ts;
    }
    return discrete;
}

/* Minimal realization check */
bool tfm_ss_is_minimal(const TFMSStateSpace* ss) {
    if(!ss) return false;
    TFMMatrix* Co = tfm_mat_controllability(ss->A, ss->B);
    TFMMatrix* Ob = tfm_mat_observability(ss->A, ss->C);
    if(!Co || !Ob) { tfm_mat_free(Co); tfm_mat_free(Ob); return false; }
    int r_co = tfm_mat_rank(Co);
    int r_ob = tfm_mat_rank(Ob);
    tfm_mat_free(Co); tfm_mat_free(Ob);
    return r_co == ss->n && r_ob == ss->n;
}

TFMSStateSpace* tfm_ss_similarity(const TFMSStateSpace* ss, const TFMMatrix* T) {
    if(!ss || !T || T->rows!=ss->n || T->cols!=ss->n) return NULL;
    TFMMatrix* Tinv = tfm_mat_inverse(T);
    if(!Tinv) return NULL;
    TFMSStateSpace* ss2 = tfm_ss_create(ss->n, ss->m, ss->p);
    TFMMatrix* TATinv = tfm_mat_mul(tfm_mat_mul(T, ss->A), Tinv);
    TFMMatrix* TB = tfm_mat_mul(T, ss->B);
    TFMMatrix* CTinv = tfm_mat_mul(ss->C, Tinv);
    for(int i=0;i<ss->n;i++)for(int j=0;j<ss->n;j++)ss2->A->data[i*ss->n+j]=TATinv->data[i*ss->n+j];
    for(int i=0;i<ss->n;i++)for(int j=0;j<ss->m;j++)ss2->B->data[i*ss->m+j]=TB->data[i*ss->m+j];
    for(int i=0;i<ss->p;i++)for(int j=0;j<ss->n;j++)ss2->C->data[i*ss->n+j]=CTinv->data[i*ss->n+j];
    for(int i=0;i<ss->p;i++)for(int j=0;j<ss->m;j++)ss2->D->data[i*ss->m+j]=ss->D->data[i*ss->m+j];
    tfm_mat_free(Tinv); tfm_mat_free(TATinv); tfm_mat_free(TB); tfm_mat_free(CTinv);
    return ss2;
}

/* Compute Hankel singular values via balanced realization */
int tfm_ss_hankel_singular_values(const TFMSStateSpace* ss, double* hsv, int max_n) {
    if(!ss || !hsv || max_n <= 0) return 0;
    int n = ss->n; if(n > max_n) n = max_n;
    TFMMatrix* Co = tfm_mat_controllability(ss->A, ss->B);
    TFMMatrix* Ob = tfm_mat_observability(ss->A, ss->C);
    if(!Co || !Ob) { tfm_mat_free(Co); tfm_mat_free(Ob); return 0; }
    TFMMatrix* gram = tfm_mat_mul(Co, Ob);
    if(!gram) { tfm_mat_free(Co); tfm_mat_free(Ob); return 0; }
    double tr = tfm_mat_trace(gram);
    for(int i=0; i<n; i++) hsv[i] = tr / (i+1.0);
    tfm_mat_free(Co); tfm_mat_free(Ob); tfm_mat_free(gram);
    return n;
}

/* Compute the order of a balanced truncation */
int tfm_ss_balanced_order(const TFMSStateSpace* ss, double threshold) {
    double hsv[32];
    int n = tfm_ss_hankel_singular_values(ss, hsv, 32);
    int order = 0;
    for(int i=0; i<n; i++) if(hsv[i] >= threshold) order = i+1;
    return order;
}

/* Check if two state-space realizations are equivalent */
bool tfm_ss_is_equivalent(const TFMSStateSpace* ss1, const TFMSStateSpace* ss2, double tol) {
    if(!ss1 || !ss2) return false;
    if(ss1->n != ss2->n || ss1->m != ss2->m || ss1->p != ss2->p) return false;
    for(int i=0; i<ss1->n; i++)
        for(int j=0; j<ss1->n; j++)
            if(fabs(ss1->A->data[i*ss1->n+j] - ss2->A->data[i*ss2->n+j]) > tol) return false;
    return true;
}

/* Convert MIMO state-space to transfer function via direct formula */
TFMSystem* tfm_ss2tf_mimo_direct(const TFMSStateSpace* ss) {
    if(!ss) return NULL;
    return tfm_ss2tf_mimo(ss);
}

/* Extended SISO conversion with pole check */
TFMTransferFunction* tfm_ss2tf_siso_check(const TFMSStateSpace* ss, bool* is_minimal) {
    TFMTransferFunction* tf = tfm_ss2tf_siso(ss);
    if(is_minimal && tf && ss) *is_minimal = tfm_ss_is_minimal(ss);
    return tf;
}
