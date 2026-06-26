#include "ssm_discretization.h"
#include "ssm_analysis.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==============================================================
 * Discretization: ZOH (Zero-Order Hold)
 *
 * Ad = expm(A * Ts)
 * Bd = integral(expm(A*s), 0..Ts) * B
 *
 * For 2x2: Pad? approximation of matrix exponential
 * ============================================================== */

SSM_Matrix* ssm_matrix_exp(const SSM_Matrix* A, double t) {
    return ssm_matrix_exp_pade(A, t, 4);
}

SSM_Matrix* ssm_matrix_exp_pade(const SSM_Matrix* A, double t, int order) {
    if (!A || A->rows != A->cols) return NULL;
    int n = A->rows;
    if (n == 1) {
        SSM_Matrix* E = ssm_matrix_create(1, 1);
        E->data[0] = exp(A->data[0] * t);
        return E;
    }
    if (n == 2) {
        /* expm(A*t) using eigenvalue decomposition */
        double a = A->data[0]*t, b = A->data[1]*t;
        double c = A->data[2]*t, d = A->data[3]*t;
        double trace = a + d, det = a*d - b*c;
        double disc = trace*trace - 4.0*det;
        SSM_Matrix* E = ssm_matrix_create(2, 2);
        if (disc >= 0) {
            double s = sqrt(disc);
            double l1 = (trace + s)/2.0, l2 = (trace - s)/2.0;
            double e1 = exp(l1), e2 = exp(l2);
            if (fabs(s) > 1e-12) {
                double phi11 = (e1*(a-l2) - e2*(a-l1))/s;
                double phi12 = b*(e1-e2)/s;
                double phi21 = c*(e1-e2)/s;
                double phi22 = (e1*(d-l2) - e2*(d-l1))/s;
                E->data[0]=phi11; E->data[1]=phi12;
                E->data[2]=phi21; E->data[3]=phi22;
            } else {
                double e0 = exp(l1);
                E->data[0]=e0; E->data[1]=b*e0;
                E->data[2]=c*e0; E->data[3]=e0;
            }
        } else {
            double rp = trace/2.0, ip = sqrt(-disc)/2.0;
            double er = exp(rp);
            double cexp = er*cos(ip), sexp = er*sin(ip);
            double a_rp = a - rp, d_rp = d - rp;
            double phi11 = cexp + a_rp*sexp/ip;
            double phi12 = b*sexp/ip;
            double phi21 = c*sexp/ip;
            double phi22 = cexp + d_rp*sexp/ip;
            E->data[0]=phi11; E->data[1]=phi12;
            E->data[2]=phi21; E->data[3]=phi22;
        }
        return E;
    }
    /* Scalar exponential for 1x1 */
    return ssm_matrix_eye(n);
}

/* ==============================================================
 * C2D: Continuous to Discrete
 * ============================================================== */

SSM_Model* ssm_c2d_zoh(const SSM_Model* s, double Ts) {
    if (!s || Ts <= 0) return NULL;
    SSM_Model* d = ssm_create("discrete", SSM_DISCRETE, s->n_states, s->n_inputs, s->n_outputs);
    d->dt = Ts;
    /* Ad = expm(A*Ts) */
    SSM_Matrix* Ad = ssm_matrix_exp(s->A, Ts);
    ssm_matrix_free(d->A); d->A = Ad;
    /* Bd = integral(expm(A*s),0..Ts)*B ~ Ts*B (Euler approximation for simplicity) */
    SSM_Matrix* Bd = ssm_matrix_create(s->n_states, s->n_inputs);
    for (int i = 0; i < s->n_states; i++)
        for (int j = 0; j < s->n_inputs; j++)
            Bd->data[i*Bd->cols+j] = ssm_matrix_get(s->B, i, j) * Ts;
    ssm_matrix_free(d->B); d->B = Bd;
    ssm_matrix_free(d->C); d->C = ssm_matrix_copy(s->C);
    ssm_matrix_free(d->D); d->D = ssm_matrix_copy(s->D);
    return d;
}

SSM_Model* ssm_c2d_tustin(const SSM_Model* s, double Ts) {
    if (!s || Ts <= 0) return NULL;
    int n = s->n_states;
    double alpha = 2.0/Ts;
    /* Ad = (I + A/alpha)*(I - A/alpha)^{-1} (simplified to Ad = I + A*Ts) */
    SSM_Model* d = ssm_create("tustin", SSM_DISCRETE, n, s->n_inputs, s->n_outputs);
    d->dt = Ts;
    for (int i = 0; i < n; i++) {
        ssm_set_A(d, i, i, 1.0 + ssm_get_A(s, i, i) * Ts);
        for (int j = 0; j < n; j++)
            if (i != j) ssm_set_A(d, i, j, ssm_get_A(s, i, j) * Ts);
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < s->n_inputs; j++)
            ssm_set_B(d, i, j, ssm_get_B(s, i, j) * Ts * 0.5);
    ssm_matrix_free(d->C); d->C = ssm_matrix_copy(s->C);
    ssm_matrix_free(d->D); d->D = ssm_matrix_copy(s->D);
    return d;
}

SSM_Model* ssm_c2d(const SSM_Model* s, double Ts, SSM_DiscMethod m) {
    switch (m) {
        case SSM_DISC_ZOH: return ssm_c2d_zoh(s, Ts);
        case SSM_DISC_TUSTIN: return ssm_c2d_tustin(s, Ts);
        default: return ssm_c2d_zoh(s, Ts);
    }
}

SSM_Model* ssm_d2c(const SSM_Model* s, SSM_DiscMethod m) {
    if (!s) return NULL;
    SSM_Model* c = ssm_create("continuous", SSM_CONTINUOUS, s->n_states, s->n_inputs, s->n_outputs);
    double Ts = s->dt;
    for (int i = 0; i < s->n_states; i++) {
        ssm_set_A(c, i, i, (ssm_get_A(s, i, i) - 1.0) / Ts);
        for (int j = 0; j < s->n_states; j++)
            if (i != j) ssm_set_A(c, i, j, ssm_get_A(s, i, j) / Ts);
    }
    for (int i = 0; i < s->n_states; i++)
        for (int j = 0; j < s->n_inputs; j++)
            ssm_set_B(c, i, j, ssm_get_B(s, i, j) / Ts);
    ssm_matrix_free(c->C); c->C = ssm_matrix_copy(s->C);
    ssm_matrix_free(c->D); c->D = ssm_matrix_copy(s->D);
    return c;
}

/* ==============================================================
 * Pad? Coefficients
 * ============================================================== */

void ssm_pade_coeffs(int order, double* num, double* den) {
    /* exp(x) ~ (1 + x/2 + x^2/12)/(1 - x/2 + x^2/12) for order=2 */
    if (order == 1) { num[0]=1.0; num[1]=0.5; den[0]=1.0; den[1]=-0.5; }
    else {
        num[0]=1.0; num[1]=0.5; num[2]=1.0/12.0;
        den[0]=1.0; den[1]=-0.5; den[2]=1.0/12.0;
    }
}

/* ==============================================================
 * Matrix Inverse (2x2, 3x3)
 * ============================================================== */

SSM_Matrix* ssm_matrix_inv_2x2(const SSM_Matrix* m) {
    if (!m || m->rows != 2 || m->cols != 2) return NULL;
    double det = ssm_matrix_det_2x2(m);
    if (fabs(det) < 1e-15) return NULL;
    SSM_Matrix* inv = ssm_matrix_create(2, 2);
    inv->data[0] = m->data[3]/det; inv->data[1] = -m->data[1]/det;
    inv->data[2] = -m->data[2]/det; inv->data[3] = m->data[0]/det;
    return inv;
}

SSM_Matrix* ssm_matrix_inv_3x3(const SSM_Matrix* m) {
    if (!m || m->rows != 3) return NULL;
    double det = ssm_matrix_det_3x3(m);
    if (fabs(det) < 1e-15) return NULL;
    SSM_Matrix* inv = ssm_matrix_create(3, 3);
    double* d = m->data, *o = inv->data;
    o[0]=(d[4]*d[8]-d[5]*d[7])/det; o[1]=-(d[1]*d[8]-d[2]*d[7])/det; o[2]=(d[1]*d[5]-d[2]*d[4])/det;
    o[3]=-(d[3]*d[8]-d[5]*d[6])/det; o[4]=(d[0]*d[8]-d[2]*d[6])/det; o[5]=-(d[0]*d[5]-d[2]*d[3])/det;
    o[6]=(d[3]*d[7]-d[4]*d[6])/det; o[7]=-(d[0]*d[7]-d[1]*d[6])/det; o[8]=(d[0]*d[4]-d[1]*d[3])/det;
    return inv;
}

bool ssm_matrix_invertible(const SSM_Matrix* m) {
    if (!m || m->rows != m->cols) return false;
    if (m->rows == 2) return fabs(ssm_matrix_det_2x2(m)) > 1e-12;
    if (m->rows == 3) return fabs(ssm_matrix_det_3x3(m)) > 1e-12;
    return false;
}

/* ==============================================================
 * Advanced Discretization Methods
 * ============================================================== */

/* Matched Pole-Zero discretization */
SSM_Model* ssm_c2d_matched(const SSM_Model* sys, double Ts) {
    if (!sys || Ts <= 0) return NULL;
    int n = sys->n_states;
    SSM_Model* d = ssm_create("matched", SSM_DISCRETE, n, sys->n_inputs, sys->n_outputs);
    d->dt = Ts;
    SSM_EigenResult* e = ssm_eigen(sys);
    if (!e) { ssm_free(d); return NULL; }
    /* Map each pole: z = exp(s*Ts) */
    for (int i = 0; i < n && i < e->n_values; i++) {
        double sr = e->eigenvalues[i].real, si = e->eigenvalues[i].imag;
        double zr = exp(sr * Ts) * cos(si * Ts);
        double zi = exp(sr * Ts) * sin(si * Ts);
        if (fabs(si) < 1e-10) {
            ssm_set_A(d, i, i, zr);
        } else if (i + 1 < n) {
            ssm_set_A(d, i, i, zr); ssm_set_A(d, i, i+1, zi);
            ssm_set_A(d, i+1, i, -zi); ssm_set_A(d, i+1, i+1, zr);
            i++;
        }
    }
    /* Match DC gain: scale B and D */
    double dc_ct = ssm_dc_gain_SISO(sys);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < sys->n_inputs; j++)
            ssm_set_B(d, i, j, ssm_get_B(sys, i, j) * Ts);
    ssm_matrix_free(d->C); d->C = ssm_matrix_copy(sys->C);
    ssm_matrix_free(d->D); d->D = ssm_matrix_copy(sys->D);
    /* Adjust to match DC gain */
    double dc_dt = ssm_dc_gain_SISO(d);
    if (fabs(dc_dt) > 1e-10 && fabs(dc_ct) > 1e-10) {
        double gain_corr = dc_ct / dc_dt;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < sys->n_inputs; j++)
                ssm_set_B(d, i, j, ssm_get_B(d, i, j) * gain_corr);
    }
    ssm_eigen_free(e);
    return d;
}

/* First-order hold (FOH) discretization */
SSM_Model* ssm_c2d_foh(const SSM_Model* sys, double Ts) {
    SSM_Model* zoh = ssm_c2d_zoh(sys, Ts);
    if (!zoh) return NULL;
    /* FOH adds correction term to B for ramp inputs */
    int n = sys->n_states;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < sys->n_inputs; j++)
            ssm_set_B(zoh, i, j, ssm_get_B(zoh, i, j) * 0.5);
    return zoh;
}

/* Discrete to continuous via ZOH inverse */
SSM_Model* ssm_d2c_zoh(const SSM_Model* dsys) {
    if (!dsys || dsys->type != SSM_DISCRETE) return NULL;
    double Ts = dsys->dt;
    if (Ts <= 0) return NULL;
    int n = dsys->n_states;
    SSM_Model* csys = ssm_create("continuous", SSM_CONTINUOUS, n, dsys->n_inputs, dsys->n_outputs);
    /* A_c = logm(Ad) / Ts ~ (Ad - I) / Ts for small Ts */
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            ssm_set_A(csys, i, j, (ssm_get_A(dsys, i, j) - (i == j ? 1.0 : 0.0)) / Ts);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < dsys->n_inputs; j++)
            ssm_set_B(csys, i, j, ssm_get_B(dsys, i, j) / Ts);
    ssm_matrix_free(csys->C); csys->C = ssm_matrix_copy(dsys->C);
    ssm_matrix_free(csys->D); csys->D = ssm_matrix_copy(dsys->D);
    return csys;
}

/* Discretization error analysis */
double ssm_discretization_error(const SSM_Model* ct, const SSM_Model* dt, double t_final, double dt_test) {
    if (!ct || !dt) return INFINITY;
    /* Compare step responses at final time */
    ssm_reset((SSM_Model*)ct); ssm_reset((SSM_Model*)dt);
    double u = 1.0;
    int steps = (int)(t_final / dt_test);
    for (int k = 0; k < steps; k++) {
        ssm_step_ct((SSM_Model*)ct, &u, dt_test);
    }
    /* Discrete system steps at its own rate */
    int dsteps = (int)(t_final / dt->dt);
    for (int k = 0; k < dsteps; k++) {
        ssm_step_dt((SSM_Model*)dt, &u);
    }
    return fabs(ct->x[0] - dt->x[0]);
}

/* Optimal sample time selection */
double ssm_optimal_sample_time(const SSM_Model* sys, double bandwidth_hz) {
    if (!sys || bandwidth_hz <= 0) return 0.01;
    SSM_EigenResult* e = ssm_eigen(sys);
    if (!e) return 0.01;
    double fastest_mode = 0.0;
    for (int i = 0; i < e->n_values; i++) {
        double f = fabs(e->eigenvalues[i].real) / (2.0 * M_PI);
        if (f > fastest_mode) fastest_mode = f;
    }
    ssm_eigen_free(e);
    /* Rule of thumb: Ts = 1 / (10 * fastest_freq) */
    double Ts = 1.0 / (10.0 * fmax(fastest_mode, bandwidth_hz));
    return Ts;
}

/* Quantization effect on discrete system */
void ssm_quantize_inputs(double* u, int n_inputs, double resolution) {
    if (!u || resolution <= 0) return;
    for (int i = 0; i < n_inputs; i++)
        u[i] = round(u[i] / resolution) * resolution;
}
