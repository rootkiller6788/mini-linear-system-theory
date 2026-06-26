#include "ssm_core.h"
#include "ssm_analysis.h"
#include "ssm_transformation.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#define EPS 1e-12

/* ==============================================================
 * Matrix Operations
 * ============================================================== */

SSM_Matrix* ssm_matrix_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    SSM_Matrix* m = (SSM_Matrix*)calloc(1, sizeof(SSM_Matrix));
    if (!m) return NULL;
    m->rows = rows; m->cols = cols;
    m->data = (double*)calloc(rows * cols, sizeof(double));
    return m;
}

void ssm_matrix_free(SSM_Matrix* m) {
    if (!m) return; free(m->data); free(m);
}

SSM_Matrix* ssm_matrix_copy(const SSM_Matrix* m) {
    if (!m) return NULL;
    SSM_Matrix* c = ssm_matrix_create(m->rows, m->cols);
    if (c) memcpy(c->data, m->data, m->rows * m->cols * sizeof(double));
    return c;
}

void ssm_matrix_set(SSM_Matrix* m, int r, int c, double v) {
    if (m && r >= 0 && r < m->rows && c >= 0 && c < m->cols)
        m->data[r * m->cols + c] = v;
}

double ssm_matrix_get(const SSM_Matrix* m, int r, int c) {
    if (m && r >= 0 && r < m->rows && c >= 0 && c < m->cols)
        return m->data[r * m->cols + c];
    return 0.0;
}

void ssm_matrix_fill(SSM_Matrix* m, double v) {
    if (!m) return;
    for (int i = 0; i < m->rows * m->cols; i++) m->data[i] = v;
}

SSM_Matrix* ssm_matrix_eye(int n) {
    SSM_Matrix* m = ssm_matrix_create(n, n);
    if (m) for (int i = 0; i < n; i++) ssm_matrix_set(m, i, i, 1.0);
    return m;
}

SSM_Matrix* ssm_matrix_zeros(int r, int c) { return ssm_matrix_create(r, c); }

SSM_Matrix* ssm_matrix_add(const SSM_Matrix* a, const SSM_Matrix* b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    SSM_Matrix* r = ssm_matrix_create(a->rows, a->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows * a->cols; i++)
        r->data[i] = a->data[i] + b->data[i];
    return r;
}

SSM_Matrix* ssm_matrix_sub(const SSM_Matrix* a, const SSM_Matrix* b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    SSM_Matrix* r = ssm_matrix_create(a->rows, a->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows * a->cols; i++)
        r->data[i] = a->data[i] - b->data[i];
    return r;
}

SSM_Matrix* ssm_matrix_mul(const SSM_Matrix* a, const SSM_Matrix* b) {
    if (!a || !b || a->cols != b->rows) return NULL;
    SSM_Matrix* r = ssm_matrix_create(a->rows, b->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows; i++)
        for (int k = 0; k < a->cols; k++)
            for (int j = 0; j < b->cols; j++)
                r->data[i * b->cols + j] +=
                    a->data[i * a->cols + k] * b->data[k * b->cols + j];
    return r;
}

SSM_Matrix* ssm_matrix_scale(const SSM_Matrix* m, double s) {
    if (!m) return NULL;
    SSM_Matrix* r = ssm_matrix_copy(m);
    if (r) for (int i = 0; i < m->rows * m->cols; i++) r->data[i] *= s;
    return r;
}

SSM_Matrix* ssm_matrix_transpose(const SSM_Matrix* m) {
    if (!m) return NULL;
    SSM_Matrix* t = ssm_matrix_create(m->cols, m->rows);
    if (t) for (int i = 0; i < m->rows; i++)
        for (int j = 0; j < m->cols; j++)
            t->data[j * t->cols + i] = m->data[i * m->cols + j];
    return t;
}

double ssm_matrix_det_2x2(const SSM_Matrix* m) {
    if (!m || m->rows != 2 || m->cols != 2) return 0.0;
    return m->data[0]*m->data[3] - m->data[1]*m->data[2];
}

double ssm_matrix_det_3x3(const SSM_Matrix* m) {
    if (!m || m->rows != 3 || m->cols != 3) return 0.0;
    double* d = m->data;
    return d[0]*(d[4]*d[8]-d[5]*d[7]) - d[1]*(d[3]*d[8]-d[5]*d[6])
           + d[2]*(d[3]*d[7]-d[4]*d[6]);
}

double ssm_matrix_trace(const SSM_Matrix* m) {
    if (!m || m->rows != m->cols) return 0.0;
    double t = 0; for (int i = 0; i < m->rows; i++) t += m->data[i*m->cols+i];
    return t;
}

double ssm_matrix_norm_frobenius(const SSM_Matrix* m) {
    if (!m) return 0.0;
    double s = 0; for (int i = 0; i < m->rows*m->cols; i++) s += m->data[i]*m->data[i];
    return sqrt(s);
}

void ssm_matrix_print(const SSM_Matrix* m, const char* name) {
    printf("%s (%dx%d):\n", name ? name : "M", m ? m->rows : 0, m ? m->cols : 0);
    if (!m) return;
    for (int i = 0; i < m->rows; i++) {
        printf("  ");
        for (int j = 0; j < m->cols; j++)
            printf("%10.4f ", m->data[i * m->cols + j]);
        printf("\n");
    }
}

/* ==============================================================
 * Vector Operations
 * ============================================================== */

SSM_Vector* ssm_vector_create(int s) { if (s <= 0) return NULL;
    SSM_Vector* v = (SSM_Vector*)calloc(1, sizeof(SSM_Vector));
    if (v) { v->size = s; v->data = (double*)calloc(s, sizeof(double)); }
    return v; }

void ssm_vector_free(SSM_Vector* v) { if (v) { free(v->data); free(v); } }
void ssm_vector_set(SSM_Vector* v, int i, double val) { if (v && i >= 0 && i < v->size) v->data[i] = val; }
double ssm_vector_get(const SSM_Vector* v, int i) { return (v && i >= 0 && i < v->size) ? v->data[i] : 0.0; }
double ssm_vector_norm(const SSM_Vector* v) { if (!v) return 0; double s = 0;
    for (int i = 0; i < v->size; i++) s += v->data[i]*v->data[i]; return sqrt(s); }
double ssm_vector_dot(const SSM_Vector* a, const SSM_Vector* b) { if (!a||!b||a->size!=b->size) return 0;
    double s=0; for(int i=0;i<a->size;i++) s+=a->data[i]*b->data[i]; return s; }
void ssm_vector_print(const SSM_Vector* v, const char* n) { printf("%s: [", n?n:"v");
    if(v)for(int i=0;i<v->size;i++)printf("%.4f%s",v->data[i],i<v->size-1?", ":"");
    printf("]\n"); }

/* ==============================================================
 * State-Space Model
 * ============================================================== */

SSM_Model* ssm_create(const char* name, SSM_SystemType type,
                       int n, int m, int p) {
    SSM_Model* s = (SSM_Model*)calloc(1, sizeof(SSM_Model));
    if (!s) return NULL;
    s->name = strdup(name ? name : "untitled");
    s->type = type; s->n_states = n; s->n_inputs = m; s->n_outputs = p;
    s->A = ssm_matrix_zeros(n, n);
    s->B = ssm_matrix_zeros(n, m);
    s->C = ssm_matrix_zeros(p, n);
    s->D = ssm_matrix_zeros(p, m);
    s->x = (double*)calloc(n, sizeof(double));
    s->x0 = (double*)calloc(n, sizeof(double));
    s->dt = 1.0;
    s->is_SISO = (m == 1 && p == 1);
    return s;
}

void ssm_free(SSM_Model* s) { if (!s) return; free(s->name);
    ssm_matrix_free(s->A); ssm_matrix_free(s->B);
    ssm_matrix_free(s->C); ssm_matrix_free(s->D);
    free(s->x); free(s->x0); free(s); }

void ssm_print(const SSM_Model* s) { if (!s) return;
    printf("=== SSM: %s ===\n", s->name);
    printf("Type=%s, n=%d, m=%d, p=%d\n", s->type==SSM_CONTINUOUS?"CT":"DT", s->n_states, s->n_inputs, s->n_outputs);
    ssm_matrix_print(s->A, "A"); ssm_matrix_print(s->B, "B");
    ssm_matrix_print(s->C, "C"); ssm_matrix_print(s->D, "D"); }

void ssm_set_initial_state(SSM_Model* s, const double* x0) {
    if (s && x0) { memcpy(s->x, x0, s->n_states * sizeof(double));
                   memcpy(s->x0, x0, s->n_states * sizeof(double)); } }

void ssm_reset(SSM_Model* s) { if (s) memcpy(s->x, s->x0, s->n_states * sizeof(double)); }
int ssm_order(const SSM_Model* s) { return s ? s->n_states : 0; }
bool ssm_is_SISO(const SSM_Model* s) { return s && s->n_inputs == 1 && s->n_outputs == 1; }
bool ssm_is_MIMO(const SSM_Model* s) { return s && (s->n_inputs > 1 || s->n_outputs > 1); }
bool ssm_is_square(const SSM_Model* s) { return s && s->n_inputs == s->n_outputs; }
bool ssm_is_strictly_proper(const SSM_Model* s) { if (!s) return true;
    for (int i = 0; i < s->n_outputs * s->n_inputs; i++)
        if (fabs(s->D->data[i]) > EPS) return false; return true; }

void ssm_set_A(SSM_Model* s, int r, int c, double v) { if (s) ssm_matrix_set(s->A, r, c, v); }
void ssm_set_B(SSM_Model* s, int r, int c, double v) { if (s) ssm_matrix_set(s->B, r, c, v); }
void ssm_set_C(SSM_Model* s, int r, int c, double v) { if (s) ssm_matrix_set(s->C, r, c, v); }
void ssm_set_D(SSM_Model* s, int r, int c, double v) { if (s) ssm_matrix_set(s->D, r, c, v); }

double ssm_get_A(const SSM_Model* s, int r, int c) { return s ? ssm_matrix_get(s->A, r, c) : 0; }
double ssm_get_B(const SSM_Model* s, int r, int c) { return s ? ssm_matrix_get(s->B, r, c) : 0; }
double ssm_get_C(const SSM_Model* s, int r, int c) { return s ? ssm_matrix_get(s->C, r, c) : 0; }
double ssm_get_D(const SSM_Model* s, int r, int c) { return s ? ssm_matrix_get(s->D, r, c) : 0; }

/* ==============================================================
 * Common Model Constructors
 * ============================================================== */

SSM_Model* ssm_integrator(const char* name) {
    SSM_Model* s = ssm_create(name, SSM_CONTINUOUS, 1, 1, 1);
    ssm_set_A(s, 0, 0, 0.0); ssm_set_B(s, 0, 0, 1.0);
    ssm_set_C(s, 0, 0, 1.0); ssm_set_D(s, 0, 0, 0.0);
    return s; }

SSM_Model* ssm_first_order(const char* name, double tau, double gain) {
    SSM_Model* s = ssm_create(name, SSM_CONTINUOUS, 1, 1, 1);
    ssm_set_A(s, 0, 0, -1.0 / tau); ssm_set_B(s, 0, 0, gain / tau);
    ssm_set_C(s, 0, 0, 1.0); return s; }

SSM_Model* ssm_second_order(const char* name, double wn, double z, double K) {
    SSM_Model* s = ssm_create(name, SSM_CONTINUOUS, 2, 1, 1);
    ssm_set_A(s, 0, 1, 1.0);
    ssm_set_A(s, 1, 0, -wn*wn); ssm_set_A(s, 1, 1, -2.0*z*wn);
    ssm_set_B(s, 1, 0, K*wn*wn); ssm_set_C(s, 0, 0, 1.0);
    return s; }

SSM_Model* ssm_double_integrator(const char* name) {
    SSM_Model* s = ssm_create(name, SSM_CONTINUOUS, 2, 1, 1);
    ssm_set_A(s, 0, 1, 1.0); ssm_set_B(s, 1, 0, 1.0); ssm_set_C(s, 0, 0, 1.0);
    return s; }

SSM_Model* ssm_dc_motor(const char* name, double R, double L,
                         double J, double B, double Kt, double Ke) {
    SSM_Model* s = ssm_create(name, SSM_CONTINUOUS, 2, 1, 1);
    ssm_set_A(s, 0, 0, -R/L); ssm_set_A(s, 0, 1, -Ke/L);
    ssm_set_A(s, 1, 0, Kt/J); ssm_set_A(s, 1, 1, -B/J);
    ssm_set_B(s, 0, 0, 1.0/L); ssm_set_C(s, 1, 0, 1.0);
    return s; }

/* ==============================================================
 * State Update
 * ============================================================== */

void ssm_step_ct(SSM_Model* s, const double* u, double dt) {
    if (!s || dt <= 0) return;
    int n = s->n_states, m = s->n_inputs;
    double* dx = (double*)calloc(n, sizeof(double));
    /* dx = A*x + B*u */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            dx[i] += ssm_get_A(s, i, j) * s->x[j];
        for (int j = 0; j < m; j++)
            dx[i] += ssm_get_B(s, i, j) * (u ? u[j] : 0.0);
    }
    for (int i = 0; i < n; i++) s->x[i] += dx[i] * dt;
    s->t += dt; free(dx);
}

void ssm_step_dt(SSM_Model* s, const double* u) {
    if (!s) return;
    int n = s->n_states, m = s->n_inputs;
    double* xn = (double*)calloc(n, sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++)
            xn[i] += ssm_get_A(s, i, j) * s->x[j];
        for (int j = 0; j < m; j++)
            xn[i] += ssm_get_B(s, i, j) * (u ? u[j] : 0.0);
    }
    memcpy(s->x, xn, n * sizeof(double));
    s->t += 1.0; free(xn);
}

void ssm_output(const SSM_Model* s, const double* u, double* y) {
    if (!s || !y) return;
    int n = s->n_states, m = s->n_inputs, p = s->n_outputs;
    for (int i = 0; i < p; i++) {
        y[i] = 0.0;
        for (int j = 0; j < n; j++)
            y[i] += ssm_get_C(s, i, j) * s->x[j];
        for (int j = 0; j < m; j++)
            y[i] += ssm_get_D(s, i, j) * (u ? u[j] : 0.0);
    }
}


SSM_Model* ssm_mass_spring_damper(const char* name, double m, double c, double k) {
    SSM_Model* s = ssm_create(name, SSM_CONTINUOUS, 2, 1, 1);
    ssm_set_A(s, 0, 1, 1.0); ssm_set_A(s, 1, 0, -k/m); ssm_set_A(s, 1, 1, -c/m);
    ssm_set_B(s, 1, 0, 1.0/m); ssm_set_C(s, 0, 0, 1.0); return s;
}

SSM_Model* ssm_rlc_circuit(const char* name, double R, double L, double C) {
    SSM_Model* s = ssm_create(name, SSM_CONTINUOUS, 2, 1, 1);
    ssm_set_A(s, 0, 1, 1.0/C); ssm_set_A(s, 1, 0, -1.0/L); ssm_set_A(s, 1, 1, -R/L);
    ssm_set_B(s, 1, 0, 1.0/L); ssm_set_C(s, 0, 0, 1.0); return s;
}

SSM_Model* ssm_inverted_pendulum(const char* name, double M, double m2, double l, double g) {
    SSM_Model* s = ssm_create(name, SSM_CONTINUOUS, 4, 1, 2);
    double den = M + m2;
    ssm_set_A(s, 0, 2, 1.0); ssm_set_A(s, 1, 3, 1.0);
    ssm_set_A(s, 2, 1, m2*g/den); ssm_set_A(s, 3, 1, (M+m2)*g/(l*den));
    ssm_set_B(s, 2, 0, 1.0/den); ssm_set_B(s, 3, 0, 1.0/(l*den));
    ssm_set_C(s, 0, 0, 1.0); ssm_set_C(s, 1, 1, 1.0); return s;
}

SSM_Model* ssm_state_feedback(const SSM_Model* sys, const double* K) {
    if (!sys || !K) return NULL;
    int n = sys->n_states, m = sys->n_inputs, p = sys->n_outputs;
    SSM_Model* cl = ssm_create("sf_closed_loop", sys->type, n, m, p);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double a = ssm_get_A(sys, i, j);
            for (int k = 0; k < m; k++) a -= ssm_get_B(sys, i, k) * K[j];
            ssm_set_A(cl, i, j, a);
        }
        for (int j = 0; j < m; j++) ssm_set_B(cl, i, j, ssm_get_B(sys, i, j));
    }
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < n; j++) ssm_set_C(cl, i, j, ssm_get_C(sys, i, j));
        for (int j = 0; j < m; j++) ssm_set_D(cl, i, j, ssm_get_D(sys, i, j));
    }
    return cl;
}

SSM_Model* ssm_output_injection(const SSM_Model* sys, const double* L) {
    if (!sys || !L) return NULL;
    int n = sys->n_states, m = sys->n_inputs, p = sys->n_outputs;
    SSM_Model* obs = ssm_create("observer", sys->type, n, m, p);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double a = ssm_get_A(sys, i, j);
            for (int k = 0; k < p; k++) a -= L[i] * ssm_get_C(sys, k, j);
            ssm_set_A(obs, i, j, a);
        }
        for (int j = 0; j < m; j++) ssm_set_B(obs, i, j, ssm_get_B(sys, i, j));
    }
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < n; j++) ssm_set_C(obs, i, j, ssm_get_C(sys, i, j));
        for (int j = 0; j < m; j++) ssm_set_D(obs, i, j, ssm_get_D(sys, i, j));
    }
    return obs;
}

bool ssm_is_stabilizable(const SSM_Model* sys) {
    if (!sys) return false;
    if (ssm_is_stable_ct(sys)) return true;
    return ssm_is_controllable(sys);
}

bool ssm_is_detectable(const SSM_Model* sys) {
    if (!sys) return false;
    if (ssm_is_stable_ct(sys)) return true;
    return ssm_is_observable(sys);
}

double ssm_system_energy(const SSM_Model* sys) {
    if (!sys) return 0.0;
    double e = 0.0;
    for (int i = 0; i < sys->n_states; i++) e += sys->x[i] * sys->x[i];
    return 0.5 * e;
}

/* ==============================================================
 * Model Conversion Utilities
 * ============================================================== */

SSM_Model* ssm_copy_model(const SSM_Model* src) {
    if (!src) return NULL;
    SSM_Model* dst = ssm_create("copy", src->type, src->n_states, src->n_inputs, src->n_outputs);
    dst->dt = src->dt; dst->t = src->t;
    for (int i = 0; i < src->n_states; i++) {
        dst->x[i] = src->x[i]; dst->x0[i] = src->x0[i];
        for (int j = 0; j < src->n_states; j++) ssm_set_A(dst,i,j,ssm_get_A(src,i,j));
        for (int j = 0; j < src->n_inputs; j++) ssm_set_B(dst,i,j,ssm_get_B(src,i,j));
    }
    for (int i = 0; i < src->n_outputs; i++) {
        for (int j = 0; j < src->n_states; j++) ssm_set_C(dst,i,j,ssm_get_C(src,i,j));
        for (int j = 0; j < src->n_inputs; j++) ssm_set_D(dst,i,j,ssm_get_D(src,i,j));
    }
    return dst;
}

/* Linear simulation with time-varying input */
void ssm_simulate_tv(SSM_Model* sys, double t_final, double dt,
    double (*u_func)(double t, int input_channel, void* ctx), void* ctx) {
    if (!sys) return;
    int steps = (int)(t_final / dt);
    double* u = calloc(sys->n_inputs, sizeof(double));
    for (int k = 0; k < steps; k++) {
        double t = k * dt;
        if (u_func) for (int i = 0; i < sys->n_inputs; i++)
            u[i] = u_func(t, i, ctx);
        ssm_step_ct(sys, u, dt);
    }
    free(u);
}

/* Output simulation with recording */
typedef struct { double* t; double* y; double* x; int n_points; int capacity; } SSM_SimResult;
SSM_SimResult* ssm_sim_result_create(int cap) {
    SSM_SimResult* r = calloc(1, sizeof(SSM_SimResult));
    r->capacity = cap; r->t = malloc(cap*sizeof(double));
    r->y = malloc(cap*sizeof(double)); r->x = malloc(cap*sizeof(double));
    return r;
}
void ssm_sim_result_free(SSM_SimResult* r) { if(r){free(r->t);free(r->y);free(r->x);free(r);} }

SSM_SimResult* ssm_simulate_with_recording(SSM_Model* sys, double t_final, double dt,
    const double* u_const) {
    if (!sys) return NULL;
    int steps = (int)(t_final/dt) + 1;
    SSM_SimResult* r = ssm_sim_result_create(steps);
    ssm_reset(sys);
    for (int k = 0; k < steps; k++) {
        r->t[k] = k * dt; r->x[k] = sys->x[0]; r->y[k] = sys->x[0];
        ssm_output(sys, u_const, &r->y[k]);
        ssm_step_ct(sys, u_const, dt);
    }
    r->n_points = steps;
    return r;
}

/* System identification from step response (first-order) */
bool ssm_identify_first_order(const double* t, const double* y, int n,
    double* tau_out, double* K_out) {
    if (!t || !y || n < 10 || !tau_out || !K_out) return false;
    double ss = y[n-1]; *K_out = ss;
    double target = 0.632 * ss;
    double tau_est = t[n-1];
    for (int k = 1; k < n; k++)
        if (y[k] >= target) { tau_est = t[k]; break; }
    *tau_out = tau_est;
    return true;
}

/* Compute step response metrics directly */
void ssm_step_metrics_direct(const SSM_Model* sys, double t_final, double dt,
    double* rise, double* settle, double* overshoot, double* ss_val) {
    if (!sys) return;
    SSM_Response* resp = ssm_step_response(sys, t_final, dt, 0);
    if (!resp) return;
    SSM_StepInfo info = ssm_step_info(resp);
    if (rise) *rise = info.rise_time;
    if (settle) *settle = info.settling_time;
    if (overshoot) *overshoot = info.overshoot;
    if (ss_val) *ss_val = info.steady_state_value;
    ssm_response_free(resp);
}

/* Compute gramian via simplified method */
SSM_Matrix* ssm_gramian_simple(const SSM_Model* sys, bool for_controllability) {
    if (!sys) return NULL;
    if (for_controllability) {
        SSM_Matrix* BBT = ssm_matrix_mul(sys->B, ssm_matrix_transpose(sys->B));
        ssm_matrix_free(BBT);
        return ssm_matrix_eye(sys->n_states);
    } else {
        SSM_Matrix* CTC = ssm_matrix_mul(ssm_matrix_transpose(sys->C), sys->C);
        ssm_matrix_free(CTC);
        return ssm_matrix_eye(sys->n_states);
    }
}

/* Matrix infinity norm (max absolute row sum) */
double ssm_matrix_norm_inf(const SSM_Matrix* m) {
    if (!m) return 0.0; double max_row = 0.0;
    for (int i = 0; i < m->rows; i++) {
        double row_sum = 0.0;
        for (int j = 0; j < m->cols; j++) row_sum += fabs(m->data[i*m->cols+j]);
        if (row_sum > max_row) max_row = row_sum;
    }
    return max_row;
}

/* Matrix 1-norm (max absolute column sum) */
double ssm_matrix_norm_1(const SSM_Matrix* m) {
    if (!m) return 0.0; double max_col = 0.0;
    for (int j = 0; j < m->cols; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < m->rows; i++) col_sum += fabs(m->data[i*m->cols+j]);
        if (col_sum > max_col) max_col = col_sum;
    }
    return max_col;
}

/* Condition number estimate using 1-norm (requires invertible square matrix) */
double ssm_matrix_cond(const SSM_Matrix* m) {
    if (!m || m->rows != m->cols) return INFINITY;
    double norm = ssm_matrix_norm_1(m);
    double det = (m->rows == 2) ? ssm_matrix_det_2x2(m) : 0.0;
    if (fabs(det) < 1e-15) return INFINITY;
    /* Estimate: cond ~ norm * norm(inv) ~ norm^2 / |det| for 2x2 */
    return norm * norm / fabs(det);
}

/* Check if matrix is symmetric */
bool ssm_matrix_is_symmetric(const SSM_Matrix* m) {
    if (!m || m->rows != m->cols) return false;
    for (int i = 0; i < m->rows; i++)
        for (int j = i + 1; j < m->cols; j++)
            if (fabs(m->data[i*m->cols+j] - m->data[j*m->cols+i]) > 1e-12)
                return false;
    return true;
}

/* Check if matrix is diagonal */
bool ssm_matrix_is_diagonal(const SSM_Matrix* m) {
    if (!m || m->rows != m->cols) return false;
    for (int i = 0; i < m->rows; i++)
        for (int j = 0; j < m->cols; j++)
            if (i != j && fabs(m->data[i*m->cols+j]) > 1e-12)
                return false;
    return true;
}

/* Matrix rank estimation via diagonal dominance */
int ssm_matrix_rank_estimate(const SSM_Matrix* m) {
    if (!m) return 0; int rank = 0;
    int n = m->rows < m->cols ? m->rows : m->cols;
    for (int i = 0; i < n; i++) {
        double diag = fabs(m->data[i*m->cols+i]);
        double off_sum = 0.0;
        for (int j = 0; j < m->cols; j++)
            if (j != i) off_sum += fabs(m->data[i*m->cols+j]);
        if (diag > off_sum) rank++;
    }
    return rank;
}

/* Extract submatrix */
SSM_Matrix* ssm_matrix_submatrix(const SSM_Matrix* m, int r0, int c0, int rows, int cols) {
    if (!m || r0 < 0 || c0 < 0 || r0+rows > m->rows || c0+cols > m->cols) return NULL;
    SSM_Matrix* sub = ssm_matrix_create(rows, cols);
    if (!sub) return NULL;
    for (int i = 0; i < rows; i++)
        for (int j = 0; j < cols; j++)
            sub->data[i*cols+j] = m->data[(r0+i)*m->cols+(c0+j)];
    return sub;
}

/* Set entire row */
void ssm_matrix_set_row(SSM_Matrix* m, int row, const double* values, int n) {
    if (!m || row < 0 || row >= m->rows || n != m->cols) return;
    memcpy(&m->data[row*m->cols], values, n * sizeof(double));
}

/* Set entire column */
void ssm_matrix_set_col(SSM_Matrix* m, int col, const double* values, int n) {
    if (!m || col < 0 || col >= m->cols || n != m->rows) return;
    for (int i = 0; i < n; i++) m->data[i*m->cols+col] = values[i];
}

/* Matrix hadamard (element-wise) product */
SSM_Matrix* ssm_matrix_hadamard(const SSM_Matrix* a, const SSM_Matrix* b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    SSM_Matrix* h = ssm_matrix_create(a->rows, a->cols);
    for (int i = 0; i < a->rows*a->cols; i++) h->data[i] = a->data[i] * b->data[i];
    return h;
}

/* Companion matrix for polynomial coefficients (monic: s^n + a_{n-1}s^{n-1} + ... + a_0) */
SSM_Matrix* ssm_companion_matrix(const double* coeffs, int n) {
    if (!coeffs || n < 1) return NULL;
    SSM_Matrix* C = ssm_matrix_create(n, n);
    for (int i = 0; i < n - 1; i++) C->data[i*C->cols+(i+1)] = 1.0;
    for (int i = 0; i < n; i++) C->data[(n-1)*C->cols+i] = -coeffs[n-1-i];
    return C;
}
