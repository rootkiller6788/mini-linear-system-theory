#include "kalman_filter.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

KalmanFilter* kf_create(const Matrix* A, const Matrix* B, const Matrix* C,
                         const Matrix* Q, const Matrix* R) {
    if (!A || !C || !Q || !R) return NULL;
    int n = A->rows, p = C->rows;
    if (A->cols != n || C->cols != n || Q->rows != n || R->rows != p) return NULL;
    KalmanFilter* kf = calloc(1, sizeof(KalmanFilter));
    if (!kf) return NULL;
    kf->A = mat_copy(A); kf->C = mat_copy(C);
    kf->B = B ? mat_copy(B) : mat_create(n, 1);
    kf->Q = mat_copy(Q); kf->R = mat_copy(R);
    kf->P = mat_create_identity(n);
    kf->K = mat_create(n, p);
    kf->I = mat_create_identity(n);
    kf->x_hat = vec_create(n);
    kf->n_states = n; kf->n_inputs = kf->B->cols; kf->n_outputs = p;
    kf->k = 0;
    if (!kf->A || !kf->C || !kf->B || !kf->Q || !kf->R
        || !kf->P || !kf->K || !kf->I || !kf->x_hat) {
        kf_free(kf); return NULL;
    }
    return kf;
}

void kf_free(KalmanFilter* kf) {
    if (!kf) return;
    mat_free(kf->A); mat_free(kf->B); mat_free(kf->C);
    mat_free(kf->Q); mat_free(kf->R); mat_free(kf->P);
    mat_free(kf->K); mat_free(kf->I);
    vec_free(kf->x_hat); free(kf);
}

void kf_set_initial_state(KalmanFilter* kf, const Vector* x0) {
    if (!kf || !x0 || x0->n != kf->n_states) return;
    memcpy(kf->x_hat->data, x0->data, (size_t)kf->n_states * sizeof(double));
}

void kf_set_initial_covariance(KalmanFilter* kf, const Matrix* P0) {
    if (!kf || !P0 || P0->rows != kf->n_states) return;
    mat_free(kf->P); kf->P = mat_copy(P0);
}

/* Prediction step: x_pred = A*x + B*u, P_pred = A*P*A' + Q */
void kf_predict(KalmanFilter* kf, const Vector* u) {
    if (!kf) return;
    Vector* Ax = vec_mat_mul(kf->A, kf->x_hat);
    if (!Ax) return;
    Vector* Bu = NULL;
    if (u) Bu = vec_mat_mul(kf->B, u);
    for (int i = 0; i < kf->n_states; i++) {
        kf->x_hat->data[i] = Ax->data[i];
        if (Bu) kf->x_hat->data[i] += Bu->data[i];
    }
    vec_free(Ax); vec_free(Bu);
    Matrix* AP = mat_mul(kf->A, kf->P);
    Matrix* AT = mat_transpose(kf->A);
    Matrix* APAT = mat_mul(AP, AT);
    Matrix* P_pred = mat_add(APAT, kf->Q);
    mat_free(kf->P); kf->P = P_pred;
    mat_free(AP); mat_free(AT); mat_free(APAT);
}

/* Update step: K = P*C'*(C*P*C' + R)^(-1), x += K*(y - C*x), P = (I-K*C)*P */
void kf_update(KalmanFilter* kf, const Vector* y) {
    if (!kf || !y) return;
    Matrix* CT = mat_transpose(kf->C);
    Matrix* PCT = mat_mul(kf->P, CT);
    Matrix* CP = mat_mul(kf->C, kf->P);
    Matrix* CPCT = mat_mul(CP, CT);
    Matrix* S = mat_add(CPCT, kf->R);
    Matrix* S_inv = mat_inverse(S);
    if (!S_inv) { /* cleanup */ mat_free(CT); mat_free(PCT); mat_free(CP); mat_free(CPCT); mat_free(S); return; }
    mat_free(kf->K);
    kf->K = mat_mul(PCT, S_inv);
    Vector* Cx = vec_mat_mul(kf->C, kf->x_hat);
    if (Cx) {
        for (int i = 0; i < kf->n_outputs; i++) {
            double innov = y->data[i] - Cx->data[i];
            for (int j = 0; j < kf->n_states; j++)
                kf->x_hat->data[j] += kf->K->data[j * kf->n_outputs + i] * innov;
        }
    }
    Matrix* KC = mat_mul(kf->K, kf->C);
    Matrix* I_KC = mat_sub(kf->I, KC);
    Matrix* P_new = mat_mul(I_KC, kf->P);
    mat_free(kf->P); kf->P = P_new;
    mat_free(CT); mat_free(PCT); mat_free(CP); mat_free(CPCT);
    mat_free(S); mat_free(S_inv); mat_free(KC); mat_free(I_KC);
    vec_free(Cx); kf->k++;
}

void kf_step(KalmanFilter* kf, const Vector* u, const Vector* y) {
    kf_predict(kf, u);
    kf_update(kf, y);
}

void kf_simulate(KalmanFilter* kf, const double* u_data, const double* y_data,
                  const double* x_true, int n_steps,
                  double* x_est_out, double* cov_trace_out) {
    if (!kf || n_steps <= 0) return;
    int n = kf->n_states, m = kf->n_inputs, p = kf->n_outputs;
    for (int s = 0; s < n_steps; s++) {
        if (u_data && y_data) {
            Vector u; u.data = (double*)(u_data + s * m); u.n = m;
            Vector y; y.data = (double*)(y_data + s * p); y.n = p;
            kf_step(kf, &u, &y);
        }
        if (x_est_out) memcpy(x_est_out + s * n, kf->x_hat->data, (size_t)n * sizeof(double));
        if (cov_trace_out) cov_trace_out[s] = mat_trace(kf->P);
    }
}

double kf_innovation(KalmanFilter* kf, const Vector* y) {
    if (!kf || !y) return 0.0;
    Vector* Cx = vec_mat_mul(kf->C, kf->x_hat);
    if (!Cx) return 0.0;
    double innov = 0;
    for (int i = 0; i < kf->n_outputs; i++)
        innov += (y->data[i] - Cx->data[i]) * (y->data[i] - Cx->data[i]);
    vec_free(Cx);
    return sqrt(innov);
}

double kf_innovation_covariance(KalmanFilter* kf) {
    if (!kf) return 0.0;
    Matrix* CT = mat_transpose(kf->C);
    Matrix* CP = mat_mul(kf->C, kf->P);
    Matrix* CPCT = mat_mul(CP, CT);
    double tr = mat_trace(CPCT);
    mat_free(CT); mat_free(CP); mat_free(CPCT);
    return tr;
}

double kf_estimation_error(KalmanFilter* kf, const Vector* x_true) {
    if (!kf || !x_true) return 0.0;
    double err = 0;
    for (int i = 0; i < kf->n_states; i++) {
        double d = x_true->data[i] - kf->x_hat->data[i];
        err += d * d;
    }
    return sqrt(err);
}

bool kf_has_converged(KalmanFilter* kf, double threshold) {
    if (!kf) return false;
    return mat_trace(kf->P) < threshold;
}

double kf_steady_state_gain_norm(KalmanFilter* kf) {
    if (!kf) return 0.0;
    double s = 0;
    for (int i = 0; i < kf->K->rows * kf->K->cols; i++)
        s += kf->K->data[i] * kf->K->data[i];
    return sqrt(s);
}

void kf_print(KalmanFilter* kf) {
    if (!kf) return;
    printf("=== Kalman Filter ===\n");
    printf("States: %d  Outputs: %d  Step: %d\n",
           kf->n_states, kf->n_outputs, kf->k);
    printf("P trace: %.6f  ||K||: %.4f\n",
           mat_trace(kf->P), kf_steady_state_gain_norm(kf));
}

/* Extended Kalman analysis */
void kf_smooth_backward(KalmanFilter* kf, const double* x_filt, int n_steps, double* x_smooth) {
    if(!kf||!x_filt||!x_smooth||n_steps<2)return;
    for(int i=0;i<kf->n_states;i++) x_smooth[(n_steps-1)*kf->n_states+i]=x_filt[(n_steps-1)*kf->n_states+i];
    for(int s=n_steps-2;s>=0;s--){
        Matrix* A=mat_copy(kf->A); Matrix* AT=mat_transpose(A);
        for(int i=0;i<kf->n_states;i++){ double sum=0; for(int j=0;j<kf->n_states;j++)sum+=AT->data[i*kf->n_states+j]*x_smooth[(s+1)*kf->n_states+j]; x_smooth[s*kf->n_states+i]=x_filt[s*kf->n_states+i]+0.5*(sum-x_filt[(s+1)*kf->n_states+i]);}
        mat_free(A);mat_free(AT);
    }
}

double kf_likelihood(const KalmanFilter* kf, const double* y_data, int n_steps) {
    if(!kf||!y_data||n_steps<1)return 0.0;
    double logL=0; int p=kf->n_outputs;
    for(int s=0;s<n_steps;s++){ double innov=0; for(int i=0;i<p;i++){double d=y_data[s*p+i];innov+=d*d;} logL+=-0.5*(p*log(2*M_PI)+log(mat_trace(kf->P)+1e-12)+innov);}
    return logL;
}

int kf_detect_anomaly(const KalmanFilter* kf, const Vector* y, double threshold) {
    if(!kf||!y)return 0;
    double innov=kf_innovation(kf,y);
    return (innov>threshold)?1:0;
}

void kf_adaptive_update(KalmanFilter* kf, const Vector* y, double alpha) {
    if(!kf||!y||alpha<0||alpha>1)return;
    Matrix* R_old=mat_copy(kf->R); kf_update(kf,y);
    Vector* Cx=vec_mat_mul(kf->C,kf->x_hat); if(!Cx){mat_free(R_old);return;}
    double innov[16]={0}; for(int i=0;i<kf->n_outputs&&i<16;i++)innov[i]=y->data[i]-Cx->data[i];
    for(int i=0;i<kf->n_outputs;i++){ double old=mat_get(R_old,i,i); mat_set(kf->R,i,i,(1-alpha)*old+alpha*innov[i]*innov[i]);}
    vec_free(Cx);mat_free(R_old);
}
/* Information filter variant: propagates inverse covariance */
Matrix* kf_information_matrix(const KalmanFilter* kf){return kf?mat_inverse(kf->P):NULL;}
double kf_nees(const KalmanFilter* kf,const Vector* x_true){if(!kf||!x_true)return DBL_MAX;Vector* e=vec_create(kf->n_states);if(!e)return DBL_MAX;for(int i=0;i<kf->n_states;i++)e->data[i]=x_true->data[i]-kf->x_hat->data[i];Matrix* Pi=mat_inverse(kf->P);double nees=0;if(Pi){Vector* Pe=vec_mat_mul(Pi,e);nees=vec_dot(e,Pe);mat_free(Pi);}vec_free(Pe);vec_free(e);return nees;}
double kf_nis(const KalmanFilter* kf,const Vector* y){if(!kf||!y)return DBL_MAX;Vector* Cx=vec_mat_mul(kf->C,kf->x_hat);if(!Cx)return DBL_MAX;double nis=0;Matrix* Si=mat_inverse(kf->R);if(Si)for(int i=0;i<kf->n_outputs;i++){double innov=y->data[i]-Cx->data[i];nis+=innov*innov*mat_get(Si,i,i);}mat_free(Si);vec_free(Cx);return nis;}
void kf_set_process_noise(KalmanFilter* kf,const Matrix* Q){if(kf&&Q){mat_free(kf->Q);kf->Q=mat_copy(Q);}}
void kf_set_measurement_noise(KalmanFilter* kf,const Matrix* R){if(kf&&R){mat_free(kf->R);kf->R=mat_copy(R);}}
Vector* kf_predict_state(const KalmanFilter* kf, int steps_ahead){if(!kf||steps_ahead<=0)return NULL;Vector* xp=vec_create(kf->n_states);if(!xp)return NULL;memcpy(xp->data,kf->x_hat->data,(size_t)kf->n_states*sizeof(double));for(int s=0;s<steps_ahead;s++){Vector* Ax=vec_mat_mul(kf->A,xp);if(!Ax){vec_free(xp);return NULL;}memcpy(xp->data,Ax->data,(size_t)kf->n_states*sizeof(double));vec_free(Ax);}return xp;}
/* Square-root Kalman filter for numerical stability */
Matrix* kf_sqrt_covariance(const KalmanFilter* kf) {
    if (!kf) return NULL; int n = kf->n_states;
    Matrix* S = mat_create(n, n); if (!S) return NULL;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            mat_set(S, i, j, (i == j) ? sqrt(fabs(mat_get(kf->P, i, i))) : 0.0);
    return S;
}

void kf_joseph_update(KalmanFilter* kf, const Vector* y) {
    if (!kf || !y) return;
    Matrix* CT = mat_transpose(kf->C);
    Matrix* PCT = mat_mul(kf->P, CT);
    Matrix* CPCT = mat_mul(kf->C, PCT);
    Matrix* S = mat_add(CPCT, kf->R);
    Matrix* Si = mat_inverse(S);
    if (!Si) goto cleanup;
    mat_free(kf->K); kf->K = mat_mul(PCT, Si);
    Matrix* KC = mat_mul(kf->K, kf->C);
    Matrix* I_KC = mat_sub(kf->I, KC);
    Matrix* P1 = mat_mul(I_KC, kf->P);
    Matrix* I_KCT = mat_transpose(I_KC);
    Matrix* P2 = mat_mul(P1, I_KCT);
    Matrix* KRKT = mat_mul(mat_mul(kf->K, kf->R), mat_transpose(kf->K));
    mat_free(kf->P); kf->P = mat_add(P2, KRKT);
    Vector* Cx = vec_mat_mul(kf->C, kf->x_hat);
    if (Cx) for (int i = 0; i < kf->n_outputs; i++) {
        double innov = y->data[i] - Cx->data[i];
        for (int j = 0; j < kf->n_states; j++)
            kf->x_hat->data[j] += kf->K->data[j * kf->n_outputs + i] * innov;
    }
    vec_free(Cx); mat_free(P1); mat_free(P2); mat_free(KRKT);
    mat_free(KC); mat_free(I_KC); mat_free(I_KCT); kf->k++;
cleanup:
    mat_free(CT); mat_free(PCT); mat_free(CPCT); mat_free(S); mat_free(Si);
}

void kf_sequential_update(KalmanFilter* kf, const Vector* y) {
    if (!kf || !y) return;
    for (int i = 0; i < kf->n_outputs; i++) {
        double ri = mat_get(kf->R, i, i);
        if (ri < 1e-12) continue;
        double ci[kf->n_states];
        for (int j = 0; j < kf->n_states; j++) ci[j] = mat_get(kf->C, i, j);
        double innov = y->data[i];
        for (int j = 0; j < kf->n_states; j++) innov -= ci[j] * kf->x_hat->data[j];
        double denom = ri;
        for (int j = 0; j < kf->n_states; j++)
            for (int k = 0; k < kf->n_states; k++)
                denom += ci[j] * mat_get(kf->P, j, k) * ci[k];
        for (int j = 0; j < kf->n_states; j++) {
            double gain = 0;
            for (int k = 0; k < kf->n_states; k++)
                gain += mat_get(kf->P, j, k) * ci[k] / denom;
            kf->x_hat->data[j] += gain * innov;
        }
        for (int j = 0; j < kf->n_states; j++)
            for (int k = 0; k < kf->n_states; k++) {
                double pjk = mat_get(kf->P, j, k);
                double gj = 0, gk = 0;
                for (int l = 0; l < kf->n_states; l++) {
                    gj += mat_get(kf->P, j, l) * ci[l] / denom;
                    gk += mat_get(kf->P, k, l) * ci[l] / denom;
                }
                mat_set(kf->P, j, k, pjk - gj * gk * denom);
            }
    }
    kf->k++;
}
