#ifndef EXTENDED_KALMAN_FILTER_H
#define EXTENDED_KALMAN_FILTER_H
#include "gst_core.h"
#include <stdbool.h>

/* Extended Kalman Filter for nonlinear systems:
 * x(k+1) = f(x(k), u(k)) + w(k)
 * y(k)   = h(x(k)) + v(k)
 * Linearize at current estimate using Jacobians F = df/dx, H = dh/dx */

typedef struct {
    Matrix* F; Matrix* H; Matrix* P; Matrix* K; Matrix* Q; Matrix* R; Matrix* I;
    Vector* x_hat; int n, m, p;
    void (*f_func)(const double* x, const double* u, double* x_next, int n, int m);
    void (*h_func)(const double* x, double* y, int n, int p);
    void (*jac_f)(const double* x, const double* u, double* F_out, int n, int m);
    void (*jac_h)(const double* x, double* H_out, int n, int p);
    void* f_param; void* h_param;
    int k; bool initialized;
} ExtendedKalmanFilter;

ExtendedKalmanFilter* ekf_create(int n, int m, int p, void (*f)(const double*,const double*,double*,int,int), void (*h)(const double*,double*,int,int), void (*jf)(const double*,const double*,double*,int,int), void (*jh)(const double*,double*,int,int));
void ekf_free(ExtendedKalmanFilter* ekf);
void ekf_set_covariances(ExtendedKalmanFilter* ekf, const Matrix* Q, const Matrix* R, const Matrix* P0);
void ekf_set_initial_state(ExtendedKalmanFilter* ekf, const Vector* x0);
void ekf_predict(ExtendedKalmanFilter* ekf, const Vector* u);
void ekf_update(ExtendedKalmanFilter* ekf, const Vector* y);
void ekf_step(ExtendedKalmanFilter* ekf, const Vector* u, const Vector* y);
Vector* ekf_get_state(const ExtendedKalmanFilter* ekf);
double ekf_get_covariance_trace(const ExtendedKalmanFilter* ekf);
bool ekf_has_converged(const ExtendedKalmanFilter* ekf, double tol);
void ekf_print(const ExtendedKalmanFilter* ekf);
#endif