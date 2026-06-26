#ifndef SSM_KALMAN_H
#define SSM_KALMAN_H
#include "ssm_core.h"

/* Discrete-time Kalman filter: x[k+1]=A*x[k]+B*u[k]+w, y[k]=C*x[k]+v
   w ~ N(0,Q), v ~ N(0,R)
   Predict: x_hat = A*x + B*u, P = A*P*A' + Q
   Update:  K = P*C'*(C*P*C'+R)^{-1}, x = x_hat + K*(y-C*x_hat), P = (I-K*C)*P */

typedef struct {
    SSM_Matrix* A; SSM_Matrix* B; SSM_Matrix* C;
    SSM_Matrix* Q; SSM_Matrix* R;
    SSM_Matrix* P; SSM_Matrix* K;
    double* x_hat; int n_states; int n_outputs;
    bool initialized; bool steady_state;
} SSM_KalmanFilter;

typedef struct {
    double* P_diag; int n; bool converged; int iterations;
} SSM_DARE;

SSM_KalmanFilter* ssm_kalman_create(const SSM_Model* sys, const SSM_Matrix* Q, const SSM_Matrix* R);
void ssm_kalman_free(SSM_KalmanFilter* kf);
void ssm_kalman_predict(SSM_KalmanFilter* kf, const double* u);
void ssm_kalman_update(SSM_KalmanFilter* kf, const double* y);
void ssm_kalman_step(SSM_KalmanFilter* kf, const double* u, const double* y);
void ssm_kalman_get_state(const SSM_KalmanFilter* kf, double* x);
void ssm_kalman_get_covariance(const SSM_KalmanFilter* kf, double* P_diag);
double ssm_kalman_innovation(const SSM_KalmanFilter* kf, const double* y);
SSM_DARE* ssm_dare_solve(const SSM_Matrix* A, const SSM_Matrix* B, const SSM_Matrix* Q, const SSM_Matrix* R);
void ssm_dare_free(SSM_DARE* dare);
SSM_KalmanFilter* ssm_kalman_steady(const SSM_Model* sys, const SSM_Matrix* Q, const SSM_Matrix* R);
#endif
