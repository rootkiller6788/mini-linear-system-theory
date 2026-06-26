#ifndef KALMAN_FILTER_H
#define KALMAN_FILTER_H
#include "gst_core.h"

/* ==============================================================
 * Discrete-Time Kalman Filter (Kalman 1960)
 *
 * Optimal state estimator for linear stochastic systems:
 *   x(k+1) = A*x(k) + B*u(k) + w(k)    w ~ N(0, Q)
 *   y(k)   = C*x(k) + v(k)              v ~ N(0, R)
 *
 * Two-step recursive algorithm:
 *   1. Prediction: x_pred = A*x + B*u, P_pred = A*P*A' + Q
 *   2. Update: K = P_pred*C'*(C*P_pred*C' + R)^(-1)
 *              x = x_pred + K*(y - C*x_pred)
 *              P = (I - K*C)*P_pred
 * ============================================================== */

typedef struct {
    Matrix* A; Matrix* B; Matrix* C;  /* system matrices */
    Matrix* Q;                         /* process noise covariance [n x n] */
    Matrix* R;                         /* measurement noise covariance [p x p] */
    Matrix* P;                         /* estimation error covariance [n x n] */
    Matrix* K;                         /* Kalman gain [n x p] */
    Matrix* I;                         /* identity matrix */
    Vector* x_hat;                     /* state estimate */
    int n_states; int n_inputs; int n_outputs;
    int k;                             /* current time step */
} KalmanFilter;

/* API */
KalmanFilter* kf_create(const Matrix* A, const Matrix* B, const Matrix* C,
                         const Matrix* Q, const Matrix* R);
void kf_free(KalmanFilter* kf);
void kf_set_initial_state(KalmanFilter* kf, const Vector* x0);
void kf_set_initial_covariance(KalmanFilter* kf, const Matrix* P0);
void kf_predict(KalmanFilter* kf, const Vector* u);
void kf_update(KalmanFilter* kf, const Vector* y);
void kf_step(KalmanFilter* kf, const Vector* u, const Vector* y);
void kf_simulate(KalmanFilter* kf, const double* u_data, const double* y_data,
                  const double* x_true, int n_steps,
                  double* x_est_out, double* cov_trace_out);

/* Analysis */
double kf_innovation(KalmanFilter* kf, const Vector* y);
double kf_innovation_covariance(KalmanFilter* kf);
double kf_estimation_error(KalmanFilter* kf, const Vector* x_true);
bool kf_has_converged(KalmanFilter* kf, double threshold);
double kf_steady_state_gain_norm(KalmanFilter* kf);
void kf_print(KalmanFilter* kf);

#endif
