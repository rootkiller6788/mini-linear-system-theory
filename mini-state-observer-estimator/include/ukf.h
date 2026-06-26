#ifndef UKF_H
#define UKF_H
#include "gst_core.h"
#include <stdbool.h>
typedef struct { Matrix* P; Matrix* Q; Matrix* R; Matrix* K; Vector* x_hat; int n,m,p,k; double alpha,beta,kappa,lambda; Vector** sigma_points; int n_sigma; void (*f_func)(const double*,const double*,double*,int,int); void (*h_func)(const double*,double*,int,int); } UnscentedKalmanFilter;
UnscentedKalmanFilter* ukf_create(int n,int m,int p,void(*f)(const double*,const double*,double*,int,int),void(*h)(const double*,double*,int,int));
void ukf_free(UnscentedKalmanFilter* ukf);
void ukf_set_covariances(UnscentedKalmanFilter* ukf,const Matrix* Q,const Matrix* R,const Matrix* P0);
void ukf_set_parameters(UnscentedKalmanFilter* ukf,double alpha,double beta,double kappa);
void ukf_predict(UnscentedKalmanFilter* ukf,const Vector* u);
void ukf_update(UnscentedKalmanFilter* ukf,const Vector* y);
void ukf_step(UnscentedKalmanFilter* ukf,const Vector* u,const Vector* y);
Vector* ukf_get_state(const UnscentedKalmanFilter* ukf);
Vector* ukf_predict_measurement(const UnscentedKalmanFilter* ukf);
double ukf_covariance_trace(const UnscentedKalmanFilter* ukf);
bool ukf_has_converged(const UnscentedKalmanFilter* ukf,double tol);
void ukf_reset(UnscentedKalmanFilter* ukf);
void ukf_print(const UnscentedKalmanFilter* ukf);
#endif
