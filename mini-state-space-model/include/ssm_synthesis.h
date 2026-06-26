#ifndef SSM_SYNTHESIS_H
#define SSM_SYNTHESIS_H
#include "ssm_core.h"

typedef struct {
    double* K; int n_gains; bool success; double closed_loop_spectral_radius;
} SSM_PolePlacement;

typedef struct {
    SSM_Matrix* Q; SSM_Matrix* R; SSM_Matrix* K; double cost;
    bool converged; int iterations;
} SSM_LQR;

typedef struct {
    SSM_Matrix* K; double* poles; int n_poles; bool stable;
} SSM_Observer;

typedef struct {
    double kp; double ki; double kd; double N;
} SSM_PID;

SSM_PolePlacement* ssm_pole_placement(const SSM_Model* sys, const double* desired_poles, int n_poles);
void ssm_pole_placement_free(SSM_PolePlacement* pp);
SSM_Model* ssm_closed_loop(const SSM_Model* sys, const double* K, int n);
SSM_LQR* ssm_lqr_solve(const SSM_Model* sys, const SSM_Matrix* Q, const SSM_Matrix* R);
void ssm_lqr_free(SSM_LQR* lqr);
SSM_Model* ssm_lqr_closed_loop(const SSM_Model* sys, const SSM_LQR* lqr);
SSM_Observer* ssm_luenberger_observer(const SSM_Model* sys, const double* desired_poles, int n);
void ssm_observer_free(SSM_Observer* obs);
SSM_PID ssm_pid_tune_ziegler_nichols(double Ku, double Tu);
SSM_PID ssm_pid_tune_imc(double tau, double K, double lambda);
void ssm_pid_print(const SSM_PID* pid);
SSM_Matrix* ssm_lyapunov_solve(const SSM_Matrix* A, const SSM_Matrix* Q);
bool ssm_is_stabilizable(const SSM_Model* sys);
#endif
