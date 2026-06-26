#ifndef OBSERVER_ANALYSIS_H
#define OBSERVER_ANALYSIS_H
#include "gst_core.h"
#include "luenberger_observer.h"
#include "kalman_filter.h"

/* ==============================================================
 * Observer Performance Analysis
 *
 * Metrics:
 *   - Estimation error convergence rate
 *   - Steady-state error bound
 *   - Noise sensitivity (transfer from noise to error)
 *   - Robustness to model uncertainty
 *   - Comparison between observer types
 * ============================================================== */

typedef struct {
    double convergence_rate;          /* dominant eigenvalue magnitude */
    double steady_state_error;        /* RMSE in steady state */
    double overshoot;                 /* max error / steady-state error */
    double settling_time;             /* time to reach 5% of initial error */
    double noise_amplification;       /* ratio of output error to measurement noise */
    double robustness_margin;         /* smallest perturbation causing instability */
    int n_stable_modes;
    int n_unstable_modes;
} ObserverPerformance;

typedef struct {
    double luemberger_score;
    double kalman_score;
    double reduced_score;
    int best_observer;                /* 0=luenberger, 1=kalman, 2=reduced */
    char* recommendation;
} ObserverComparison;

/* API */
ObserverPerformance* obs_perf_create(void);
void obs_perf_free(ObserverPerformance* op);
void obs_perf_analyze_luenberger(ObserverPerformance* op,
                                  const LuenbergerObserver* obs,
                                  const Vector* x_true, const Vector* x_est,
                                  int n_truth_points, const double* truth_data,
                                  const double* est_data, double dt);
void obs_perf_analyze_kalman(ObserverPerformance* op,
                              const KalmanFilter* kf,
                              const Vector* x_true,
                              int n_truth_points, const double* truth_data,
                              const double* est_data, double dt);
void obs_perf_print(const ObserverPerformance* op);

ObserverComparison* obs_compare_create(void);
void obs_compare_free(ObserverComparison* oc);
void obs_compare_evaluate(ObserverComparison* oc,
                           const ObserverPerformance* lu,
                           const ObserverPerformance* kf,
                           const ObserverPerformance* ro);
void obs_compare_print(const ObserverComparison* oc);

double obs_rmse(const double* truth, const double* estimate, int n);
double obs_mae(const double* truth, const double* estimate, int n);
double obs_convergence_time(const double* error, int n, double dt, double tol);

#endif
