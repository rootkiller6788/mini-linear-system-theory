#include "observer_analysis.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

ObserverPerformance* obs_perf_create(void) {
    return calloc(1, sizeof(ObserverPerformance));
}

void obs_perf_free(ObserverPerformance* op) { free(op); }

void obs_perf_analyze_luenberger(ObserverPerformance* op,
                                  const LuenbergerObserver* obs,
                                  const Vector* x_true, const Vector* x_est,
                                  int n, const double* truth, const double* est,
                                  double dt) {
    if (!op || !obs) return;
    op->convergence_rate = luenberger_convergence_rate(obs);
    op->steady_state_error = obs_rmse(truth, est, n);
    double max_err = 0, init_err = 0;
    for (int i = 0; i < n; i++) {
        double e = fabs(truth[i] - est[i]);
        if (e > max_err) max_err = e;
        if (i == 0) init_err = e;
    }
    op->overshoot = (init_err > 1e-12) ? max_err / init_err : 0.0;
    op->settling_time = obs_convergence_time(est, n, dt, 0.05);
    op->n_stable_modes = luenberger_is_convergent(obs) ? obs->ss->n_states : 0;
    op->n_unstable_modes = obs->ss->n_states - op->n_stable_modes;
}

void obs_perf_analyze_kalman(ObserverPerformance* op, const KalmanFilter* kf,
                              const Vector* x_true, int n,
                              const double* truth, const double* est, double dt) {
    if (!op || !kf) return;
    op->steady_state_error = obs_rmse(truth, est, n);
    op->convergence_rate = mat_trace(kf->P);
    op->settling_time = obs_convergence_time(est, n, dt, 0.05);
}

void obs_perf_print(const ObserverPerformance* op) {
    if (!op) return;
    printf("=== Observer Performance ===\n");
    printf("Convergence rate: %.4f  Steady-state error: %.6f\n",
           op->convergence_rate, op->steady_state_error);
    printf("Overshoot: %.2f  Settling time: %.2f\n",
           op->overshoot, op->settling_time);
}

ObserverComparison* obs_compare_create(void) {
    return calloc(1, sizeof(ObserverComparison));
}

void obs_compare_free(ObserverComparison* oc) { if (oc) free(oc->recommendation); free(oc); }

void obs_compare_evaluate(ObserverComparison* oc,
                           const ObserverPerformance* lu,
                           const ObserverPerformance* kf,
                           const ObserverPerformance* ro) {
    if (!oc) return;
    oc->luemberger_score = lu ? lu->steady_state_error + 0.1 * lu->convergence_rate : DBL_MAX;
    oc->kalman_score = kf ? kf->steady_state_error + 0.1 * kf->convergence_rate : DBL_MAX;
    oc->reduced_score = ro ? ro->steady_state_error + 0.1 * ro->convergence_rate : DBL_MAX;
    double best = oc->luemberger_score;
    oc->best_observer = 0;
    if (oc->kalman_score < best) { best = oc->kalman_score; oc->best_observer = 1; }
    if (oc->reduced_score < best) { oc->best_observer = 2; }
}

void obs_compare_print(const ObserverComparison* oc) {
    if (!oc) return;
    printf("=== Observer Comparison ===\n");
    printf("Luenberger: %.6f  Kalman: %.6f  Reduced: %.6f\n",
           oc->luemberger_score, oc->kalman_score, oc->reduced_score);
    printf("Best: %s\n", oc->best_observer == 0 ? "Luenberger" :
           oc->best_observer == 1 ? "Kalman" : "Reduced");
}

double obs_rmse(const double* truth, const double* estimate, int n) {
    if (!truth || !estimate || n <= 0) return 0.0;
    double s = 0;
    for (int i = 0; i < n; i++) { double d = truth[i] - estimate[i]; s += d * d; }
    return sqrt(s / (double)n);
}

double obs_mae(const double* truth, const double* estimate, int n) {
    if (!truth || !estimate || n <= 0) return 0.0;
    double s = 0;
    for (int i = 0; i < n; i++) s += fabs(truth[i] - estimate[i]);
    return s / (double)n;
}

double obs_convergence_time(const double* error, int n, double dt, double tol) {
    if (!error || n <= 1 || dt <= 0) return 0.0;
    double init = fabs(error[0]);
    if (init < 1e-12) return 0.0;
    for (int i = 0; i < n; i++)
        if (fabs(error[i]) / init < tol) return (double)i * dt;
    return (double)(n - 1) * dt;
}

/* Extended analysis */
double obs_max_error(const double* truth, const double* estimate, int n){
    if(!truth||!estimate||n<=0)return 0.0;
    double max=0; for(int i=0;i<n;i++){double e=fabs(truth[i]-estimate[i]);if(e>max)max=e;} return max;
}

double obs_error_variance(const double* truth, const double* estimate, int n){
    double rmse=obs_rmse(truth,estimate,n); return rmse*rmse;
}

int obs_detect_divergence(const double* error, int n, double threshold, int window){
    if(!error||n<window)return -1;
    for(int i=0;i<=n-window;i++){double sum=0;for(int j=i;j<i+window;j++)sum+=fabs(error[j]);if(sum/(double)window>threshold)return i;} return -1;
}

double obs_steady_state_error_band(const double* error, int n, int steady_start){
    if(!error||steady_start>=n)return 0.0;
    double max=0; for(int i=steady_start;i<n;i++){double e=fabs(error[i]);if(e>max)max=e;} return max;
}

void obs_print_error_statistics(const char* label, const double* truth, const double* est, int n){
    if(!label||!truth||!est)return;
    printf("=== %s Error Stats ===\n",label);
    printf("RMSE: %.6f  MAE: %.6f  Max: %.6f\n",obs_rmse(truth,est,n),obs_mae(truth,est,n),obs_max_error(truth,est,n));
}
/* Comparison benchmarks */
typedef struct { double luemberger_time; double kalman_time; double ekf_time; double ukf_time; double smo_time; int n_states; int n_steps; } ObserverBenchmark;
ObserverBenchmark* obs_benchmark_create(int n_states, int n_steps){
    ObserverBenchmark* ob=calloc(1,sizeof(ObserverBenchmark)); if(ob){ob->n_states=n_states;ob->n_steps=n_steps;} return ob;
}
void obs_benchmark_free(ObserverBenchmark* ob){free(ob);}
void obs_benchmark_print(const ObserverBenchmark* ob){if(!ob)return;printf("=== Observer Benchmark (n=%d steps=%d) ===\n",ob->n_states,ob->n_steps);printf("Luenberger: %.3f  Kalman: %.3f  EKF: %.3f  UKF: %.3f  SMO: %.3f\n",ob->luemberger_time,ob->kalman_time,ob->ekf_time,ob->ukf_time,ob->smo_time);}
const char* obs_recommend_observer(const ObserverBenchmark* ob, bool has_noise, bool is_nonlinear, bool has_disturbance) {
    if(!ob)return "None";
    if(has_disturbance&&!is_nonlinear)return "Sliding Mode Observer (SMO)";
    if(is_nonlinear&&!has_noise)return "Extended Kalman Filter (EKF)";
    if(is_nonlinear&&has_noise)return "Unscented Kalman Filter (UKF)";
    if(has_noise&&!is_nonlinear)return "Kalman Filter";
    return "Luenberger Observer";
}

/* Observer ensemble: combine multiple observers for robustness */
typedef struct { LuenbergerObserver** observers; KalmanFilter** kfs; int n_observers; double* weights; Vector* fused_estimate; } ObserverEnsemble;
ObserverEnsemble* obs_ensemble_create(int n){ObserverEnsemble* oe=calloc(1,sizeof(ObserverEnsemble));if(!oe)return NULL;oe->n_observers=n;oe->weights=malloc((size_t)n*sizeof(double));for(int i=0;i<n;i++)oe->weights[i]=1.0/(double)n;return oe;}
void obs_ensemble_free(ObserverEnsemble* oe){if(!oe)return;free(oe->weights);vec_free(oe->fused_estimate);free(oe);}
void obs_ensemble_fuse(ObserverEnsemble* oe, Vector** estimates, int n, Vector* result){
    if(!oe||!estimates||!result)return;for(int i=0;i<result->n;i++){result->data[i]=0;for(int j=0;j<n&&j<oe->n_observers;j++)result->data[i]+=oe->weights[j]*estimates[j]->data[i];}
}
/* Observer validation metrics */
double obs_theil_u1(const double* truth,const double* est,int n){double rmse=obs_rmse(truth,est,n);double s1=0,s2=0;for(int i=0;i<n;i++){s1+=truth[i]*truth[i];s2+=est[i]*est[i];}return rmse/(sqrt(s1/n)+sqrt(s2/n)+1e-12);}
double obs_theil_u2(const double* truth,const double* est,int n){double num=0,den=0;for(int i=1;i<n;i++){num+=(est[i]-truth[i])*(est[i]-truth[i]);den+=(truth[i]-truth[i-1])*(truth[i]-truth[i-1]);}return (den>1e-12)?sqrt(num/den):0.0;}
double obs_nash_sutcliffe(const double* truth,const double* est,int n){double mean=0;for(int i=0;i<n;i++)mean+=truth[i];mean/=n;double ss_res=0,ss_tot=0;for(int i=0;i<n;i++){double e=truth[i]-est[i];ss_res+=e*e;double d=truth[i]-mean;ss_tot+=d*d;}return(ss_tot>1e-12)?1.0-ss_res/ss_tot:-999;}
void obs_bias_variance_decomposition(const double* truth,const double* est,int n,double* bias2,double* var){if(!truth||!est||!bias2||!var)return;double mean_e=0;for(int i=0;i<n;i++)mean_e+=(est[i]-truth[i]);mean_e/=n;*bias2=mean_e*mean_e;*var=0;for(int i=0;i<n;i++){double d=(est[i]-truth[i])-mean_e;*var+=d*d;}*var/=(n>1?(double)(n-1):1.0);}
int obs_minimum_data_points(int n_states,double confidence){return(int)((double)n_states*10.0/confidence+0.5);}
/* Monte Carlo analysis for observer performance */
typedef struct { double* rmse_samples; int n_samples; double mean_rmse; double std_rmse; } MonteCarloResult;

MonteCarloResult* obs_monte_carlo_create(int n_samples) {
    MonteCarloResult* mc = calloc(1, sizeof(MonteCarloResult));
    if (!mc) return NULL;
    mc->rmse_samples = calloc((size_t)n_samples, sizeof(double));
    mc->n_samples = n_samples;
    return mc;
}

void obs_monte_carlo_free(MonteCarloResult* mc) { if (mc) { free(mc->rmse_samples); free(mc); } }

void obs_monte_carlo_add_sample(MonteCarloResult* mc, int idx, double rmse) {
    if (!mc || idx < 0 || idx >= mc->n_samples) return;
    mc->rmse_samples[idx] = rmse;
}

void obs_monte_carlo_compute(MonteCarloResult* mc) {
    if (!mc || mc->n_samples == 0) return;
    double sum = 0;
    for (int i = 0; i < mc->n_samples; i++) sum += mc->rmse_samples[i];
    mc->mean_rmse = sum / mc->n_samples;
    double var = 0;
    for (int i = 0; i < mc->n_samples; i++) {
        double d = mc->rmse_samples[i] - mc->mean_rmse;
        var += d * d;
    }
    mc->std_rmse = sqrt(var / (double)mc->n_samples);
}

double obs_monte_carlo_confidence_interval(const MonteCarloResult* mc, double* lower, double* upper) {
    if (!mc || !lower || !upper) return 0.0;
    double margin = 1.96 * mc->std_rmse / sqrt((double)mc->n_samples);
    *lower = mc->mean_rmse - margin;
    *upper = mc->mean_rmse + margin;
    return margin;
}
