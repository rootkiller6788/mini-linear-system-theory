#ifndef ROBUST_PP_H
#define ROBUST_PP_H
#include "multi_input_pp.h"
typedef struct { double* sigma_vals; int n; double cond_number; double stability_margin; } SensitivityAnalysis;
Matrix* rpp_place_robust(const SSModel* ss, PoleSet* poles, double gamma);
Matrix* rpp_lqg_pole_placement(const SSModel* ss, double* q_weights, double* r_weights, double rho);
SensitivityAnalysis* rpp_sensitivity(const SSModel* ss, Matrix* K, double delta);
void rpp_sensitivity_free(SensitivityAnalysis* sa);
double rpp_minimum_singular_value(const Matrix* A);
double rpp_stability_radius(const SSModel* ss, Matrix* K);
Matrix* rpp_structured_perturbation(const SSModel* ss, Matrix* K, const Matrix* Delta_A, const Matrix* Delta_B);
bool rpp_is_robustly_stable(const SSModel* ss, Matrix* K, double epsilon);
double rpp_nyquist_margin(const SSModel* ss, Matrix* K);
void rpp_print_sensitivity(const SensitivityAnalysis* sa);
#define RPP_DEFAULT_GAMMA 0.1
#define RPP_PERTURBATION_EPS 1e-4
#define RPP_NYQUIST_POINTS 512
double rpp_complex_stability_radius(const SSModel* ss,Matrix* K);
double rpp_monte_carlo_margin(const SSModel* ss,Matrix* K,int n_samples,double std_dev);
bool rpp_poles_in_region(const SSModel* ss,Matrix* K,double center,double radius);
bool rpp_d_stable(const SSModel* ss,Matrix* K,double alpha,double theta);
double rpp_hinf_norm(const SSModel* ss,Matrix* K);
Matrix* rpp_regional_placement(const SSModel* ss,double alpha,double r,double theta);
void rpp_pole_sensitivity(const SSModel* ss,Matrix* K,double* ds_dparam,int n_params);
#endif
