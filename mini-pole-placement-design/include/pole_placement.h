#ifndef POLE_PLACEMENT_H
#define POLE_PLACEMENT_H
#include "state_space_core.h"
typedef struct { double real, imag; } Complex;
typedef struct { double* poles_real; double* poles_imag; int n; } PoleSet;
Complex complex_add(Complex a, Complex b);
Complex complex_mul(Complex a, Complex b);
Complex complex_div(Complex a, Complex b);
Complex complex_sqrt(Complex z);
double complex_abs(Complex z);
PoleSet* ps_create(int n, double* real, double* imag);
void ps_free(PoleSet* ps);
void ps_print(const PoleSet* ps);
Matrix* pp_acker(const SSModel* ss, PoleSet* poles);
Matrix* pp_bass_gura(const SSModel* ss, PoleSet* poles);
Matrix* pp_robust_acker(const SSModel* ss, PoleSet* poles, double rho);
Matrix* pp_sylvester_equation(const Matrix* A, const Matrix* B, const Matrix* F);
bool pp_verify_closed_loop(const SSModel* ss, Matrix* K, PoleSet* poles, double tol);
Matrix* pp_compute_closed_loop_A(const SSModel* ss, const Matrix* K);
double* pp_eigenvalues(const Matrix* A, int* n_ev);
Matrix* pp_characteristic_polynomial(const Matrix* A);
Matrix* pp_evaluate_polynomial(const Matrix* A, const Matrix* poly_coeffs);
double pp_gain_margin(const SSModel* ss, Matrix* K);
double pp_condition_number(const SSModel* ss, PoleSet* poles);
#define PP_EPS 1e-10
#define PP_MAX_ITER 100
Matrix* pp_minimum_energy(const SSModel* ss,PoleSet* poles,double rho);
void pp_observer_based(const SSModel* ss,PoleSet* ctrl_poles,PoleSet* obs_poles,Matrix** K,Matrix** L);
Matrix* pp_integral_action(const SSModel* ss,PoleSet* poles);
Matrix* pp_regional_lmi(const SSModel* ss,double alpha,double theta,double r);
Matrix* pp_h2_optimal(const SSModel* ss,PoleSet* poles,int max_iter);
Matrix* pp_lyapunov_method(const SSModel* ss,PoleSet* poles);
Matrix* pp_modal_placement(const SSModel* ss,PoleSet* poles);
Matrix* pp_minimum_norm_placement(const SSModel* ss,PoleSet* poles);
Matrix* pp_tits_yang(const SSModel* ss,PoleSet* poles,int max_iter);
PoleSet* pp_continuous_to_discrete(PoleSet* ct_poles,double Ts);
PoleSet* pp_dominant_poles(double zeta,double omega_n);
#endif
