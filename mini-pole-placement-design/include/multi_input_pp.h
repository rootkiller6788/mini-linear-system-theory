#ifndef MULTI_INPUT_PP_H
#define MULTI_INPUT_PP_H
#include "pole_placement.h"
typedef struct { Matrix** B_cols; int n_inputs; } MultiInputB;
Matrix* mipp_place_poles_svd(const SSModel* ss, PoleSet* poles);
Matrix* mipp_place_poles_qr(const SSModel* ss, PoleSet* poles);
Matrix* mipp_robust_eigenstructure(const SSModel* ss, PoleSet* poles, Matrix* eigenvectors);
Matrix* mipp_minimum_gain(const SSModel* ss, PoleSet* poles);
Matrix* mipp_sequential_closure(const SSModel* ss, PoleSet* poles);
double mipp_degrees_of_freedom(const SSModel* ss);
void mipp_random_feedback(const SSModel* ss, PoleSet* poles, int n_trials, Matrix** best_K, double* best_cond);
Matrix* mipp_recursive_QR(const SSModel* ss, int input_idx, PoleSet* poles);
#define MIPP_MAX_TRIALS 50
#define MIPP_SVD_TOL 1e-8
Matrix* mipp_cyclic_placement(const SSModel* ss,PoleSet* poles);
int mipp_best_input_for_pole(const SSModel* ss,double pole_real);
Matrix* mipp_assignable_eigenvectors(const SSModel* ss,double lambda);
Matrix* mipp_projection_method(const SSModel* ss,PoleSet* poles);
void mipp_block_staircase(const SSModel* ss,Matrix** T,Matrix** Ac,Matrix** Bc,int* controllable);
#endif
