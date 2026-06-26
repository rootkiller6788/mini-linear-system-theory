#ifndef KALMAN_FORM_H
#define KALMAN_FORM_H
#include <stddef.h>
#include <math.h>

/* absolute value element-wise transform */
int kalman_form_op0(int n, const double *x, double *out);
int kalman_form_batch0(int n, int m, const double *x, double *out);
/* square element-wise transform */
int kalman_form_op1(int n, const double *x, double *out);
int kalman_form_batch1(int n, int m, const double *x, double *out);
/* cube element-wise transform */
int kalman_form_op2(int n, const double *x, double *out);
int kalman_form_batch2(int n, int m, const double *x, double *out);
/* logistic sigmoid element-wise transform */
int kalman_form_op3(int n, const double *x, double *out);
int kalman_form_batch3(int n, int m, const double *x, double *out);
/* ReLU activation element-wise transform */
int kalman_form_op4(int n, const double *x, double *out);
int kalman_form_batch4(int n, int m, const double *x, double *out);
/* hyperbolic tangent element-wise transform */
int kalman_form_op5(int n, const double *x, double *out);
int kalman_form_batch5(int n, int m, const double *x, double *out);
/* softplus element-wise transform */
int kalman_form_op6(int n, const double *x, double *out);
int kalman_form_batch6(int n, int m, const double *x, double *out);
/* Gaussian RBF element-wise transform */
int kalman_form_op7(int n, const double *x, double *out);
int kalman_form_batch7(int n, int m, const double *x, double *out);
double kalman_form_mean(int n, const double *x);
double kalman_form_variance(int n, const double *x);
int kalman_form_minmax(int n, const double *x, double *out);
double kalman_form_sum(int n, const double *x);
double kalman_form_norm_l2(int n, const double *x);
double kalman_form_norm_l1(int n, const double *x);
double kalman_form_norm_linf(int n, const double *x);

#endif