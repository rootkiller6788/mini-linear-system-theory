#ifndef OBSERVER_KALMAN_H
#define OBSERVER_KALMAN_H
#include <stddef.h>
#include <math.h>

/* absolute value element-wise transform */
int observer_kalman_op0(int n, const double *x, double *out);
int observer_kalman_batch0(int n, int m, const double *x, double *out);
/* square element-wise transform */
int observer_kalman_op1(int n, const double *x, double *out);
int observer_kalman_batch1(int n, int m, const double *x, double *out);
/* cube element-wise transform */
int observer_kalman_op2(int n, const double *x, double *out);
int observer_kalman_batch2(int n, int m, const double *x, double *out);
/* logistic sigmoid element-wise transform */
int observer_kalman_op3(int n, const double *x, double *out);
int observer_kalman_batch3(int n, int m, const double *x, double *out);
/* ReLU activation element-wise transform */
int observer_kalman_op4(int n, const double *x, double *out);
int observer_kalman_batch4(int n, int m, const double *x, double *out);
/* hyperbolic tangent element-wise transform */
int observer_kalman_op5(int n, const double *x, double *out);
int observer_kalman_batch5(int n, int m, const double *x, double *out);
double observer_kalman_mean(int n, const double *x);
double observer_kalman_variance(int n, const double *x);
int observer_kalman_minmax(int n, const double *x, double *out);
double observer_kalman_sum(int n, const double *x);
double observer_kalman_norm_l2(int n, const double *x);
double observer_kalman_norm_l1(int n, const double *x);
double observer_kalman_norm_linf(int n, const double *x);

#endif