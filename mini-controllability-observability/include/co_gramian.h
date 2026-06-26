#ifndef CO_GRAMIAN_H
#define CO_GRAMIAN_H
#include <stddef.h>
#include <math.h>

/* absolute value element-wise transform */
int co_gramian_op0(int n, const double *x, double *out);
int co_gramian_batch0(int n, int m, const double *x, double *out);
/* square element-wise transform */
int co_gramian_op1(int n, const double *x, double *out);
int co_gramian_batch1(int n, int m, const double *x, double *out);
/* cube element-wise transform */
int co_gramian_op2(int n, const double *x, double *out);
int co_gramian_batch2(int n, int m, const double *x, double *out);
/* logistic sigmoid element-wise transform */
int co_gramian_op3(int n, const double *x, double *out);
int co_gramian_batch3(int n, int m, const double *x, double *out);
/* ReLU activation element-wise transform */
int co_gramian_op4(int n, const double *x, double *out);
int co_gramian_batch4(int n, int m, const double *x, double *out);
/* hyperbolic tangent element-wise transform */
int co_gramian_op5(int n, const double *x, double *out);
int co_gramian_batch5(int n, int m, const double *x, double *out);
double co_gramian_mean(int n, const double *x);
double co_gramian_variance(int n, const double *x);
int co_gramian_minmax(int n, const double *x, double *out);
double co_gramian_sum(int n, const double *x);
double co_gramian_norm_l2(int n, const double *x);
double co_gramian_norm_l1(int n, const double *x);
double co_gramian_norm_linf(int n, const double *x);

#endif