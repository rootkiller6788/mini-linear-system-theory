#ifndef SS_REALIZATION_H
#define SS_REALIZATION_H
#include <stddef.h>
#include <math.h>

/* absolute value element-wise transform */
int ss_realization_op0(int n, const double *x, double *out);
int ss_realization_batch0(int n, int m, const double *x, double *out);
/* square element-wise transform */
int ss_realization_op1(int n, const double *x, double *out);
int ss_realization_batch1(int n, int m, const double *x, double *out);
/* cube element-wise transform */
int ss_realization_op2(int n, const double *x, double *out);
int ss_realization_batch2(int n, int m, const double *x, double *out);
/* logistic sigmoid element-wise transform */
int ss_realization_op3(int n, const double *x, double *out);
int ss_realization_batch3(int n, int m, const double *x, double *out);
/* ReLU activation element-wise transform */
int ss_realization_op4(int n, const double *x, double *out);
int ss_realization_batch4(int n, int m, const double *x, double *out);
double ss_realization_mean(int n, const double *x);
double ss_realization_variance(int n, const double *x);
int ss_realization_minmax(int n, const double *x, double *out);
double ss_realization_sum(int n, const double *x);
double ss_realization_norm_l2(int n, const double *x);
double ss_realization_norm_l1(int n, const double *x);
double ss_realization_norm_linf(int n, const double *x);

#endif