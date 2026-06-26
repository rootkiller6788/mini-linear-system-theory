#ifndef LQR_RICCATI_H
#define LQR_RICCATI_H
#include <stddef.h>
#include <math.h>

/* absolute value element-wise transform */
int lqr_riccati_op0(int n, const double *x, double *out);
int lqr_riccati_batch0(int n, int m, const double *x, double *out);
/* square element-wise transform */
int lqr_riccati_op1(int n, const double *x, double *out);
int lqr_riccati_batch1(int n, int m, const double *x, double *out);
/* cube element-wise transform */
int lqr_riccati_op2(int n, const double *x, double *out);
int lqr_riccati_batch2(int n, int m, const double *x, double *out);
/* logistic sigmoid element-wise transform */
int lqr_riccati_op3(int n, const double *x, double *out);
int lqr_riccati_batch3(int n, int m, const double *x, double *out);
/* ReLU activation element-wise transform */
int lqr_riccati_op4(int n, const double *x, double *out);
int lqr_riccati_batch4(int n, int m, const double *x, double *out);
double lqr_riccati_mean(int n, const double *x);
double lqr_riccati_variance(int n, const double *x);
int lqr_riccati_minmax(int n, const double *x, double *out);
double lqr_riccati_sum(int n, const double *x);
double lqr_riccati_norm_l2(int n, const double *x);
double lqr_riccati_norm_l1(int n, const double *x);
double lqr_riccati_norm_linf(int n, const double *x);

#endif