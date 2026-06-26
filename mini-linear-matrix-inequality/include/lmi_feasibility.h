#ifndef LMI_FEASIBILITY_H
#define LMI_FEASIBILITY_H
#include <stddef.h>
#include <math.h>

/* absolute value element-wise transform */
int lmi_feasibility_op0(int n, const double *x, double *out);
int lmi_feasibility_batch0(int n, int m, const double *x, double *out);
/* square element-wise transform */
int lmi_feasibility_op1(int n, const double *x, double *out);
int lmi_feasibility_batch1(int n, int m, const double *x, double *out);
/* cube element-wise transform */
int lmi_feasibility_op2(int n, const double *x, double *out);
int lmi_feasibility_batch2(int n, int m, const double *x, double *out);
/* logistic sigmoid element-wise transform */
int lmi_feasibility_op3(int n, const double *x, double *out);
int lmi_feasibility_batch3(int n, int m, const double *x, double *out);
/* ReLU activation element-wise transform */
int lmi_feasibility_op4(int n, const double *x, double *out);
int lmi_feasibility_batch4(int n, int m, const double *x, double *out);
/* hyperbolic tangent element-wise transform */
int lmi_feasibility_op5(int n, const double *x, double *out);
int lmi_feasibility_batch5(int n, int m, const double *x, double *out);
/* softplus element-wise transform */
int lmi_feasibility_op6(int n, const double *x, double *out);
int lmi_feasibility_batch6(int n, int m, const double *x, double *out);
double lmi_feasibility_mean(int n, const double *x);
double lmi_feasibility_variance(int n, const double *x);
int lmi_feasibility_minmax(int n, const double *x, double *out);
double lmi_feasibility_sum(int n, const double *x);
double lmi_feasibility_norm_l2(int n, const double *x);
double lmi_feasibility_norm_l1(int n, const double *x);
double lmi_feasibility_norm_linf(int n, const double *x);

#endif