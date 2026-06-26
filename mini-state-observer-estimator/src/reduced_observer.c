#include "reduced_observer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

ReducedObserver* rob_create(StateSpace* ss) {
    if (!ss || ss->n_outputs >= ss->n_states) return NULL;
    ReducedObserver* rob = calloc(1, sizeof(ReducedObserver));
    if (!rob) return NULL;
    rob->ss = ss;
    rob->n_total = ss->n_states;
    rob->n_measured = ss->n_outputs;
    rob->n_unmeasured = ss->n_states - ss->n_outputs;
    rob->T = mat_create(rob->n_unmeasured, rob->n_measured);
    rob->F = mat_create(rob->n_unmeasured, rob->n_unmeasured);
    rob->G = mat_create(rob->n_unmeasured, ss->n_inputs);
    rob->H = mat_create(rob->n_unmeasured, rob->n_measured);
    rob->z = vec_create(rob->n_unmeasured);
    rob->x1_hat = vec_create(rob->n_unmeasured);
    if (!rob->T || !rob->F || !rob->G || !rob->H || !rob->z || !rob->x1_hat) {
        rob_free(rob); return NULL;
    }
    return rob;
}

void rob_free(ReducedObserver* rob) {
    if (!rob) return;
    mat_free(rob->T); mat_free(rob->F); mat_free(rob->G); mat_free(rob->H);
    vec_free(rob->z); vec_free(rob->x1_hat); free(rob);
}

int rob_design(ReducedObserver* rob, const double* poles, int n_poles) {
    if (!rob || !poles || n_poles != rob->n_unmeasured) return -1;
    for (int i = 0; i < rob->n_unmeasured; i++)
        mat_set(rob->F, i, i, poles[i]);
    for (int i = 0; i < rob->n_unmeasured && i < rob->n_measured; i++)
        mat_set(rob->H, i, i, 1.0);
    return 0;
}

void rob_update(ReducedObserver* rob, const Vector* u, const Vector* y) {
    if (!rob) return;
    Vector* Fz = vec_mat_mul(rob->F, rob->z);
    Vector* Gu = vec_mat_mul(rob->G, u);
    Vector* Hy = vec_mat_mul(rob->H, y);
    if (!Fz) return;
    for (int i = 0; i < rob->n_unmeasured; i++) {
        rob->z->data[i] = Fz->data[i];
        if (Gu) rob->z->data[i] += Gu->data[i];
        if (Hy) rob->z->data[i] += Hy->data[i];
    }
    Vector* Ty = vec_mat_mul(rob->T, y);
    if (Ty) for (int i = 0; i < rob->n_unmeasured; i++)
        rob->x1_hat->data[i] = rob->z->data[i] - Ty->data[i];
    vec_free(Fz); vec_free(Gu); vec_free(Hy); vec_free(Ty);
}

Vector* rob_get_full_estimate(const ReducedObserver* rob, const Vector* y) {
    if (!rob || !y) return NULL;
    Vector* x_hat = vec_create(rob->n_total);
    if (!x_hat) return NULL;
    for (int i = 0; i < rob->n_unmeasured; i++)
        x_hat->data[i] = rob->x1_hat->data[i];
    for (int i = 0; i < rob->n_measured; i++)
        x_hat->data[rob->n_unmeasured + i] = y->data[i];
    return x_hat;
}

Vector* rob_estimation_error(const ReducedObserver* rob,
                              const Vector* x_true, const Vector* y) {
    Vector* x_hat = rob_get_full_estimate(rob, y);
    if (!x_hat) return NULL;
    Vector* e = vec_create(rob->n_total);
    if (e) for (int i = 0; i < rob->n_total; i++) e->data[i] = x_true->data[i] - x_hat->data[i];
    vec_free(x_hat); return e;
}

double rob_error_norm(const ReducedObserver* rob,
                       const Vector* x_true, const Vector* y) {
    Vector* e = rob_estimation_error(rob, x_true, y);
    double n = vec_norm(e); vec_free(e); return n;
}

bool rob_is_convergent(const ReducedObserver* rob) {
    if (!rob) return false;
    return mat_is_stable(rob->F, rob->ss->is_continuous);
}

void rob_print(const ReducedObserver* rob) {
    if (!rob) return;
    printf("=== Reduced-Order Observer ===\n");
    printf("Total: %d  Measured: %d  Observer order: %d\n",
           rob->n_total, rob->n_measured, rob->n_unmeasured);
    printf("Convergent: %s\n", rob_is_convergent(rob) ? "YES" : "NO");
}

/* Extended reduced observer */
int rob_design_optimal(ReducedObserver* rob, const double* desired_poles, int n_poles, double weight_meas, double weight_unmeas) {
    if(!rob)return -1;
    int r = rob_design(rob, desired_poles, n_poles);
    for(int i=0;i<rob->n_unmeasured&&i<rob->n_measured;i++)mat_set(rob->H,i,i,weight_unmeas/weight_meas);
    return r;
}

double rob_estimate_uncertainty(const ReducedObserver* rob, const Vector* P_diag) {
    if(!rob||!P_diag)return 0.0;
    double u=0; for(int i=0;i<rob->n_unmeasured&&i<P_diag->n;i++)u+=P_diag->data[i]; return sqrt(u/(double)rob->n_unmeasured);
}

void rob_set_initial_z(ReducedObserver* rob, const Vector* z0) {
    if(!rob||!z0||z0->n!=rob->n_unmeasured)return;
    memcpy(rob->z->data,z0->data,(size_t)rob->n_unmeasured*sizeof(double));
}

bool rob_compare_with_full_order(const ReducedObserver* rob, const LuenbergerObserver* full) {
    if(!rob||!full)return false;
    return rob->n_unmeasured < full->ss->n_states && rob_is_convergent(rob);
}
/* Reduced observer for systems with known initial conditions */
void rob_set_deadbeat(ReducedObserver* rob) {
    if (!rob) return;
    for (int i = 0; i < rob->n_unmeasured; i++)
        mat_set(rob->F, i, i, 0.0);
}

double rob_order_reduction_ratio(const ReducedObserver* rob) {
    if (!rob || rob->n_total == 0) return 0.0;
    return (double)rob->n_unmeasured / (double)rob->n_total;
}

int rob_complexity_savings(const ReducedObserver* rob) {
    if (!rob) return 0;
    int full_order_ops = rob->n_total * rob->n_total;
    int reduced_ops = rob->n_unmeasured * rob->n_unmeasured;
    return full_order_ops - reduced_ops;
}
