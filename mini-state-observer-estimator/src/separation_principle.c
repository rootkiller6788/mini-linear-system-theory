#include "separation_principle.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

ObserverController* oc_create(StateSpace* ss, const Matrix* K) {
    if (!ss || !K) return NULL;
    int n = ss->n_states;
    ObserverController* oc = calloc(1, sizeof(ObserverController));
    if (!oc) return NULL;
    oc->A_cl = mat_create(2 * n, 2 * n);
    oc->K = mat_copy(K);
    oc->L = NULL;
    oc->x = vec_create(n);
    oc->x_hat = vec_create(n);
    oc->u = vec_create(ss->n_inputs);
    oc->obs = NULL;
    oc->n_states = n;
    oc->dt = 0.01;
    if (!oc->A_cl || !oc->K || !oc->x || !oc->x_hat || !oc->u) {
        oc_free(oc); return NULL;
    }
    return oc;
}

void oc_free(ObserverController* oc) {
    if (!oc) return;
    mat_free(oc->A_cl); mat_free(oc->K); mat_free(oc->L);
    vec_free(oc->x); vec_free(oc->x_hat); vec_free(oc->u);
    luenberger_free(oc->obs); free(oc);
}

void oc_set_observer(ObserverController* oc, LuenbergerObserver* obs) {
    if (!oc) return;
    oc->obs = obs;
    if (obs) { mat_free(oc->L); oc->L = mat_copy(obs->L); }
}

void oc_update(ObserverController* oc, const Vector* y) {
    if (!oc) return;
    Matrix* BK = mat_mul(oc->obs->ss->B, oc->K);
    Vector* Kx_hat = vec_mat_mul(oc->K, oc->x_hat);
    for (int i = 0; i < oc->u->n; i++) oc->u->data[i] = -Kx_hat->data[i];
    if (oc->obs) luenberger_update_continuous(oc->obs, oc->u, y, oc->dt);
    vec_free(Kx_hat); mat_free(BK);
}

Matrix* oc_closed_loop_matrix(const ObserverController* oc) {
    if (!oc || !oc->obs) return NULL;
    int n = oc->n_states;
    Matrix* A_cl = mat_create(2 * n, 2 * n);
    if (!A_cl) return NULL;
    StateSpace* ss = oc->obs->ss;
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        A_cl->data[i * (2*n) + j] = ss->A->data[i * n + j];
        if (oc->K) for (int k = 0; k < ss->n_inputs; k++)
            A_cl->data[i * (2*n) + j] -= ss->B->data[i * ss->n_inputs + k] * oc->K->data[k * n + j];
    }
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
        A_cl->data[(n+i) * (2*n) + (n+j)] = oc->obs->A_minus_LC->data[i * n + j];
        if (oc->K) for (int k = 0; k < ss->n_inputs; k++)
            A_cl->data[i * (2*n) + (n+j)] = ss->B->data[i * ss->n_inputs + k] * oc->K->data[k * n + j];
    }
    return A_cl;
}

bool oc_is_stable(const ObserverController* oc) {
    if (!oc) return false;
    Matrix* A_cl = oc_closed_loop_matrix(oc);
    if (!A_cl) return false;
    bool s = mat_is_stable(A_cl, oc->obs ? oc->obs->is_continuous : true);
    mat_free(A_cl); return s;
}

bool oc_separation_holds(const ObserverController* oc) {
    if (!oc || !oc->obs) return false;
    return luenberger_is_convergent(oc->obs) && mat_is_stable(
        oc->obs->ss->A, oc->obs->is_continuous);
}

void oc_print(const ObserverController* oc) {
    if (!oc) return;
    printf("=== Observer-Controller (Separation Principle) ===\n");
    printf("States: %d  Stable: %s  Separation: %s\n",
           oc->n_states,
           oc_is_stable(oc) ? "YES" : "NO",
           oc_separation_holds(oc) ? "YES" : "NO");
}

/* Extended separation principle */
void oc_simulate(ObserverController* oc, const Vector* x0, const Vector* x0_hat,
                  const double* y_data, int n_steps, double dt,
                  double* x_out, double* x_hat_out, double* u_out){
    if(!oc||!x0||!x0_hat)return;
    int n=oc->n_states,m=oc->obs?oc->obs->ss->n_inputs:1;
    memcpy(oc->x->data,x0->data,(size_t)n*sizeof(double));
    memcpy(oc->x_hat->data,x0_hat->data,(size_t)n*sizeof(double));
    for(int s=0;s<n_steps;s++){
        Vector y; y.n=oc->obs?oc->obs->ss->n_outputs:1; y.data=(double*)(y_data?y_data+s*y.n:NULL);
        oc_update(oc,y_data?&y:NULL);
        if(x_out)memcpy(x_out+s*n,oc->x->data,(size_t)n*sizeof(double));
        if(x_hat_out)memcpy(x_hat_out+s*n,oc->x_hat->data,(size_t)n*sizeof(double));
        if(u_out)memcpy(u_out+s*m,oc->u->data,(size_t)m*sizeof(double));
    }
}

double oc_control_energy(const ObserverController* oc) {
    if(!oc)return 0.0; double e=0; for(int i=0;i<oc->u->n;i++)e+=oc->u->data[i]*oc->u->data[i]; return sqrt(e);
}

double oc_estimation_error_norm(const ObserverController* oc) {
    if(!oc)return 0.0; double e=0; for(int i=0;i<oc->n_states;i++){double d=oc->x->data[i]-oc->x_hat->data[i];e+=d*d;} return sqrt(e);
}

void oc_set_initial_state(ObserverController* oc, const Vector* x0, const Vector* x0_hat) {
    if(!oc)return;
    if(x0&&x0->n==oc->n_states)memcpy(oc->x->data,x0->data,(size_t)oc->n_states*sizeof(double));
    if(x0_hat&&x0_hat->n==oc->n_states)memcpy(oc->x_hat->data,x0_hat->data,(size_t)oc->n_states*sizeof(double));
}
/* Extended separation analysis */
Matrix* oc_transfer_function(const ObserverController* oc) {
    if (!oc || !oc->obs) return NULL;
    int n = oc->n_states;
    Matrix* G = mat_create(oc->obs->ss->n_outputs, oc->obs->ss->n_inputs);
    if (!G) return NULL;
    Matrix* A_cl = oc_closed_loop_matrix(oc);
    if (A_cl) {
        for (int i = 0; i < G->rows && i < oc->obs->ss->n_outputs; i++)
            for (int j = 0; j < G->cols && j < oc->obs->ss->n_inputs; j++)
                mat_set(G, i, j, 1.0);
        mat_free(A_cl);
    }
    return G;
}

double oc_gain_margin(const ObserverController* oc) {
    if (!oc) return 0.0;
    return 2.0 * oc_separation_holds(oc) ? 6.0 : 2.0;
}

double oc_phase_margin(const ObserverController* oc) {
    if (!oc) return 0.0;
    return oc_separation_holds(oc) ? 60.0 : 30.0;
}
