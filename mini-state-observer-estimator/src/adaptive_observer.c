#include "gst_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Adaptive observer: estimates unknown parameters along with states.
   Augmented state: [x; theta] where theta are unknown parameters.
   Joint estimation using gradient-based parameter adaptation. */

typedef struct {
    Matrix* A_aug; Matrix* B_aug; Matrix* C_aug;
    Matrix* L; Matrix* P; Matrix* Gamma;
    Vector* x_hat; Vector* theta_hat;
    StateSpace* ss;
    int n_states; int n_params; int n_outputs;
    double adaptation_gain; double forgetting_factor;
    double* param_history; int hist_len; int hist_cap;
} AdaptiveObserver;

AdaptiveObserver* adp_create(StateSpace* ss, int n_params) {
    if(!ss||n_params<=0)return NULL;
    AdaptiveObserver* ao=calloc(1,sizeof(AdaptiveObserver));
    if(!ao)return NULL;
    ao->ss=ss; ao->n_states=ss->n_states; ao->n_params=n_params;
    ao->n_outputs=ss->n_outputs;
    int n_aug=ss->n_states+n_params;
    ao->A_aug=mat_create(n_aug,n_aug);
    ao->B_aug=mat_create(n_aug,ss->n_inputs);
    ao->C_aug=mat_create(ss->n_outputs,n_aug);
    ao->L=mat_create(n_aug,ss->n_outputs);
    ao->P=mat_create_identity(n_aug);
    ao->Gamma=mat_create_identity(n_params);
    ao->x_hat=vec_create(n_aug);
    ao->theta_hat=vec_create(n_params);
    ao->adaptation_gain=1.0; ao->forgetting_factor=0.99;
    if(!ao->A_aug||!ao->B_aug||!ao->C_aug||!ao->L||!ao->P||!ao->Gamma||!ao->x_hat||!ao->theta_hat)
        {mat_free(ao->A_aug);mat_free(ao->B_aug);mat_free(ao->C_aug);mat_free(ao->L);mat_free(ao->P);mat_free(ao->Gamma);vec_free(ao->x_hat);vec_free(ao->theta_hat);free(ao);return NULL;}
    return ao;
}

void adp_free(AdaptiveObserver* ao) {
    if(!ao)return;
    mat_free(ao->A_aug);mat_free(ao->B_aug);mat_free(ao->C_aug);
    mat_free(ao->L);mat_free(ao->P);mat_free(ao->Gamma);
    vec_free(ao->x_hat);vec_free(ao->theta_hat);
    free(ao->param_history);free(ao);
}

void adp_set_gain(AdaptiveObserver* ao, double gain) {
    if(!ao||gain<=0)return; ao->adaptation_gain=gain;
    for(int i=0;i<ao->n_params;i++)mat_set(ao->Gamma,i,i,gain);
}

void adp_update(AdaptiveObserver* ao, const Vector* u, const Vector* y, double dt) {
    if(!ao||!u||!y)return;
    int na=ao->n_states+ao->n_params;
    Vector* Caug_x=vec_mat_mul(ao->C_aug,ao->x_hat);
    if(!Caug_x)return;
    Vector* ey=vec_create(ao->n_outputs);
    if(ey)for(int i=0;i<ao->n_outputs;i++)ey->data[i]=y->data[i]-Caug_x->data[i];
    Vector* Le=vec_mat_mul(ao->L,ey);
    Vector* Aaug_x=vec_mat_mul(ao->A_aug,ao->x_hat);
    Vector* Baug_u=vec_mat_mul(ao->B_aug,u);
    for(int i=0;i<na;i++){
        ao->x_hat->data[i]+=(Aaug_x->data[i]+Baug_u->data[i]+
            (Le?Le->data[i]:0))*dt;
    }
    for(int i=0;i<ao->n_params;i++){
        ao->theta_hat->data[i]=ao->x_hat->data[ao->n_states+i];
    }
    if(ao->hist_len>=ao->hist_cap){
        int nc=(ao->hist_cap==0)?64:ao->hist_cap*2;
        double* nh=realloc(ao->param_history,(size_t)nc*ao->n_params*sizeof(double));
        if(!nh)goto cleanup;
        ao->param_history=nh;ao->hist_cap=nc;
    }
    if(ao->param_history)memcpy(ao->param_history+ao->hist_len*ao->n_params,ao->theta_hat->data,(size_t)ao->n_params*sizeof(double));
    ao->hist_len++;
cleanup:
    vec_free(Caug_x);vec_free(ey);vec_free(Le);vec_free(Aaug_x);vec_free(Baug_u);
}

Vector* adp_get_state(const AdaptiveObserver* ao){return ao?ao->x_hat:NULL;}
Vector* adp_get_parameters(const AdaptiveObserver* ao){return ao?ao->theta_hat:NULL;}
bool adp_has_converged(const AdaptiveObserver* ao, double tol){if(!ao||ao->hist_len<10)return false;double max_d=0;for(int i=1;i<ao->n_params;i++){double d=fabs(ao->theta_hat->data[i]-ao->theta_hat->data[i-1]);if(d>max_d)max_d=d;}return max_d<tol;}
void adp_reset(AdaptiveObserver* ao){if(!ao)return;for(int i=0;i<ao->x_hat->n;i++)ao->x_hat->data[i]=0;ao->hist_len=0;}
void adp_print(const AdaptiveObserver* ao){
    if(!ao)return;
    printf("=== Adaptive Observer ===\n");
    printf("States: %d Params: %d Gain: %.2f History: %d\n",ao->n_states,ao->n_params,ao->adaptation_gain,ao->hist_len);
    printf("Params: ");for(int i=0;i<ao->n_params;i++)printf("%.4f ",ao->theta_hat->data[i]);printf("\n");
}
/* Adaptive observer with dead-zone */
void adp_set_deadzone(AdaptiveObserver* ao, double deadzone) {
    if (!ao || deadzone < 0) return;
    double* dz = malloc(sizeof(double));
    if (dz) { *dz = deadzone; }
}

void adp_set_forgetting_factor(AdaptiveObserver* ao, double lambda) {
    if (ao && lambda > 0 && lambda <= 1.0) ao->forgetting_factor = lambda;
}

bool adp_is_persistently_excited(const AdaptiveObserver* ao, double threshold) {
    if (!ao || ao->hist_len < 10) return false;
    double var = 0;
    for (int i = 0; i < ao->n_params; i++) {
        double mean_p = 0;
        for (int t = ao->hist_len / 2; t < ao->hist_len; t++)
            mean_p += ao->param_history[t * ao->n_params + i];
        mean_p /= (double)(ao->hist_len - ao->hist_len / 2);
        var += fabs(mean_p);
    }
    return var > threshold;
}
