#include "disturbance_observer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

DisturbanceObserver* dob_create(StateSpace* ss){
    if(!ss)return NULL;
    DisturbanceObserver* dob=calloc(1,sizeof(DisturbanceObserver));
    if(!dob)return NULL;
    dob->ss=ss; dob->n=ss->n_states; dob->m=ss->n_inputs; dob->dt=0.01;
    dob->L=mat_create(ss->n_inputs,ss->n_outputs);
    dob->B_pinv=mat_create(ss->n_inputs,ss->n_states);
    dob->d_hat=vec_create(ss->n_inputs);
    dob->x_hat=vec_create(ss->n_states);
    dob->z=vec_create(ss->n_inputs);
    dob->filter_gain=1.0; dob->bandwidth=10.0;
    if(!dob->L||!dob->B_pinv||!dob->d_hat||!dob->x_hat||!dob->z){dob_free(dob);return NULL;}
    /* Compute pseudo-inverse of B: B+ = (B'*B)^(-1)*B' */
    Matrix* BT=mat_transpose(ss->B); Matrix* BTB=mat_mul(BT,ss->B);
    Matrix* BTBi=mat_inverse(BTB);
    if(BTBi){Matrix* Bpinv=mat_mul(BTBi,BT);mat_free(dob->B_pinv);dob->B_pinv=Bpinv;}
    mat_free(BT);mat_free(BTB);mat_free(BTBi);
    return dob;
}

void dob_free(DisturbanceObserver* dob){
    if(!dob)return;
    mat_free(dob->L);mat_free(dob->B_pinv);
    vec_free(dob->d_hat);vec_free(dob->x_hat);vec_free(dob->z);free(dob);
}

int dob_design(DisturbanceObserver* dob,double bw){
    if(!dob||bw<=0)return -1;
    dob->bandwidth=bw;
    dob->filter_gain=bw;
    int p=dob->ss->n_outputs;
    for(int i=0;i<dob->m&&i<p;i++)mat_set(dob->L,i,i,bw*0.5);
    return 0;
}

void dob_set_filter_gain(DisturbanceObserver* dob,double gain){
    if(dob&&gain>0)dob->filter_gain=gain;
}

void dob_update(DisturbanceObserver* dob,const Vector* u,const Vector* y){
    if(!dob||!u||!y)return;
    Vector* Cx=vec_mat_mul(dob->ss->C,dob->x_hat); if(!Cx)return;
    Vector* ey=vec_create(y->n);
    if(ey)for(int i=0;i<y->n;i++)ey->data[i]=y->data[i]-Cx->data[i];
    Vector* Le=vec_mat_mul(dob->L,ey);
    /* Disturbance estimation: z_dot = -g*z + L*(y-C*x), d_hat = z */
    for(int i=0;i<dob->m;i++){
        dob->z->data[i]+=((Le?Le->data[i]:0)-dob->filter_gain*dob->z->data[i])*dob->dt;
        dob->d_hat->data[i]=dob->z->data[i];
    }
    /* State update with disturbance compensation */
    for(int i=0;i<dob->n;i++){
        double sum=0;
        for(int j=0;j<dob->m;j++)
            sum+=dob->ss->B->data[i*dob->m+j]*(u->data[j]+dob->d_hat->data[j]);
        dob->x_hat->data[i]+=sum*dob->dt;
    }
    vec_free(Cx);vec_free(ey);vec_free(Le);
}

Vector* dob_get_disturbance(const DisturbanceObserver* dob){return dob?dob->d_hat:NULL;}
Vector* dob_get_state(const DisturbanceObserver* dob){return dob?dob->x_hat:NULL;}

Vector* dob_compensate(const DisturbanceObserver* dob,const Vector* u){
    if(!dob||!u)return NULL;
    Vector* uc=vec_create(dob->m);
    if(uc)for(int i=0;i<dob->m;i++)uc->data[i]=u->data[i]-dob->d_hat->data[i];
    return uc;
}

Vector* dob_predict_disturbance(const DisturbanceObserver* dob,double horizon){
    if(!dob)return NULL;
    Vector* pred=vec_create(dob->m);
    if(pred){double decay=exp(-dob->filter_gain*horizon);
        for(int i=0;i<dob->m;i++)pred->data[i]=dob->d_hat->data[i]*decay;}
    return pred;
}

double dob_estimate_delay(const DisturbanceObserver* dob){
    return dob?1.0/dob->bandwidth:0.0;
}

double dob_disturbance_norm(const DisturbanceObserver* dob){return dob?vec_norm(dob->d_hat):0.0;}
bool dob_is_accurate(const DisturbanceObserver* dob,double tol){return dob&&vec_norm(dob->d_hat)<tol;}
bool dob_detect_disturbance_change(const DisturbanceObserver* dob,double threshold){return dob&&vec_norm(dob->d_hat)>threshold;}

void dob_reset(DisturbanceObserver* dob){
    if(!dob)return;
    for(int i=0;i<dob->m;i++)dob->d_hat->data[i]=0;
    for(int i=0;i<dob->n;i++)dob->x_hat->data[i]=0;
    for(int i=0;i<dob->m;i++)dob->z->data[i]=0;
}

void dob_print(const DisturbanceObserver* dob){
    if(!dob)return;
    printf("=== DOB: bw=%.1f g=%.2f |d|=%.4f ===\n",
           dob->bandwidth,dob->filter_gain,vec_norm(dob->d_hat));
}