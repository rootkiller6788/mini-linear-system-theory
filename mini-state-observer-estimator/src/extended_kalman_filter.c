#include "extended_kalman_filter.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

ExtendedKalmanFilter* ekf_create(int n,int m,int p,
    void(*f)(const double*,const double*,double*,int,int),
    void(*h)(const double*,double*,int,int),
    void(*jf)(const double*,const double*,double*,int,int),
    void(*jh)(const double*,double*,int,int)){
    if(n<=0||!f||!h||!jf||!jh)return NULL;
    ExtendedKalmanFilter* ekf=calloc(1,sizeof(ExtendedKalmanFilter));
    if(!ekf)return NULL;
    ekf->n=n;ekf->m=m;ekf->p=p;
    ekf->F=mat_create(n,n);ekf->H=mat_create(p,n);
    ekf->P=mat_create_identity(n);ekf->K=mat_create(n,p);
    ekf->Q=mat_create_identity(n);ekf->R=mat_create_identity(p);
    ekf->I=mat_create_identity(n);ekf->x_hat=vec_create(n);
    ekf->f_func=f;ekf->h_func=h;ekf->jac_f=jf;ekf->jac_h=jh;
    if(!ekf->F||!ekf->H||!ekf->P||!ekf->K||!ekf->Q||!ekf->R||!ekf->I||!ekf->x_hat){ekf_free(ekf);return NULL;}
    return ekf;
}

void ekf_free(ExtendedKalmanFilter* ekf){
    if(!ekf)return;
    mat_free(ekf->F);mat_free(ekf->H);mat_free(ekf->P);mat_free(ekf->K);
    mat_free(ekf->Q);mat_free(ekf->R);mat_free(ekf->I);vec_free(ekf->x_hat);free(ekf);
}

void ekf_set_covariances(ExtendedKalmanFilter* ekf,const Matrix* Q,const Matrix* R,const Matrix* P0){
    if(!ekf)return;
    if(Q){mat_free(ekf->Q);ekf->Q=mat_copy(Q);}
    if(R){mat_free(ekf->R);ekf->R=mat_copy(R);}
    if(P0){mat_free(ekf->P);ekf->P=mat_copy(P0);}
}

void ekf_set_jacobians(ExtendedKalmanFilter* ekf,
    void(*jf)(const double*,const double*,double*,int,int),
    void(*jh)(const double*,double*,int,int)){
    if(ekf){ekf->jac_f=jf;ekf->jac_h=jh;}
}

void ekf_set_initial_state(ExtendedKalmanFilter* ekf,const Vector* x0){
    if(!ekf||!x0||x0->n!=ekf->n)return;
    memcpy(ekf->x_hat->data,x0->data,(size_t)ekf->n*sizeof(double));
    ekf->initialized=true;
}

void ekf_predict(ExtendedKalmanFilter* ekf,const Vector* u){
    if(!ekf||!ekf->initialized)return;
    ekf->f_func(ekf->x_hat->data,u?u->data:NULL,ekf->x_hat->data,ekf->n,ekf->m);
    ekf->jac_f(ekf->x_hat->data,u?u->data:NULL,ekf->F->data,ekf->n,ekf->m);
    Matrix* FP=mat_mul(ekf->F,ekf->P);Matrix* FT=mat_transpose(ekf->F);
    Matrix* FPFT=mat_mul(FP,FT);
    mat_free(ekf->P);ekf->P=mat_add(FPFT,ekf->Q);
    mat_free(FP);mat_free(FT);mat_free(FPFT);
}

void ekf_update(ExtendedKalmanFilter* ekf,const Vector* y){
    if(!ekf||!y||!ekf->initialized)return;
    ekf->jac_h(ekf->x_hat->data,ekf->H->data,ekf->n,ekf->p);
    Matrix* HT=mat_transpose(ekf->H);Matrix* PHT=mat_mul(ekf->P,HT);
    Matrix* HP=mat_mul(ekf->H,ekf->P);Matrix* HPHT=mat_mul(HP,HT);
    Matrix* S=mat_add(HPHT,ekf->R);Matrix* Si=mat_inverse(S);
    if(!Si)goto cleanup;
    mat_free(ekf->K);ekf->K=mat_mul(PHT,Si);
    double y_pred[16]={0};
    ekf->h_func(ekf->x_hat->data,y_pred,ekf->n,ekf->p);
    for(int i=0;i<ekf->p;i++){
        double innov=y->data[i]-y_pred[i];
        for(int j=0;j<ekf->n;j++)
            ekf->x_hat->data[j]+=ekf->K->data[j*ekf->p+i]*innov;
    }
    Matrix* KC=mat_mul(ekf->K,ekf->H);Matrix* IKC=mat_sub(ekf->I,KC);
    Matrix* Pn=mat_mul(IKC,ekf->P);
    mat_free(ekf->P);ekf->P=Pn;
    mat_free(KC);mat_free(IKC);ekf->k++;
cleanup:
    mat_free(HT);mat_free(PHT);mat_free(HP);mat_free(HPHT);mat_free(S);mat_free(Si);
}

void ekf_step(ExtendedKalmanFilter* ekf,const Vector* u,const Vector* y){ekf_predict(ekf,u);ekf_update(ekf,y);}
Vector* ekf_get_state(const ExtendedKalmanFilter* ekf){return ekf?ekf->x_hat:NULL;}
double ekf_get_covariance_trace(const ExtendedKalmanFilter* ekf){return ekf?mat_trace(ekf->P):DBL_MAX;}
bool ekf_has_converged(const ExtendedKalmanFilter* ekf,double tol){return ekf&&mat_trace(ekf->P)<tol;}

double ekf_innovation_norm(const ExtendedKalmanFilter* ekf,const Vector* y){
    if(!ekf||!y)return 0.0;
    double yp[16]={0};ekf->h_func(ekf->x_hat->data,yp,ekf->n,ekf->p);
    double n=0;for(int i=0;i<ekf->p;i++){double d=y->data[i]-yp[i];n+=d*d;}
    return sqrt(n);
}

void ekf_reset(ExtendedKalmanFilter* ekf){
    if(!ekf)return;
    for(int i=0;i<ekf->n;i++)ekf->x_hat->data[i]=0;
    mat_free(ekf->P);ekf->P=mat_create_identity(ekf->n);
    ekf->k=0;ekf->initialized=false;
}

void ekf_print(const ExtendedKalmanFilter* ekf){
    if(!ekf)return;
    printf("=== EKF: n=%d m=%d p=%d k=%d P_tr=%.6f ===\n",
           ekf->n,ekf->m,ekf->p,ekf->k,mat_trace(ekf->P));
}