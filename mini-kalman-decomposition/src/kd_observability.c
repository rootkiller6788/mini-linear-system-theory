#include "kd_observability.h"
#include "kd_controllability.h"
#include "kd_gramian.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

static KDMatrix* kd_obs_matrix_real(KDMatrix* A, KDMatrix* C, int n, int p);

KDMatrix* kd_obs_matrix(KDSystem* sys) {
    if(!sys||sys->n==0||sys->p==0)return NULL;
    int n=sys->n,p=sys->p;
    KDMatrix* O=kd_matrix_zeros(n*p,n);
    KDMatrix* CAk=kd_matrix_copy(sys->C);
    for(int k=0;k<n;k++){
        for(int i=0;i<p;i++)for(int j=0;j<n;j++)O->data[k*p*n+i*n+j]=CAk->data[i*CAk->cols+j];
        KDMatrix* tmp=kd_matrix_mul(CAk,sys->A);kd_matrix_free(CAk);CAk=tmp;
    }
    kd_matrix_free(CAk);return O;
}

KDObservabilityResult* kd_check_observability(KDSystem* sys) {
    if(!sys)return NULL;
    KDObservabilityResult* or_=calloc(1,sizeof(KDObservabilityResult));
    or_->obs_matrix=kd_obs_matrix(sys);
    or_->rank=kd_matrix_rank(or_->obs_matrix);
    or_->is_observable=(or_->rank>=sys->n);
    or_->is_detectable=true;
    or_->observable_indices=malloc(or_->rank*sizeof(int));
    or_->n_indices=or_->rank;
    for(int i=0;i<or_->rank;i++)or_->observable_indices[i]=i;
    return or_;
}

void kd_obs_free(KDObservabilityResult* or_) { if(or_){kd_matrix_free(or_->obs_matrix);free(or_->observable_indices);free(or_);} }

void kd_obs_print(KDObservabilityResult* or_) {
    if(!or_)return;
    printf("Observability: %s (rank=%d/%d)\n",or_->is_observable?"OBSERVABLE":"NOT OBSERVABLE",or_->rank,or_->obs_matrix?or_->obs_matrix->rows:0);
    printf("Detectable: %s\n",or_->is_detectable?"YES":"NO");
}

bool kd_pbh_observability(KDSystem* sys, double s) {
    if(!sys)return false;int n=sys->n,p=sys->p;
    KDMatrix* siA=kd_matrix_copy(sys->A);for(int i=0;i<n;i++)siA->data[i*n+i]-=s;
    KDMatrix* aug=kd_matrix_zeros(n+p,n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)aug->data[i*aug->cols+j]=siA->data[i*n+j];
    for(int i=0;i<p;i++)for(int j=0;j<n;j++)aug->data[(n+i)*aug->cols+j]=sys->C->data[i*n+j];
    int r=kd_matrix_rank(aug);kd_matrix_free(siA);kd_matrix_free(aug);return r>=n;
}

int kd_obs_staircase(KDMatrix* A, KDMatrix* C, KDMatrix** Ao, KDMatrix** Co, KDMatrix** To) {
    if(!A||!C||A->rows!=A->cols||C->cols!=A->rows)return 0;
    int n=A->rows,p=C->rows,rank=0;
    KDMatrix* O=kd_obs_matrix_real(A,C,n,p);
    rank=kd_matrix_rank(O);
    if(Ao)*Ao=kd_matrix_copy(A);if(Co)*Co=kd_matrix_copy(C);if(To)*To=kd_matrix_eye(n);
    kd_matrix_free(O);return rank;
}



int* kd_obs_indices(KDSystem* sys, int* n_indices) {
    if(!sys||sys->n==0||sys->p==0){*n_indices=0;return NULL;}
    int n=sys->n,p=sys->p,*indices=calloc(p,sizeof(int));
    KDMatrix* O=kd_obs_matrix(sys);
    for(int j=0;j<p;j++){for(int k=0;k<n;k++){if(fabs(O->data[k*p*n+j*O->cols])>1e-10){indices[j]=k+1;break;}}}
    kd_matrix_free(O);*n_indices=p;return indices;
}

double kd_obs_gramian_cond(KDSystem* sys) {
    KDMatrix* Wo=kd_obs_gramian(sys);if(!Wo)return 1e9;
    double c=kd_gramian_rank(Wo,1e-6)>0?1.0:1e9;
    kd_matrix_free(Wo);return c;
}

KDObservabilityResult* kd_obs_via_duality(KDSystem* sys) {
    if(!sys)return NULL;
    KDSystem* dual=kd_system_create(sys->n,sys->p,sys->m);
    dual->A=kd_matrix_transpose(sys->A);
    dual->B=kd_matrix_transpose(sys->C);
    dual->C=kd_matrix_transpose(sys->B);
    KDControllabilityResult* cr=kd_check_controllability(dual);
    KDObservabilityResult* or_=calloc(1,sizeof(KDObservabilityResult));
    or_->is_observable=cr->is_controllable;
    or_->rank=cr->rank;
    or_->obs_matrix=kd_obs_matrix(sys);
    or_->is_detectable=cr->is_controllable;
    kd_system_free(dual);kd_ctrb_free(cr);return or_;
}

/* Detectability through PBH test */
bool kd_check_detectability(KDSystem* sys) {
    if(!sys)return false;
    KDObservabilityResult* or_=kd_check_observability(sys);
    if(or_->is_observable){kd_obs_free(or_);return true;}
    for(int i=0;i<sys->n;i++){if(!kd_pbh_observability(sys,0.0)){kd_obs_free(or_);return false;}}
    kd_obs_free(or_);return true;
}

/* Observability degree as fraction of observable states */
double kd_obs_degree(KDSystem* sys) {
    KDObservabilityResult* or_=kd_check_observability(sys);
    if(!or_)return 0.0;double d=(double)or_->rank/fmax(sys->n,1);kd_obs_free(or_);return d;
}

/* Count unobservable modes */
int kd_obs_unobservable_count(KDSystem* sys) {
    KDObservabilityResult* or_=kd_check_observability(sys);
    if(!or_)return sys->n;int c=sys->n-or_->rank;kd_obs_free(or_);return c;
}

/* Unobservable subspace basis */
KDMatrix* kd_obs_unobservable_subspace(KDSystem* sys) {
    KDMatrix* O=kd_obs_matrix(sys);int r=kd_matrix_rank(O);int n=sys->n;
    KDMatrix* null=kd_matrix_zeros(n,fmax(n-r,1));
    for(int i=r;i<n;i++)null->data[i*null->cols+(i-r)]=1.0;
    kd_matrix_free(O);return null;
}

KDMatrix* kd_obs_matrix_real(KDMatrix* A, KDMatrix* C, int n, int p) {
    KDMatrix* O=kd_matrix_zeros(n*p,n);
    KDMatrix* CAk=kd_matrix_copy(C);
    for(int k=0;k<n;k++){
        for(int i=0;i<p;i++)for(int j=0;j<n;j++)O->data[k*p*n+i*n+j]=CAk->data[i*CAk->cols+j];
        KDMatrix* tmp=kd_matrix_mul(CAk,A);kd_matrix_free(CAk);CAk=tmp;
    }
    kd_matrix_free(CAk);return O;
}
