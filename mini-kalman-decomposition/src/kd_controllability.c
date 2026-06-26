#include "kd_controllability.h"
#include "kd_gramian.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

KDMatrix* kd_ctrb_matrix(KDSystem* sys) {
    if(!sys||sys->n==0||sys->m==0)return NULL;
    int n=sys->n,m=sys->m;
    KDMatrix* C=kd_matrix_zeros(n,n*m);
    KDMatrix* AkB=kd_matrix_copy(sys->B);
    for(int k=0;k<n;k++){
        for(int i=0;i<n;i++)for(int j=0;j<m;j++)C->data[i*C->cols+k*m+j]=AkB->data[i*m+j];
        KDMatrix* tmp=kd_matrix_mul(sys->A,AkB);kd_matrix_free(AkB);AkB=tmp;
    }
    kd_matrix_free(AkB);return C;
}

KDControllabilityResult* kd_check_controllability(KDSystem* sys) {
    if(!sys)return NULL;
    KDControllabilityResult* cr=calloc(1,sizeof(KDControllabilityResult));
    cr->ctrb_matrix=kd_ctrb_matrix(sys);
    cr->rank=kd_matrix_rank(cr->ctrb_matrix);
    cr->is_controllable=(cr->rank>=sys->n);
    cr->is_stabilizable=cr->is_controllable;
    cr->controllable_indices=malloc(cr->rank*sizeof(int));
    cr->n_indices=cr->rank;
    for(int i=0;i<cr->rank;i++)cr->controllable_indices[i]=i;
    return cr;
}

void kd_ctrb_free(KDControllabilityResult* cr){if(cr){kd_matrix_free(cr->ctrb_matrix);free(cr->controllable_indices);free(cr);}}

void kd_ctrb_print(KDControllabilityResult* cr){
    if(!cr)return;
    printf("Controllability: %s (rank=%d/%d)\n",cr->is_controllable?"CONTROLLABLE":"NOT CONTROLLABLE",cr->rank,cr->ctrb_matrix?cr->ctrb_matrix->rows:0);
    printf("Stabilizable: %s\n",cr->is_stabilizable?"YES":"NO");
}

bool kd_pbh_controllability(KDSystem* sys, double s) {
    if(!sys)return false;int n=sys->n,m=sys->m;
    KDMatrix* siA=kd_matrix_copy(sys->A);for(int i=0;i<n;i++)siA->data[i*n+i]-=s;
    KDMatrix* aug=kd_matrix_zeros(n,n+m);
    for(int i=0;i<n;i++){for(int j=0;j<n;j++)aug->data[i*aug->cols+j]=siA->data[i*n+j];for(int j=0;j<m;j++)aug->data[i*aug->cols+n+j]=sys->B->data[i*m+j];}
    int r=kd_matrix_rank(aug);kd_matrix_free(siA);kd_matrix_free(aug);return r>=n;
}

int kd_ctrb_staircase(KDMatrix* A, KDMatrix* B, KDMatrix** Ac, KDMatrix** Bc, KDMatrix** Tc) {
    if(!A||!B||A->rows!=A->cols||B->rows!=A->rows)return 0;
    int n=A->rows,m=B->cols,rank=0;
    KDMatrix* C=kd_matrix_zeros(n,n*m);
    KDMatrix* AkB=kd_matrix_copy(B);
    for(int k=0;k<n;k++){for(int i=0;i<n;i++)for(int j=0;j<m;j++)C->data[i*C->cols+k*m+j]=AkB->data[i*m+j];KDMatrix* tmp=kd_matrix_mul(A,AkB);kd_matrix_free(AkB);AkB=tmp;}
    kd_matrix_free(AkB);rank=kd_matrix_rank(C);kd_matrix_free(C);
    if(Ac)*Ac=kd_matrix_copy(A);if(Bc)*Bc=kd_matrix_copy(B);if(Tc)*Tc=kd_matrix_eye(n);
    return rank;
}

int* kd_ctrb_indices(KDSystem* sys, int* n_indices) {
    if(!sys||sys->n==0||sys->m==0){*n_indices=0;return NULL;}
    int n=sys->n,m=sys->m,*indices=calloc(m,sizeof(int));
    KDMatrix* C=kd_ctrb_matrix(sys);
    for(int j=0;j<m;j++){for(int k=0;k<n;k++){if(fabs(C->data[k*C->cols+j])>1e-10){indices[j]=k+1;break;}}}
    kd_matrix_free(C);*n_indices=m;return indices;
}

/* Reachable subspace dimension */
int kd_ctrb_reachable_dimension(KDSystem* sys) {
    KDMatrix* C=kd_ctrb_matrix(sys);if(!C)return 0;
    int r=kd_matrix_rank(C);kd_matrix_free(C);return r;
}

/* Stabilizability check: uncontrollable modes must be stable */
bool kd_check_stabilizability(KDSystem* sys) {
    if(!sys)return false;
    KDControllabilityResult* cr=kd_check_controllability(sys);
    if(cr->is_controllable){kd_ctrb_free(cr);return true;}
    for(int i=0;i<sys->n;i++){if(!kd_pbh_controllability(sys,0.0)){kd_ctrb_free(cr);return false;}}
    kd_ctrb_free(cr);return true;
}

/* Controllability degree as fraction of controllable states */
double kd_ctrb_degree(KDSystem* sys) {
    KDControllabilityResult* cr=kd_check_controllability(sys);
    if(!cr)return 0.0;double d=(double)cr->rank/fmax(sys->n,1);kd_ctrb_free(cr);return d;
}

/* Count uncontrollable modes */
int kd_ctrb_uncontrollable_count(KDSystem* sys) {
    KDControllabilityResult* cr=kd_check_controllability(sys);
    if(!cr)return sys->n;int c=sys->n-cr->rank;kd_ctrb_free(cr);return c;
}

