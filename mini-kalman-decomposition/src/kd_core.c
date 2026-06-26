#include "kd_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* Matrix operations */
KDMatrix* kd_matrix_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    KDMatrix* m = calloc(1, sizeof(KDMatrix));
    if (!m) return NULL;
    m->rows = rows; m->cols = cols; m->capacity = rows * cols;
    m->data = calloc(m->capacity, sizeof(double));
    return m;
}
void kd_matrix_free(KDMatrix* m) { if(m){free(m->data);free(m);} }
void kd_matrix_set(KDMatrix* m, int i, int j, double val) { if(m&&i>=0&&i<m->rows&&j>=0&&j<m->cols)m->data[i*m->cols+j]=val; }
double kd_matrix_get(KDMatrix* m, int i, int j) { return (m&&i>=0&&i<m->rows&&j>=0&&j<m->cols)?m->data[i*m->cols+j]:0.0; }
KDMatrix* kd_matrix_eye(int n) { KDMatrix* m=kd_matrix_create(n,n); for(int i=0;i<n;i++)kd_matrix_set(m,i,i,1.0);return m; }
KDMatrix* kd_matrix_zeros(int rows, int cols) { return kd_matrix_create(rows,cols); }
KDMatrix* kd_matrix_copy(KDMatrix* src) {
    if(!src)return NULL;
    KDMatrix* dst=kd_matrix_create(src->rows,src->cols);
    memcpy(dst->data,src->data,src->rows*src->cols*sizeof(double));
    return dst;
}
void kd_matrix_print(KDMatrix* m) {
    if(!m)return;printf("Matrix %dx%d:\n",m->rows,m->cols);
    for(int i=0;i<m->rows;i++){for(int j=0;j<m->cols;j++)printf("%8.4f ",m->data[i*m->cols+j]);printf("\n");}
}
void kd_matrix_print_sub(KDMatrix* m, int r0, int c0, int rows, int cols) {
    if(!m)return;
    for(int i=r0;i<r0+rows&&i<m->rows;i++){for(int j=c0;j<c0+cols&&j<m->cols;j++)printf("%8.4f ",m->data[i*m->cols+j]);printf("\n");}
}

/* System API */
KDSystem* kd_system_create(int n, int m, int p) {
    if(n<=0||m<0||p<0)return NULL;
    KDSystem* sys=calloc(1,sizeof(KDSystem));
    if(!sys)return NULL;
    sys->n=n;sys->m=m;sys->p=p;
    sys->A=kd_matrix_zeros(n,n);sys->B=kd_matrix_zeros(n,m);sys->C=kd_matrix_zeros(p,n);sys->D=kd_matrix_zeros(p,m);
    return sys;
}
void kd_system_free(KDSystem* sys) { if(sys){kd_matrix_free(sys->A);kd_matrix_free(sys->B);kd_matrix_free(sys->C);kd_matrix_free(sys->D);free(sys);} }
void kd_system_set_A(KDSystem* s, int i, int j, double v) { kd_matrix_set(s->A,i,j,v); }
void kd_system_set_B(KDSystem* s, int i, int j, double v) { kd_matrix_set(s->B,i,j,v); }
void kd_system_set_C(KDSystem* s, int i, int j, double v) { kd_matrix_set(s->C,i,j,v); }
void kd_system_print(KDSystem* s) {
    if(!s)return;printf("System: n=%d m=%d p=%d\nA:\n",s->n,s->m,s->p);kd_matrix_print(s->A);printf("B:\n");kd_matrix_print(s->B);
    printf("C:\n");kd_matrix_print(s->C);if(s->p>0&&s->m>0){printf("D:\n");kd_matrix_print(s->D);}
}
KDSystem* kd_system_copy(KDSystem* src) {
    if(!src)return NULL;
    KDSystem* dst=kd_system_create(src->n,src->m,src->p);
    kd_matrix_free(dst->A);dst->A=kd_matrix_copy(src->A);
    kd_matrix_free(dst->B);dst->B=kd_matrix_copy(src->B);
    kd_matrix_free(dst->C);dst->C=kd_matrix_copy(src->C);
    kd_matrix_free(dst->D);dst->D=kd_matrix_copy(src->D);
    return dst;
}

/* Matrix arithmetic */
KDMatrix* kd_matrix_mul(KDMatrix* A, KDMatrix* B) {
    if(!A||!B||A->cols!=B->rows)return NULL;
    KDMatrix* C=kd_matrix_zeros(A->rows,B->cols);
    for(int i=0;i<A->rows;i++)for(int k=0;k<A->cols;k++){double aik=A->data[i*A->cols+k];for(int j=0;j<B->cols;j++)C->data[i*C->cols+j]+=aik*B->data[k*B->cols+j];}
    return C;
}
KDMatrix* kd_matrix_add(KDMatrix* A, KDMatrix* B) {
    if(!A||!B||A->rows!=B->rows||A->cols!=B->cols)return NULL;
    KDMatrix* C=kd_matrix_create(A->rows,A->cols);
    for(int i=0;i<A->rows*A->cols;i++)C->data[i]=A->data[i]+B->data[i];
    return C;
}
KDMatrix* kd_matrix_sub(KDMatrix* A, KDMatrix* B) {
    if(!A||!B||A->rows!=B->rows||A->cols!=B->cols)return NULL;
    KDMatrix* C=kd_matrix_create(A->rows,A->cols);
    for(int i=0;i<A->rows*A->cols;i++)C->data[i]=A->data[i]-B->data[i];
    return C;
}
KDMatrix* kd_matrix_transpose(KDMatrix* A) {
    if(!A)return NULL;
    KDMatrix* T=kd_matrix_create(A->cols,A->rows);
    for(int i=0;i<A->rows;i++)for(int j=0;j<A->cols;j++)T->data[j*T->cols+i]=A->data[i*A->cols+j];
    return T;
}

/* Gaussian elimination with partial pivoting for rank, det, inverse */
static int ge_elim(KDMatrix* A, double* det, int* pivot, int* rank) {
    int n=A->rows,m=fmin(A->rows,A->cols);
    if(det)*det=1.0;*rank=0;
    if(pivot)for(int i=0;i<n;i++)pivot[i]=i;
    for(int col=0;col<m&&col<n;col++){
        double maxv=fabs(A->data[col*A->cols+col]);int maxr=col;
        for(int r=col+1;r<n;r++){if(fabs(A->data[r*A->cols+col])>maxv){maxv=fabs(A->data[r*A->cols+col]);maxr=r;}}
        if(maxv<1e-12)continue;
        if(maxr!=col){
            for(int c=0;c<A->cols;c++){double t=A->data[col*A->cols+c];A->data[col*A->cols+c]=A->data[maxr*A->cols+c];A->data[maxr*A->cols+c]=t;}
            if(pivot){int t=pivot[col];pivot[col]=pivot[maxr];pivot[maxr]=t;}
            if(det)*det=-*det;
        }
        double piv=A->data[col*A->cols+col];
        if(det)*det*=piv;
        (*rank)++;
        for(int r=col+1;r<n;r++){double f=A->data[r*A->cols+col]/piv;A->data[r*A->cols+col]=0.0;for(int c=col+1;c<A->cols;c++)A->data[r*A->cols+c]-=f*A->data[col*A->cols+c];}
    }
    return *rank;
}
int kd_matrix_rank(KDMatrix* M) {
    if(!M)return 0;
    KDMatrix* A=kd_matrix_copy(M);
    int rank=0;double det;
    ge_elim(A,&det,NULL,&rank);
    kd_matrix_free(A);
    return rank;
}
double kd_matrix_det(KDMatrix* M) {
    if(!M||M->rows!=M->cols)return 0.0;
    KDMatrix* A=kd_matrix_copy(M);
    double det;int rank;
    ge_elim(A,&det,NULL,&rank);
    kd_matrix_free(A);
    return (rank==M->rows)?det:0.0;
}
KDMatrix* kd_matrix_inverse(KDMatrix* M) {
    if(!M||M->rows!=M->cols)return NULL;
    int n=M->rows;
    KDMatrix* aug=kd_matrix_create(n,2*n);
    for(int i=0;i<n;i++){for(int j=0;j<n;j++)aug->data[i*2*n+j]=M->data[i*n+j];aug->data[i*2*n+n+i]=1.0;}
    /* Forward elimination */
    for(int col=0;col<n;col++){
        double maxv=fabs(aug->data[col*2*n+col]);int maxr=col;
        for(int r=col+1;r<n;r++){if(fabs(aug->data[r*2*n+col])>maxv){maxv=fabs(aug->data[r*2*n+col]);maxr=r;}}
        if(maxv<1e-12){kd_matrix_free(aug);return NULL;}
        if(maxr!=col)for(int c=0;c<2*n;c++){double t=aug->data[col*2*n+c];aug->data[col*2*n+c]=aug->data[maxr*2*n+c];aug->data[maxr*2*n+c]=t;}
        double piv=aug->data[col*2*n+col];
        for(int c=0;c<2*n;c++)aug->data[col*2*n+c]/=piv;
        for(int r=0;r<n;r++)if(r!=col){double f=aug->data[r*2*n+col];for(int c=0;c<2*n;c++)aug->data[r*2*n+c]-=f*aug->data[col*2*n+c];}
    }
    KDMatrix* inv=kd_matrix_create(n,n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)inv->data[i*n+j]=aug->data[i*2*n+n+j];
    kd_matrix_free(aug);
    return inv;
}
KDMatrix* kd_matrix_concat_horiz(KDMatrix* A, KDMatrix* B) {
    if(!A||!B||A->rows!=B->rows)return NULL;
    KDMatrix* C=kd_matrix_zeros(A->rows,A->cols+B->cols);
    for(int i=0;i<A->rows;i++){for(int j=0;j<A->cols;j++)C->data[i*C->cols+j]=A->data[i*A->cols+j];for(int j=0;j<B->cols;j++)C->data[i*C->cols+A->cols+j]=B->data[i*B->cols+j];}
    return C;
}
KDMatrix* kd_matrix_concat_vert(KDMatrix* A, KDMatrix* B) {
    if(!A||!B||A->cols!=B->cols)return NULL;
    KDMatrix* C=kd_matrix_zeros(A->rows+B->rows,A->cols);
    for(int i=0;i<A->rows;i++)for(int j=0;j<A->cols;j++)C->data[i*C->cols+j]=A->data[i*A->cols+j];
    for(int i=0;i<B->rows;i++)for(int j=0;j<B->cols;j++)C->data[(A->rows+i)*C->cols+j]=B->data[i*B->cols+j];
    return C;
}
