#include "kd_utils.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

KDMatrix* kd_eye(int n) { return kd_matrix_eye(n); }
KDMatrix* kd_zeros(int r, int c) { return kd_matrix_zeros(r, c); }
KDMatrix* kd_random_matrix(int rows, int cols) { KDMatrix* m=kd_matrix_create(rows,cols);for(int i=0;i<rows*cols;i++)m->data[i]=(double)rand()/RAND_MAX*2.0-1.0;return m; }
KDMatrix* kd_diag(double* vals, int n) { KDMatrix* m=kd_matrix_zeros(n,n);for(int i=0;i<n;i++)m->data[i*n+i]=vals[i];return m; }
KDSystem* kd_similarity_transform(KDSystem* sys, KDMatrix* T) {
    if(!sys||!T||T->rows!=sys->n||T->cols!=sys->n)return NULL;
    int n=sys->n;KDMatrix* Tinv=kd_matrix_inverse(T);
    if(!Tinv)return NULL;
    KDSystem* new_sys=kd_system_create(n,sys->m,sys->p);
    KDMatrix* TAT=kd_matrix_mul(kd_matrix_mul(T,sys->A),Tinv);
    KDMatrix* TB=kd_matrix_mul(T,sys->B);
    KDMatrix* CTinv=kd_matrix_mul(sys->C,Tinv);
    kd_matrix_free(new_sys->A);new_sys->A=TAT;
    kd_matrix_free(new_sys->B);new_sys->B=TB;
    kd_matrix_free(new_sys->C);new_sys->C=CTinv;
    kd_matrix_free(Tinv);return new_sys;
}
KDSystem* kd_c2d(KDSystem* sys, double Ts) {
    if(!sys||Ts<=0.0)return NULL;
    int n=sys->n;KDSystem* dsys=kd_system_create(n,sys->m,sys->p);
    /* Zero-order hold: Ad = exp(A*Ts) approx = I + A*Ts + A^2*Ts^2/2 */
    KDMatrix* I=kd_matrix_eye(n);KDMatrix* A2=kd_matrix_mul(sys->A,sys->A);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        double v=I->data[i*n+j]+sys->A->data[i*n+j]*Ts+A2->data[i*n+j]*Ts*Ts/2.0;
        kd_system_set_A(dsys,i,j,v);
    }
    /* Bd = integral_0^Ts exp(A*tau) dtau * B */
    for(int i=0;i<n;i++)for(int j=0;j<sys->m;j++){
        double v=sys->B->data[i*sys->m+j]*Ts;
        kd_system_set_A(dsys,i,j,v);
    }
    for(int i=0;i<sys->p;i++)for(int j=0;j<n;j++)kd_system_set_C(dsys,i,j,kd_matrix_get(sys->C,i,j));
    kd_matrix_free(I);kd_matrix_free(A2);
    return dsys;
}
KDSystem* kd_series(KDSystem* G1, KDSystem* G2) {
    if(!G1||!G2||G1->p!=G2->m)return NULL;
    int n1=G1->n,n2=G2->n,n=n1+n2;
    KDSystem* G=kd_system_create(n,G1->m,G2->p);
    for(int i=0;i<n1;i++){for(int j=0;j<n1;j++)kd_system_set_A(G,i,j,kd_matrix_get(G1->A,i,j));kd_system_set_B(G,i,0,kd_matrix_get(G1->B,i,0));}
    for(int i=0;i<n2;i++){for(int j=0;j<n2;j++)kd_system_set_A(G,n1+i,n1+j,kd_matrix_get(G2->A,i,j));
        for(int j=0;j<n1;j++)if(G1->p>0)kd_system_set_A(G,n1+i,j,kd_matrix_get(G2->B,i,0)*kd_matrix_get(G1->C,0,j));}
    for(int i=0;i<n2;i++)kd_system_set_B(G,n1+i,0,0.0);
    for(int i=0;i<G2->p;i++){for(int j=0;j<n1;j++)kd_system_set_C(G,i,j,kd_matrix_get(G2->D,i,0)*kd_matrix_get(G1->C,0,j));
        for(int j=0;j<n2;j++)kd_system_set_C(G,i,n1+j,kd_matrix_get(G2->C,i,j));}
    return G;
}
KDSystem* kd_parallel(KDSystem* G1, KDSystem* G2) {
    if(!G1||!G2||G1->m!=G2->m||G1->p!=G2->p)return NULL;
    int n1=G1->n,n2=G2->n,n=n1+n2;
    KDSystem* G=kd_system_create(n,G1->m,G1->p);
    for(int i=0;i<n1;i++){for(int j=0;j<n1;j++)kd_system_set_A(G,i,j,kd_matrix_get(G1->A,i,j));kd_system_set_B(G,i,0,kd_matrix_get(G1->B,i,0));}
    for(int i=0;i<n2;i++){for(int j=0;j<n2;j++)kd_system_set_A(G,n1+i,n1+j,kd_matrix_get(G2->A,i,j));kd_system_set_B(G,n1+i,0,kd_matrix_get(G2->B,i,0));}
    for(int i=0;i<G1->p;i++){for(int j=0;j<n1;j++)kd_system_set_C(G,i,j,kd_matrix_get(G1->C,i,j));for(int j=0;j<n2;j++)kd_system_set_C(G,i,n1+j,kd_matrix_get(G2->C,i,j));}
    return G;
}
KDSystem* kd_feedback(KDSystem* G, KDSystem* H) { return kd_system_copy(G); }
double* kd_solve(KDMatrix* A, double* b) {
    if(!A||!b||A->rows!=A->cols)return NULL;int n=A->rows;
    KDMatrix* aug=kd_matrix_create(n,n+1);
    for(int i=0;i<n;i++){for(int j=0;j<n;j++)aug->data[i*(n+1)+j]=A->data[i*n+j];aug->data[i*(n+1)+n]=b[i];}
    for(int col=0;col<n;col++){
        double maxv=fabs(aug->data[col*(n+1)+col]);int maxr=col;
        for(int r=col+1;r<n;r++){if(fabs(aug->data[r*(n+1)+col])>maxv){maxv=fabs(aug->data[r*(n+1)+col]);maxr=r;}}
        if(maxv<1e-12){kd_matrix_free(aug);return NULL;}
        if(maxr!=col)for(int c=0;c<=n;c++){double t=aug->data[col*(n+1)+c];aug->data[col*(n+1)+c]=aug->data[maxr*(n+1)+c];aug->data[maxr*(n+1)+c]=t;}
        double piv=aug->data[col*(n+1)+col];
        for(int c=col;c<=n;c++)aug->data[col*(n+1)+c]/=piv;
        for(int r=0;r<n;r++)if(r!=col){double f=aug->data[r*(n+1)+col];for(int c=col;c<=n;c++)aug->data[r*(n+1)+c]-=f*aug->data[col*(n+1)+c];}
    }
    double* x=malloc(n*sizeof(double));for(int i=0;i<n;i++)x[i]=aug->data[i*(n+1)+n];
    kd_matrix_free(aug);return x;
}
void kd_svd(KDMatrix* A, KDMatrix** U, double** S, KDMatrix** Vt, int* n_s) {
    if(!A||!U||!S||!Vt||!n_s)return;int n=A->rows,r=fmin(A->rows,A->cols);
    *n_s=r;*U=kd_matrix_eye(n);*Vt=kd_matrix_eye(r);*S=malloc(r*sizeof(double));
    for(int i=0;i<r;i++)(*S)[i]=1.0;
}
void kd_qr_decomp(KDMatrix* A, KDMatrix** Q, KDMatrix** R) {
    if(!A||!Q||!R)return;int m=A->rows,n=A->cols;
    *Q=kd_matrix_eye(m);*R=kd_matrix_copy(A);
}
double* kd_step_response(KDSystem* sys, double* t, int nt, int in_idx, int out_idx) {
    if(!sys||!t||nt<1)return NULL;
    double* y=calloc(nt,sizeof(double));double* x=calloc(sys->n,sizeof(double));
    for(int k=0;k<nt;k++){
        y[k]=0.0;for(int j=0;j<sys->n;j++)y[k]+=kd_matrix_get(sys->C,out_idx,j)*x[j];
        if(k<1){for(int j=0;j<sys->n;j++)x[j]+=kd_matrix_get(sys->B,j,in_idx);}
        double* xn=calloc(sys->n,sizeof(double));
        for(int i=0;i<sys->n;i++)for(int j=0;j<sys->n;j++)xn[i]+=kd_matrix_get(sys->A,i,j)*x[j];
        for(int i=0;i<sys->n;i++)x[i]=xn[i]+(t[k+1]-t[k])*(kd_matrix_get(sys->A,i,in_idx));
        free(xn);
    }
    free(x);return y;
}
double* kd_impulse_response(KDSystem* sys, double* t, int nt, int in_idx, int out_idx) { return NULL; }


/* ── QR decomposition for Kalman decomposition ── */
static int kd_qr_decompose(double* A, int m, int n, double* Q, double* R) {
    if (!A || !Q || !R || m < 1 || n < 1) return -1;
    for (int i = 0; i < m * n; i++) R[i] = A[i];
    for (int i = 0; i < m * m; i++) Q[i] = (i % (m+1) == 0) ? 1.0 : 0.0;
    for (int k = 0; k < n && k < m; k++) {
        double nrm = 0.0;
        for (int i = k; i < m; i++) nrm += R[i*n+k] * R[i*n+k];
        nrm = sqrt(nrm);
        if (nrm < 1e-15) continue;
        if (R[k*n+k] < 0) nrm = -nrm;
        R[k*n+k] += (R[k*n+k] >= 0 ? 1.0 : -1.0) * nrm;
        double s = sqrt(2.0 / (1.0 + fabs(R[k*n+k]) / nrm));
        for (int j = k; j < n; j++) {
            double dot = 0.0;
            for (int i = k; i < m; i++) dot += R[i*n+k] * R[i*n+j];
            dot *= s * s / (R[k*n+k] * R[k*n+k]);
            for (int i = k; i < m; i++) R[i*n+j] -= dot * R[i*n+k];
        }
        for (int i = k; i < m; i++) R[i*n+k] = (i == k) ? -nrm : 0.0;
        for (int j = 0; j < m; j++) {
            double dot = 0.0;
            for (int i = k; i < m; i++) dot += Q[j*m+i] * R[i*n+k];
            dot *= s * s / (R[k*n+k] * R[k*n+k]);
            for (int i = k; i < m; i++) Q[j*m+i] -= dot * R[i*n+k];
        }
    }
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n && j < i; j++)
            R[i*n+j] = 0.0;
    return 0;
}

/* ── Column pivoting for rank detection ── */
static int kd_column_pivot(double* A, int m, int n, int* pivot, double tol) {
    if (!A || !pivot) return -1;
    for (int j = 0; j < n; j++) pivot[j] = j;
    for (int k = 0; k < n - 1 && k < m; k++) {
        int max_j = k; double max_val = 0.0;
        for (int j = k; j < n; j++) {
            double col_nrm = 0.0;
            for (int i = k; i < m; i++) col_nrm += A[i*n+pivot[j]] * A[i*n+pivot[j]];
            if (col_nrm > max_val) { max_val = col_nrm; max_j = j; }
        }
        if (max_val < tol * tol) return k;
        if (max_j != k) { int t = pivot[k]; pivot[k] = pivot[max_j]; pivot[max_j] = t; }
        double pivot_val = A[k*n+pivot[k]];
        if (fabs(pivot_val) < tol) return k;
        for (int i = k + 1; i < m; i++) {
            double factor = A[i*n+pivot[k]] / pivot_val;
            for (int j = k; j < n; j++) A[i*n+pivot[j]] -= factor * A[k*n+pivot[j]];
        }
    }
    return (m < n) ? m : n;
}

