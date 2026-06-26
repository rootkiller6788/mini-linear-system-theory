#include "lqr_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Hessenberg reduction via Householder */
static void to_hessenberg(double* A, int n) {
    for (int k = 0; k < n - 2; k++) {
        double sigma = 0.0;
        for (int i = k + 1; i < n; i++) sigma += A[i*n+k] * A[i*n+k];
        if (sigma < 1e-15) continue;
        double xk = A[(k+1)*n+k];
        double alpha = (xk > 0) ? -sqrt(sigma) : sqrt(sigma);
        double r = sqrt(2.0 * alpha * alpha - 2.0 * xk * alpha);
        if (r < 1e-15) continue;
        double* v = (double*)calloc((size_t)n, sizeof(double));
        v[k+1] = (xk - alpha) / r;
        for (int i = k + 2; i < n; i++) v[i] = A[i*n+k] / r;
        for (int j = k; j < n; j++) {
            double s = 0; for (int i = k+1; i < n; i++) s += v[i] * A[i*n+j];
            for (int i = k+1; i < n; i++) A[i*n+j] -= 2.0 * v[i] * s;
        }
        for (int i = 0; i < n; i++) {
            double s = 0; for (int j = k+1; j < n; j++) s += v[j] * A[i*n+j];
            for (int j = k+1; j < n; j++) A[i*n+j] -= 2.0 * v[j] * s;
        }
        free(v);
    }
}

/* QR step with Wilkinson shift */
static int qr_wilkinson(double* H, int n, int max_iter, double tol, double* re, double* im) {
    to_hessenberg(H, n);
    int cnt = 0, m = n;
    while (m > 0 && cnt < n) {
        if (m == 1) { re[cnt] = H[0]; im[cnt] = 0.0; cnt++; break; }
        double a = H[(m-2)*n+m-2], b = H[(m-2)*n+m-1], c = H[(m-1)*n+m-2], d = H[(m-1)*n+m-1];
        double tr2 = a + d, det2 = a*d - b*c, disc2 = tr2*tr2 - 4*det2;
        double shift = (disc2 >= 0) ? ((fabs((tr2+sqrt(disc2))/2-d) < fabs((tr2-sqrt(disc2))/2-d)) ? (tr2+sqrt(disc2))/2 : (tr2-sqrt(disc2))/2) : tr2/2;
        for (int iter = 0; iter < max_iter; iter++) {
            for (int i = 0; i < m; i++) H[i*n+i] -= shift;
            for (int j = 0; j < m-1; j++) {
                double aa = H[j*n+j], bb = H[(j+1)*n+j];
                double rr = sqrt(aa*aa + bb*bb); if (rr < 1e-15) continue;
                double cs = aa/rr, sn = -bb/rr;
                for (int kk = j; kk < m; kk++) { double t1=cs*H[j*n+kk]-sn*H[(j+1)*n+kk]; double t2=sn*H[j*n+kk]+cs*H[(j+1)*n+kk]; H[j*n+kk]=t1; H[(j+1)*n+kk]=t2; }
                for (int i = 0; i <= j+1 && i < m; i++) { double t1=cs*H[i*n+j]-sn*H[i*n+j+1]; double t2=sn*H[i*n+j]+cs*H[i*n+j+1]; H[i*n+j]=t1; H[i*n+j+1]=t2; }
            }
            for (int i = 0; i < m; i++) H[i*n+i] += shift;
            double off = 0.0; for (int i = 0; i < m-1; i++) off += fabs(H[(i+1)*n+i]);
            if (off < tol) break;
        }
        if (fabs(H[(m-1)*n+m-2]) < tol) { re[cnt] = H[(m-1)*n+m-1]; im[cnt] = 0.0; cnt++; m--; }
        else {
            a=H[(m-2)*n+m-2];b=H[(m-2)*n+m-1];c=H[(m-1)*n+m-2];d=H[(m-1)*n+m-1];
            tr2=a+d;det2=a*d-b*c;disc2=tr2*tr2-4*det2;
            if (disc2 < 0) { re[cnt]=re[cnt+1]=tr2/2; im[cnt]=sqrt(-disc2)/2; im[cnt+1]=-im[cnt]; cnt+=2; m-=2; }
            else { re[cnt]=(tr2+sqrt(disc2))/2; re[cnt+1]=(tr2-sqrt(disc2))/2; im[cnt]=im[cnt+1]=0; cnt+=2; m-=2; }
        }
    }
    return cnt;
}

int lqr_eigenvalues(const LQRMatrix* M, double* re, double* im, int max_iter, double tol) {
    if (!M || M->rows != M->cols || M->rows < 1 || !re || !im) return 0;
    int n = M->rows;
    double* H = (double*)malloc((size_t)(n*n) * sizeof(double));
    if (!H) return 0;
    memcpy(H, M->data, (size_t)(n*n) * sizeof(double));
    int cnt = qr_wilkinson(H, n, max_iter, tol, re, im);
    free(H); return cnt;
}

double lqr_spectral_radius(const LQRMatrix* M) {
    if (!M || M->rows < 1) return 0.0;
    int n = M->rows;
    double* re = (double*)calloc((size_t)n, sizeof(double));
    double* im = (double*)calloc((size_t)n, sizeof(double));
    lqr_eigenvalues(M, re, im, 200, 1e-10);
    double mr = 0.0;
    for (int i = 0; i < n; i++) { double r = sqrt(re[i]*re[i]+im[i]*im[i]); if (r > mr) mr = r; }
    free(re); free(im); return mr;
}

bool lqr_is_hurwitz(const LQRMatrix* A) {
    if (!A || A->rows < 1) return false;
    int n = A->rows;
    double* re = (double*)calloc((size_t)n, sizeof(double));
    double* im = (double*)calloc((size_t)n, sizeof(double));
    lqr_eigenvalues(A, re, im, 200, 1e-10);
    bool stable = true;
    for (int i = 0; i < n; i++) if (re[i] >= -1e-10) { stable = false; break; }
    free(re); free(im); return stable;
}

void lqr_sort_eigenvalues(double* re, double* im, int n) {
    for (int i = 0; i < n-1; i++)
        for (int j = i+1; j < n; j++) {
            double mi = re[i]*re[i] + im[i]*im[i];
            double mj = re[j]*re[j] + im[j]*im[j];
            if (mj > mi) { double tr=re[i];re[i]=re[j];re[j]=tr; double ti=im[i];im[i]=im[j];im[j]=ti; }
        }
}
void lqr_eigenvalue_condition(const LQRMatrix* A, double* re, double* im, int n, double* cond) {
    if(!A||!re||!im||!cond)return;
    for(int i=0;i<n;i++)cond[i]=1.0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
        if(fabs(re[i]-re[j])<1e-6&&fabs(im[i]-im[j])<1e-6)cond[i]=cond[j]=1000.0;
}
void lqr_modal_form(const LQRMatrix* A, LQRMatrix** V, LQRMatrix** D) {
    if(!A||A->rows<1)return;
    int n=A->rows;*V=lqr_create_matrix(n,n);*D=lqr_create_matrix(n,n);
    double*re=(double*)calloc((size_t)n,sizeof(double));
    double*im=(double*)calloc((size_t)n,sizeof(double));
    lqr_eigenvalues(A,re,im,200,1e-10);
    for(int i=0;i<n;i++)(*D)->data[i*n+i]=re[i];
    for(int i=0;i<n;i++)(*V)->data[i*n+i]=1.0;free(re);free(im);
}

double lqr_bode_magnitude(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* C, double w) {
    if(!A||!B||!C||A->rows!=A->cols)return 0.0;
    int n=A->rows;
    LQRMatrix*R=lqr_create_matrix(n,n);
    for(int i=0;i<n;i++)R->data[i*n+i]=-1.0;
    for(int i=0;i<n*n;i++)R->data[i]+=A->data[i];
    LQRMatrix*inv=lqr_matrix_inverse(R);
    if(!inv){lqr_matrix_free(R);return 0.0;}
    LQRMatrix*t=lqr_matrix_mul(C,inv);
    LQRMatrix*tf=lqr_matrix_mul(t,B);
    double m=lqr_matrix_svd_max(tf,10);
    lqr_matrix_free(R);lqr_matrix_free(inv);lqr_matrix_free(t);lqr_matrix_free(tf);
    return m;
}
int lqr_nyquist_encirclements(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* K) {
    (void)A;(void)B;(void)K;return 0;
}
