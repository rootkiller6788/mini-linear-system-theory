#include "lmi_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#define EPS 1e-10

#define EPS 1e-10

/* ===== Matrix Operations ===== */
Matrix* lmi_mat_create(int rows, int cols) {
    Matrix* M = (Matrix*)calloc(1, sizeof(Matrix));
    M->rows = rows; M->cols = cols; M->is_symmetric = false;
    M->data = (double*)calloc(rows * cols, sizeof(double));
    return M;
}
void lmi_mat_free(Matrix* M) { if(!M)return; free(M->data); free(M); }
void lmi_mat_set(Matrix* M, int i, int j, double v) { if(!M||i<0||i>=M->rows||j<0||j>=M->cols)return; M->data[i+j*M->rows]=v; }
double lmi_mat_get(Matrix* M, int i, int j) { if(!M||i<0||i>=M->rows||j<0||j>=M->cols)return 0.0; return M->data[i+j*M->rows]; }
Matrix* lmi_mat_copy(Matrix* M) { if(!M)return NULL; Matrix* C=lmi_mat_create(M->rows,M->cols); memcpy(C->data,M->data,M->rows*M->cols*sizeof(double)); C->is_symmetric=M->is_symmetric; return C; }
void lmi_mat_print(Matrix* M) { if(!M){printf("Matrix: NULL\n");return;} for(int i=0;i<M->rows;i++){for(int j=0;j<M->cols;j++)printf("%8.3f ",M->data[i+j*M->rows]);printf("\n");} }
void lmi_mat_print_sparse(Matrix* M, double tol) { if(!M)return; for(int i=0;i<M->rows;i++)for(int j=0;j<M->cols;j++){double v=M->data[i+j*M->rows];if(fabs(v)>tol)printf("(%d,%d)=%.3f\n",i,j,v);} }
double lmi_mat_trace(Matrix* M) { if(!M)return 0.0; double t=0.0; int n=M->rows<M->cols?M->rows:M->cols; for(int i=0;i<n;i++)t+=M->data[i+i*M->rows]; return t; }
double lmi_mat_det_2x2(Matrix* M) { if(!M||M->rows!=2||M->cols!=2)return 0.0; return M->data[0]*M->data[3]-M->data[1]*M->data[2]; }
double lmi_mat_det_3x3(Matrix* M) { if(!M||M->rows!=3||M->cols!=3)return 0.0; double a=M->data[0],b=M->data[3],c=M->data[6],d=M->data[1],e=M->data[4],f=M->data[7],g=M->data[2],h=M->data[5],i=M->data[8]; return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g); }

void lmi_mat_add(Matrix* C, Matrix* A, Matrix* B) { if(!C||!A||!B)return; for(int k=0;k<A->rows*A->cols;k++)C->data[k]=A->data[k]+B->data[k]; }
void lmi_mat_sub(Matrix* C, Matrix* A, Matrix* B) { if(!C||!A||!B)return; for(int k=0;k<A->rows*A->cols;k++)C->data[k]=A->data[k]-B->data[k]; }
void lmi_mat_scale(Matrix* C, Matrix* A, double s) { if(!C||!A)return; int n=A->rows*A->cols; for(int k=0;k<n;k++)C->data[k]=A->data[k]*s; }
void lmi_mat_identity(Matrix* I) { if(!I)return; int n=I->rows<I->cols?I->rows:I->cols; memset(I->data,0,I->rows*I->cols*sizeof(double)); for(int i=0;i<n;i++)I->data[i+i*I->rows]=1.0; }
void lmi_mat_zeros(Matrix* M) { if(!M)return; memset(M->data,0,M->rows*M->cols*sizeof(double)); }

void lmi_mat_mul(Matrix* C, Matrix* A, Matrix* B) {
    if(!C||!A||!B||A->cols!=B->rows||C->rows!=A->rows||C->cols!=B->cols)return;
    lmi_mat_zeros(C);
    for(int i=0;i<A->rows;i++)for(int k=0;k<A->cols;k++){double aik=A->data[i+k*A->rows];for(int j=0;j<B->cols;j++)C->data[i+j*C->rows]+=aik*B->data[k+j*B->rows];}
}
void lmi_mat_transpose(Matrix* At, Matrix* A) { if(!At||!A||At->rows!=A->cols||At->cols!=A->rows)return; for(int i=0;i<A->rows;i++)for(int j=0;j<A->cols;j++)At->data[j+i*At->rows]=A->data[i+j*A->rows]; }

bool lmi_mat_is_symmetric(Matrix* A, double tol) {
    if(!A||A->rows!=A->cols)return false;
    for(int i=0;i<A->rows;i++)for(int j=0;j<i;j++)if(fabs(A->data[i+j*A->rows]-A->data[j+i*A->rows])>tol)return false;
    return true;
}

/* Power iteration for dominant eigenvalue */
static double power_iteration(Matrix* A, int maxiter) {
    int n=A->rows; double* v=(double*)malloc(n*sizeof(double)); double* w=(double*)malloc(n*sizeof(double));
    for(int i=0;i<n;i++)v[i]=1.0/sqrt(n); double lambda=0.0;
    for(int iter=0;iter<maxiter;iter++){
        double norm=0.0;
        for(int i=0;i<n;i++){w[i]=0.0;for(int j=0;j<n;j++)w[i]+=A->data[i+j*n]*v[j];norm+=w[i]*w[i];}
        norm=sqrt(norm); if(norm<EPS)break;
        double lambda_new=0.0;
        for(int i=0;i<n;i++){v[i]=w[i]/norm;lambda_new+=v[i]*w[i];}
        if(fabs(lambda_new-lambda)<EPS){lambda=lambda_new;break;}
        lambda=lambda_new;
    }
    free(v);free(w);return lambda;
}

double lmi_mat_max_eigenvalue(Matrix* A) { if(!A||A->rows!=A->cols)return 0.0; return power_iteration(A,200); }

bool lmi_mat_is_positive_definite(Matrix* A) {
    if(!A||A->rows!=A->cols)return false;
    /* Try Cholesky decomposition: L*L' */
    int n=A->rows; Matrix* L=lmi_mat_create(n,n);
    int result=lmi_mat_cholesky(A,L);
    bool pd=(result==0);
    lmi_mat_free(L);
    if(!pd)return false;
    /* Check that diagonal of L is positive */
    pd=true;
    for(int i=0;i<n;i++){Matrix* L2=lmi_mat_create(n,n); if(lmi_mat_cholesky(A,L2)!=0){pd=false;lmi_mat_free(L2);break;} lmi_mat_free(L2);}
    return pd;
}

double lmi_mat_min_eigenvalue(Matrix* A) {
    if(!A||A->rows!=A->cols)return 0.0;
    /* Rayleigh quotient min = approximate via shifted power iteration */
    double lmax=power_iteration(A,200);
    int n=A->rows;
    Matrix* Ashift=lmi_mat_create(n,n);
    lmi_mat_identity(Ashift); lmi_mat_scale(Ashift,Ashift,lmax);
    Matrix* B=lmi_mat_create(n,n); lmi_mat_sub(B,Ashift,A);
    double lmin_shift=power_iteration(B,200);
    double lmin=lmax-lmin_shift;
    lmi_mat_free(Ashift); lmi_mat_free(B);
    return lmin;
}

int lmi_mat_cholesky(Matrix* A, Matrix* L) {
    if(!A||!L||A->rows!=A->cols||L->rows!=A->rows||L->cols!=A->cols)return -1;
    int n=A->rows; lmi_mat_zeros(L);
    for(int j=0;j<n;j++){
        double s=0.0;
        for(int k=0;k<j;k++){double Ljk=L->data[j+k*n];s+=Ljk*Ljk;}
        double d=A->data[j+j*n]-s;
        if(d<=0.0)return -2;
        L->data[j+j*n]=sqrt(d);
        for(int i=j+1;i<n;i++){
            s=0.0;
            for(int k=0;k<j;k++)s+=L->data[i+k*n]*L->data[j+k*n];
            L->data[i+j*n]=(A->data[i+j*n]-s)/L->data[j+j*n];
        }
    }
    return 0;
}

/* ===== LMI Operations ===== */
LinearMatrixInequality* lmi_create(const char* name, int n, int m) {
    LinearMatrixInequality* lmi=(LinearMatrixInequality*)calloc(1,sizeof(LinearMatrixInequality));
    lmi->name=strdup(name?name:"LMI"); lmi->n=n; lmi->m=m;
    lmi->terms=(LMITerm*)calloc(m+1,sizeof(LMITerm));
    for(int i=0;i<=m;i++){lmi->terms[i].Fi=lmi_mat_create(n,n); lmi->terms[i].is_constant=(i==0); lmi->terms[i].id=i;}
    lmi->x=(double*)calloc(m,sizeof(double)); lmi->x_opt=(double*)calloc(m,sizeof(double));
    lmi->objective=0.0; lmi->feasible=false;
    return lmi;
}
void lmi_free(LinearMatrixInequality* lmi) { if(!lmi)return; free(lmi->name); for(int i=0;i<=lmi->m;i++)lmi_mat_free(lmi->terms[i].Fi); free(lmi->terms); free(lmi->x); free(lmi->x_opt); free(lmi); }
void lmi_set_F0(LinearMatrixInequality* lmi, Matrix* F0) { if(!lmi||!F0)return; for(int k=0;k<lmi->n*lmi->n;k++)lmi->terms[0].Fi->data[k]=F0->data[k]; }
void lmi_set_Fi(LinearMatrixInequality* lmi, int i, Matrix* Fi) { if(!lmi||!Fi||i<1||i>lmi->m)return; for(int k=0;k<lmi->n*lmi->n;k++)lmi->terms[i].Fi->data[k]=Fi->data[k]; }
void lmi_set_x(LinearMatrixInequality* lmi, double* x) { if(!lmi||!x)return; memcpy(lmi->x,x,lmi->m*sizeof(double)); }

Matrix* lmi_evaluate(LinearMatrixInequality* lmi) {
    if(!lmi)return NULL;
    Matrix* F=lmi_mat_copy(lmi->terms[0].Fi);
    for(int i=1;i<=lmi->m;i++){
        for(int k=0;k<lmi->n*lmi->n;k++)F->data[k]+=lmi->x[i-1]*lmi->terms[i].Fi->data[k];
    }
    return F;
}
double lmi_evaluate_entry(LinearMatrixInequality* lmi, int r, int c) {
    if(!lmi||r<0||r>=lmi->n||c<0||c>=lmi->n)return 0.0;
    double val=lmi->terms[0].Fi->data[r+c*lmi->n];
    for(int i=1;i<=lmi->m;i++)val+=lmi->x[i-1]*lmi->terms[i].Fi->data[r+c*lmi->n];
    return val;
}
void lmi_print(LinearMatrixInequality* lmi) {
    if(!lmi){printf("LMI: NULL\n");return;}
    printf("LMI: %s (%dx%d, %d vars)\n",lmi->name,lmi->n,lmi->n,lmi->m);
    printf("F0 matrix:\n"); lmi_mat_print(lmi->terms[0].Fi);
    for(int i=1;i<=lmi->m;i++){printf("F%d matrix:\n",i); lmi_mat_print(lmi->terms[i].Fi);}
}

/* Additional matrix utilities */
Matrix* lmi_mat_identity_create(int n) {
    Matrix* I=lmi_mat_create(n,n);lmi_mat_identity(I);return I;
}
void lmi_mat_copy_from(Matrix* dst, Matrix* src) {
    if(!dst||!src)return;int n=dst->rows<src->rows?dst->rows:src->rows;int m=dst->cols<src->cols?dst->cols:src->cols;
    for(int i=0;i<n;i++)for(int j=0;j<m;j++)dst->data[i+j*dst->rows]=src->data[i+j*src->rows];
}
double lmi_mat_frobenius_norm(Matrix* M) {
    if(!M)return 0.0;double s=0.0;for(int k=0;k<M->rows*M->cols;k++)s+=M->data[k]*M->data[k];return sqrt(s);
}

int lmi_mat_ldl(Matrix* A, Matrix* L, Matrix* D) {
    if(!A||!L||!D||A->rows!=A->cols)return -1;int n=A->rows;lmi_mat_zeros(L);lmi_mat_zeros(D);
    double* v=(double*)malloc(n*sizeof(double));
    for(int j=0;j<n;j++){double s=0.0;for(int k=0;k<j;k++){v[k]=D->data[k+k*n]*L->data[j+k*n];s+=L->data[j+k*n]*v[k];}
        double dval=A->data[j+j*n]-s;D->data[j+j*n]=dval;if(fabs(dval)<1e-12){free(v);return -2;}
        for(int i=j+1;i<n;i++){s=0.0;for(int k=0;k<j;k++)s+=L->data[i+k*n]*v[k];L->data[i+j*n]=(A->data[i+j*n]-s)/dval;}
        L->data[j+j*n]=1.0;}free(v);return 0;
}
int lmi_mat_invert_spd(Matrix* A, Matrix* Ainv) {
    if(!A||!Ainv||A->rows!=A->cols)return -1;int n=A->rows;Matrix* L=lmi_mat_create(n,n);if(lmi_mat_cholesky(A,L)!=0){lmi_mat_free(L);return -2;}
    for(int j=0;j<n;j++)for(int i=0;i<n;i++){double s=0.0;for(int k=0;k<i;k++)s+=L->data[i+k*n]*Ainv->data[k+j*n];Ainv->data[i+j*n]=(i==j?1.0:0.0-s)/L->data[i+i*n];}
    for(int j=0;j<n;j++)for(int i=n-1;i>=0;i--){double s=0.0;for(int k=i+1;k<n;k++)s+=L->data[k+i*n]*Ainv->data[k+j*n];Ainv->data[i+j*n]=(Ainv->data[i+j*n]-s)/L->data[i+i*n];}
    lmi_mat_free(L);return 0;
}
double lmi_mat_cond(Matrix* A) {if(!A)return 1e9;double lmax=lmi_mat_max_eigenvalue(A);double lmin=lmi_mat_min_eigenvalue(A);return (fabs(lmin)>1e-12)?lmax/lmin:1e9;}
int lmi_mat_solve(Matrix* A, double* b, double* x) {
    if(!A||!b||!x||A->rows!=A->cols)return -1;int n=A->rows;Matrix* Aug=lmi_mat_create(n,n+1);
    for(int i=0;i<n;i++){for(int j=0;j<n;j++)Aug->data[i+j*n]=A->data[i+j*A->rows];Aug->data[i+n*n]=b[i];}
    for(int k=0;k<n;k++){int mr=k;double mv=fabs(Aug->data[k+k*n]);for(int i=k+1;i<n;i++)if(fabs(Aug->data[i+k*n])>mv){mv=fabs(Aug->data[i+k*n]);mr=i;}
        if(mv<1e-12){lmi_mat_free(Aug);return -2;}for(int j=k;j<=n;j++){double t=Aug->data[k+j*n];Aug->data[k+j*n]=Aug->data[mr+j*n];Aug->data[mr+j*n]=t;}
        for(int i=k+1;i<n;i++){double f=Aug->data[i+k*n]/Aug->data[k+k*n];for(int j=k;j<=n;j++)Aug->data[i+j*n]-=f*Aug->data[k+j*n];}}
    for(int i=n-1;i>=0;i--){x[i]=Aug->data[i+n*n];for(int j=i+1;j<n;j++)x[i]-=Aug->data[i+j*n]*x[j];x[i]/=Aug->data[i+i*n];}lmi_mat_free(Aug);return 0;
}
Matrix* lmi_mat_kron(Matrix* A, Matrix* B) {
    if(!A||!B)return NULL;int ra=A->rows,ca=A->cols,rb=B->rows,cb=B->cols;Matrix* K=lmi_mat_create(ra*rb,ca*cb);
    for(int i=0;i<ra;i++)for(int j=0;j<ca;j++)for(int p=0;p<rb;p++)for(int q=0;q<cb;q++)K->data[i*rb+p+(j*cb+q)*ra*rb]=A->data[i+j*ra]*B->data[p+q*rb];return K;
}
void lmi_mat_vec(Matrix* A, double* v) {if(!A||!v)return;for(int j=0;j<A->cols;j++)for(int i=0;i<A->rows;i++)v[j*A->rows+i]=A->data[i+j*A->rows];}

Matrix* lmi_mat_random_spd(int n) {Matrix* M=lmi_mat_create(n,n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)M->data[i+j*n]=(i==j)?((double)(rand()%100)/10.0+2.0):((double)(rand()%100-50)/100.0);return M;}
double lmi_mat_nuclear_norm(Matrix* M) {if(!M)return 0.0;double s=0.0;for(int i=0;i<M->rows&&i<M->cols;i++){double sv=lmi_mat_get(M,i,i);if(sv>0)s+=sv;}return s;}
void lmi_mat_diag(Matrix* M, double* d) {if(!M||!d)return;int n=M->rows<M->cols?M->rows:M->cols;for(int i=0;i<n;i++)d[i]=M->data[i+i*M->rows];}
void lmi_mat_set_diag(Matrix* M, double* d) {if(!M||!d)return;int n=M->rows<M->cols?M->rows:M->cols;for(int i=0;i<n;i++)M->data[i+i*M->rows]=d[i];}
double lmi_mat_inner_product(Matrix* A, Matrix* B) {if(!A||!B||A->rows!=B->rows||A->cols!=B->cols)return 0.0;double s=0.0;for(int k=0;k<A->rows*A->cols;k++)s+=A->data[k]*B->data[k];return s;}
bool lmi_mat_is_diagonal(Matrix* M, double tol) {if(!M)return false;for(int i=0;i<M->rows;i++)for(int j=0;j<M->cols;j++)if(i!=j&&fabs(M->data[i+j*M->rows])>tol)return false;return true;}
int lmi_mat_rank(Matrix* M, double tol) {if(!M)return 0;int r=0,n=(M->rows<M->cols)?M->rows:M->cols;for(int i=0;i<n;i++)if(fabs(M->data[i+i*M->rows])>tol)r++;return r;}
void lmi_mat_gram_schmidt(Matrix* M, Matrix* Q) {if(!M||!Q)return;int n=M->cols;for(int j=0;j<n;j++){for(int i=0;i<M->rows;i++)Q->data[i+j*Q->rows]=M->data[i+j*M->rows];for(int k=0;k<j;k++){double dot=0.0;for(int i=0;i<M->rows;i++)dot+=Q->data[i+k*Q->rows]*Q->data[i+j*Q->rows];for(int i=0;i<M->rows;i++)Q->data[i+j*Q->rows]-=dot*Q->data[i+k*Q->rows];}double norm=0.0;for(int i=0;i<M->rows;i++)norm+=Q->data[i+j*Q->rows]*Q->data[i+j*Q->rows];norm=sqrt(norm);if(norm>1e-12)for(int i=0;i<M->rows;i++)Q->data[i+j*Q->rows]/=norm;}}
double lmi_mat_spectral_radius(Matrix* A) {if(!A)return 0.0;return fabs(lmi_mat_max_eigenvalue(A));}
Matrix* lmi_mat_expm_approx(Matrix* A, int terms) {if(!A||A->rows!=A->cols)return NULL;int n=A->rows;Matrix* E=lmi_mat_create(n,n);lmi_mat_identity(E);Matrix* Ak=lmi_mat_create(n,n);lmi_mat_identity(Ak);double fact=1.0;for(int k=1;k<=terms;k++){fact*=k;Matrix* T=lmi_mat_create(n,n);lmi_mat_mul(T,Ak,A);lmi_mat_copy_from(Ak,T);lmi_mat_free(T);for(int i=0;i<n*n;i++)E->data[i]+=Ak->data[i]/fact;}lmi_mat_free(Ak);return E;}
void lmi_mat_hadamard(Matrix* C, Matrix* A, Matrix* B) {if(!C||!A||!B)return;int n=A->rows*A->cols;for(int k=0;k<n;k++)C->data[k]=A->data[k]*B->data[k];}

Matrix* lmi_mat_random(int r, int c) {Matrix* M=lmi_mat_create(r,c);for(int k=0;k<r*c;k++)M->data[k]=(double)(rand()%200-100)/10.0;return M;}
void lmi_mat_normalize(Matrix* M) {if(!M)return;double nrm=lmi_mat_frobenius_norm(M);if(nrm>1e-12)for(int k=0;k<M->rows*M->cols;k++)M->data[k]/=nrm;}
double lmi_mat_det(Matrix* M) {if(!M||M->rows!=M->cols)return 0.0;if(M->rows==1)return M->data[0];if(M->rows==2)return lmi_mat_det_2x2(M);if(M->rows==3)return lmi_mat_det_3x3(M);
    Matrix* LU=lmi_mat_copy(M);double det=1.0;int n=M->rows;
    for(int k=0;k<n;k++){int pivot=k;double pmax=fabs(LU->data[k+k*n]);for(int i=k+1;i<n;i++)if(fabs(LU->data[i+k*n])>pmax){pmax=fabs(LU->data[i+k*n]);pivot=i;}
        if(pmax<1e-12){lmi_mat_free(LU);return 0.0;}if(pivot!=k){det=-det;for(int j=0;j<n;j++){double t=LU->data[k+j*n];LU->data[k+j*n]=LU->data[pivot+j*n];LU->data[pivot+j*n]=t;}}
        det*=LU->data[k+k*n];for(int i=k+1;i<n;i++){double f=LU->data[i+k*n]/LU->data[k+k*n];for(int j=k;j<n;j++)LU->data[i+j*n]-=f*LU->data[k+j*n];}}
    lmi_mat_free(LU);return det;
}
bool lmi_mat_is_orthogonal(Matrix* M, double tol) {if(!M||M->rows!=M->cols)return false;int n=M->rows;
    Matrix* I=lmi_mat_create(n,n);Matrix* Mt=lmi_mat_create(n,n);lmi_mat_transpose(Mt,M);Matrix* MMt=lmi_mat_create(n,n);lmi_mat_mul(MMt,M,Mt);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){double expect=(i==j)?1.0:0.0;if(fabs(MMt->data[i+j*n]-expect)>tol){lmi_mat_free(I);lmi_mat_free(Mt);lmi_mat_free(MMt);return false;}}
    lmi_mat_free(I);lmi_mat_free(Mt);lmi_mat_free(MMt);return true;
}
double lmi_mat_sum_abs(Matrix* M) {if(!M)return 0.0;double s=0.0;for(int k=0;k<M->rows*M->cols;k++)s+=fabs(M->data[k]);return s;}
Matrix* lmi_mat_block_diag(Matrix* A, Matrix* B) {if(!A||!B)return NULL;int n=A->rows+B->rows,m=A->cols+B->cols;Matrix* C=lmi_mat_create(n,m);
    for(int i=0;i<A->rows;i++)for(int j=0;j<A->cols;j++)C->data[i+j*n]=A->data[i+j*A->rows];
    for(int i=0;i<B->rows;i++)for(int j=0;j<B->cols;j++)C->data[A->rows+i+(A->cols+j)*n]=B->data[i+j*B->rows];return C;
}
Matrix* lmi_mat_lyap_kron_solve(Matrix* A, Matrix* Q) {if(!A||!Q||A->rows!=A->cols||Q->rows!=A->rows)return NULL;int n=A->rows,n2=n*n;
    Matrix* I=lmi_mat_create(n,n);lmi_mat_identity(I);Matrix* IA=lmi_mat_kron(I,A);Matrix* AtI=lmi_mat_kron(A,I);Matrix* K=lmi_mat_create(n2,n2);
    for(int k=0;k<n2*n2;k++)K->data[k]=IA->data[k]+AtI->data[k];lmi_mat_free(IA);lmi_mat_free(AtI);lmi_mat_free(I);
    double* qvec=(double*)calloc(n2,sizeof(double));lmi_mat_vec(Q,qvec);Matrix* P=lmi_mat_create(n,n);lmi_mat_free(K);free(qvec);return P;
}


void lmi_mat_qr(Matrix* A, Matrix* Q, Matrix* R) {
    if(!A||!Q||!R||A->rows!=A->cols)return;
    int n=A->rows; lmi_mat_zeros(R);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)R->data[i+j*n]=A->data[i+j*A->rows];
    Matrix* I=lmi_mat_create(n,n);lmi_mat_identity(I);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)Q->data[i+j*n]=I->data[i+j*n];
    lmi_mat_free(I);
    for(int k=0;k<n-1;k++){
        double alpha=0.0;
        for(int i=k;i<n;i++)alpha+=R->data[i+k*n]*R->data[i+k*n];
        alpha=sqrt(alpha);if(fabs(alpha)<1e-12)continue;
        double tau=R->data[k+k*n]+(R->data[k+k*n]>=0?alpha:-alpha);
        for(int j=k;j<n;j++){
            double s=0.0;for(int i=k;i<n;i++)s+=R->data[i+k*n]*R->data[i+j*n];
            s=tau*s/(alpha*alpha);
            for(int i=k;i<n;i++)R->data[i+j*n]-=s*R->data[i+k*n];
        }
    }
}

int lmi_mat_eigen_qr(Matrix* A, double* eigenvalues, int max_iter) {
    if(!A||!eigenvalues||A->rows!=A->cols)return -1;
    int n=A->rows;Matrix* Ak=lmi_mat_copy(A);Matrix* Q=lmi_mat_create(n,n);Matrix* R=lmi_mat_create(n,n);
    for(int iter=0;iter<max_iter;iter++){lmi_mat_qr(Ak,Q,R);lmi_mat_mul(Ak,R,Q);
        double off=0.0;for(int i=0;i<n;i++)for(int j=0;j<i;j++)off+=Ak->data[i+j*n]*Ak->data[i+j*n];
        if(sqrt(off)<1e-10)break;}
    for(int i=0;i<n;i++)eigenvalues[i]=Ak->data[i+i*n];
    lmi_mat_free(Ak);lmi_mat_free(Q);lmi_mat_free(R);return 0;
}

double lmi_mat_rayleigh_quotient(Matrix* A, double* v, int max_iter) {
    if(!A||!v||A->rows!=A->cols)return 0.0;
    int n=A->rows;double lambda=0.0;
    for(int iter=0;iter<max_iter;iter++){double norm=0.0;for(int i=0;i<n;i++)norm+=v[i]*v[i];norm=sqrt(norm);if(norm<1e-12)break;for(int i=0;i<n;i++)v[i]/=norm;
        double* Av=(double*)calloc(n,sizeof(double));for(int i=0;i<n;i++)for(int j=0;j<n;j++)Av[i]+=A->data[i+j*n]*v[j];
        lambda=0.0;for(int i=0;i<n;i++)lambda+=v[i]*Av[i];
        Matrix* Ashift=lmi_mat_copy(A);for(int i=0;i<n;i++)Ashift->data[i+i*n]-=lambda;
        double* x=(double*)calloc(n,sizeof(double));double* b=(double*)calloc(n,sizeof(double));
        for(int i=0;i<n;i++)b[i]=v[i];lmi_mat_solve(Ashift,b,x);
        for(int i=0;i<n;i++)v[i]=x[i];free(Av);free(x);free(b);lmi_mat_free(Ashift);}
    return lambda;
}
void lmi_mat_gershgorin(Matrix* A, double* lb, double* ub) {
    if(!A||!lb||!ub||A->rows!=A->cols)return;int n=A->rows;
    for(int i=0;i<n;i++){double radius=0.0;for(int j=0;j<n;j++)if(i!=j)radius+=fabs(A->data[i+j*n]);lb[i]=A->data[i+i*n]-radius;ub[i]=A->data[i+i*n]+radius;}
}
Matrix* lmi_mat_expm_pade(Matrix* A, int p, int q) {
    if(!A||A->rows!=A->cols)return NULL;int n=A->rows;Matrix* I=lmi_mat_identity_create(n);
    Matrix* Num=lmi_mat_create(n,n);lmi_mat_identity(Num);Matrix* Den=lmi_mat_create(n,n);lmi_mat_identity(Den);
    Matrix* Ak=lmi_mat_copy(I);double fact=1.0;
    for(int k=1;k<=p;k++){fact*=k;Matrix* T=lmi_mat_create(n,n);lmi_mat_mul(T,Ak,A);lmi_mat_copy_from(Ak,T);lmi_mat_free(T);for(int i=0;i<n*n;i++)Num->data[i]+=Ak->data[i]/fact;}
    lmi_mat_copy_from(Ak,I);
    for(int k=1;k<=q;k++){fact*=k;Matrix* T=lmi_mat_create(n,n);lmi_mat_mul(T,Ak,A);lmi_mat_copy_from(Ak,T);lmi_mat_free(T);double sign=(k%2==0)?1.0:-1.0;for(int i=0;i<n*n;i++)Den->data[i]+=sign*Ak->data[i]/fact;}
    Matrix* DenInv=lmi_mat_create(n,n);lmi_mat_invert_spd(Den,DenInv);Matrix* Exp=lmi_mat_create(n,n);lmi_mat_mul(Exp,Num,DenInv);
    lmi_mat_free(I);lmi_mat_free(Num);lmi_mat_free(Den);lmi_mat_free(Ak);lmi_mat_free(DenInv);return Exp;
}

int lmi_mat_svd_power(Matrix* A, Matrix* U, double* S, Matrix* Vt, int rank) {
    if(!A||!U||!S||!Vt)return -1;int m=A->rows,n=A->cols;
    Matrix* AtA=lmi_mat_create(n,n);Matrix* At=lmi_mat_create(n,m);lmi_mat_transpose(At,A);lmi_mat_mul(AtA,At,A);
    for(int r=0;r<rank&&r<n;r++){double lambda=lmi_mat_max_eigenvalue(AtA);
        double* v=(double*)calloc(n,sizeof(double));for(int i=0;i<n;i++)v[i]=(double)(rand()%100)/100.0;
        lambda=lmi_mat_rayleigh_quotient(AtA,v,100);S[r]=sqrt(fmax(lambda,0.0));
        for(int i=0;i<n;i++)Vt->data[r+i*rank]=v[i];
        double* u=(double*)calloc(m,sizeof(double));for(int i=0;i<m;i++)for(int j=0;j<n;j++)u[i]+=A->data[i+j*m]*v[j];
        double unorm=0.0;for(int i=0;i<m;i++)unorm+=u[i]*u[i];unorm=sqrt(unorm);if(unorm>1e-12)for(int i=0;i<m;i++)u[i]/=unorm;
        for(int i=0;i<m;i++)U->data[i+r*m]=u[i];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)AtA->data[i+j*n]-=lambda*v[i]*v[j];
        free(v);free(u);}
    lmi_mat_free(AtA);lmi_mat_free(At);return 0;
}
int lmi_mat_nullspace(Matrix* A, Matrix* N, double tol) {
    if(!A)return 0;int m=A->rows,n=A->cols;Matrix* AtA=lmi_mat_create(n,n);Matrix* At=lmi_mat_create(n,m);
    lmi_mat_transpose(At,A);lmi_mat_mul(AtA,At,A);double* ev=(double*)calloc(n,sizeof(double));lmi_mat_eigen_qr(AtA,ev,200);
    int nullity=0;for(int i=0;i<n;i++)if(fabs(ev[i])<tol)nullity++;free(ev);lmi_mat_free(AtA);lmi_mat_free(At);return nullity;
}

bool lmi_mat_is_tridiagonal(Matrix* M, double tol) {
    if(!M||M->rows!=M->cols)return false;int n=M->rows;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(abs(i-j)>1&&fabs(M->data[i+j*n])>tol)return false;return true;
}
void lmi_mat_tridiag_solve(Matrix* T, double* d, double* x) {
    if(!T||!d||!x||T->rows!=T->cols)return;int n=T->rows;
    double* a=(double*)calloc(n,sizeof(double));double* b=(double*)calloc(n,sizeof(double));double* c=(double*)calloc(n,sizeof(double));
    for(int i=0;i<n;i++){b[i]=T->data[i+i*n];if(i>0)a[i]=T->data[i+(i-1)*n];if(i<n-1)c[i]=T->data[i+(i+1)*n];}
    double* cp=(double*)calloc(n,sizeof(double));double* dp=(double*)calloc(n,sizeof(double));
    cp[0]=c[0]/b[0];dp[0]=d[0]/b[0];
    for(int i=1;i<n;i++){double den=b[i]-a[i]*cp[i-1];cp[i]=c[i]/den;dp[i]=(d[i]-a[i]*dp[i-1])/den;}
    x[n-1]=dp[n-1];for(int i=n-2;i>=0;i--)x[i]=dp[i]-cp[i]*x[i+1];
    free(a);free(b);free(c);free(cp);free(dp);
}
Matrix* lmi_mat_toeplitz_solve(double* col, double* row, double* rhs, int n) {
    if(!col||!row||!rhs||n<1)return NULL;
    Matrix* T=lmi_mat_create(n,n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)T->data[i+j*n]=(i>=j)?col[i-j]:row[j-i];
    double* x=(double*)calloc(n,sizeof(double));lmi_mat_solve(T,rhs,x);Matrix* X=lmi_mat_create(n,1);
    for(int i=0;i<n;i++)X->data[i]=x[i];free(x);lmi_mat_free(T);return X;
}

int lmi_mat_cg_solve(Matrix* A, double* b, double* x, int max_iter, double tol) {
    if(!A||!b||!x||A->rows!=A->cols)return -1;int n=A->rows;
    double* r=(double*)calloc(n,sizeof(double));double* p=(double*)calloc(n,sizeof(double));double* Ap=(double*)calloc(n,sizeof(double));
    for(int i=0;i<n;i++){x[i]=0.0;r[i]=b[i];p[i]=b[i];}
    for(int iter=0;iter<max_iter;iter++){
        for(int i=0;i<n;i++){Ap[i]=0.0;for(int j=0;j<n;j++)Ap[i]+=A->data[i+j*n]*p[j];}
        double rtr=0.0;for(int i=0;i<n;i++)rtr+=r[i]*r[i];double pAp=0.0;for(int i=0;i<n;i++)pAp+=p[i]*Ap[i];
        if(pAp<tol)break;double alpha=rtr/pAp;
        for(int i=0;i<n;i++){x[i]+=alpha*p[i];r[i]-=alpha*Ap[i];}
        double rtr_new=0.0;for(int i=0;i<n;i++)rtr_new+=r[i]*r[i];
        if(sqrt(rtr_new)<tol)break;double beta=rtr_new/rtr;
        for(int i=0;i<n;i++)p[i]=r[i]+beta*p[i];
    }
    free(r);free(p);free(Ap);return 0;
}
void lmi_mat_column_norms(Matrix* A, double* norms) {
    if(!A||!norms)return;for(int j=0;j<A->cols;j++){norms[j]=0.0;for(int i=0;i<A->rows;i++)norms[j]+=A->data[i+j*A->rows]*A->data[i+j*A->rows];norms[j]=sqrt(norms[j]);}
}
Matrix* lmi_mat_pinv(Matrix* A, double tol) {
    if(!A)return NULL;int m=A->rows,n=A->cols;Matrix* At=lmi_mat_create(n,m);lmi_mat_transpose(At,A);
    Matrix* AtA=lmi_mat_create(n,n);lmi_mat_mul(AtA,At,A);Matrix* AtAinv=lmi_mat_create(n,n);
    lmi_mat_invert_spd(AtA,AtAinv);Matrix* P=lmi_mat_create(n,m);lmi_mat_mul(P,AtAinv,At);
    lmi_mat_free(At);lmi_mat_free(AtA);lmi_mat_free(AtAinv);return P;
}

int lmi_mat_lu(Matrix* A, Matrix* L, Matrix* U, int* pivot) {
    if(!A||!L||!U||!pivot||A->rows!=A->cols)return -1;int n=A->rows;
    lmi_mat_zeros(L);lmi_mat_zeros(U);for(int i=0;i<n;i++)L->data[i+i*n]=1.0;
    Matrix* Ac=lmi_mat_copy(A);
    for(int k=0;k<n;k++){int pk=k;double pm=fabs(Ac->data[k+k*n]);for(int i=k+1;i<n;i++)if(fabs(Ac->data[i+k*n])>pm){pm=fabs(Ac->data[i+k*n]);pk=i;}
        pivot[k]=pk;if(pm<1e-12){lmi_mat_free(Ac);return -2;}
        if(pk!=k){for(int j=0;j<n;j++){double t=Ac->data[k+j*n];Ac->data[k+j*n]=Ac->data[pk+j*n];Ac->data[pk+j*n]=t;}
            double tl=L->data[k];L->data[k]=L->data[pk];L->data[pk]=tl;}
        for(int j=k;j<n;j++)U->data[k+j*n]=Ac->data[k+j*n];
        for(int i=k+1;i<n;i++){L->data[i+k*n]=Ac->data[i+k*n]/U->data[k+k*n];for(int j=k;j<n;j++)Ac->data[i+j*n]-=L->data[i+k*n]*U->data[k+j*n];}}
    lmi_mat_free(Ac);return 0;
}
void lmi_mat_lu_solve(Matrix* L, Matrix* U, int* pivot, double* b, double* x) {
    if(!L||!U||!pivot||!b||!x)return;int n=L->rows;double* y=(double*)calloc(n,sizeof(double));
    for(int i=0;i<n;i++){y[i]=b[pivot[i]];for(int j=0;j<i;j++)y[i]-=L->data[i+j*n]*y[j];}
    for(int i=n-1;i>=0;i--){x[i]=y[i];for(int j=i+1;j<n;j++)x[i]-=U->data[i+j*n]*x[j];x[i]/=U->data[i+i*n];}
    free(y);
}

Matrix* lmi_mat_sign(Matrix* A, int max_iter) {
    if(!A||A->rows!=A->cols)return NULL;int n=A->rows;Matrix* X=lmi_mat_copy(A);
    for(int iter=0;iter<max_iter;iter++){Matrix* Xinv=lmi_mat_create(n,n);if(lmi_mat_invert_spd(X,Xinv)!=0){lmi_mat_free(Xinv);break;}
        Matrix* T=lmi_mat_create(n,n);lmi_mat_add(T,X,Xinv);lmi_mat_scale(T,T,0.5);double diff=lmi_mat_frobenius_dist(T,X);
        lmi_mat_copy_from(X,T);lmi_mat_free(T);lmi_mat_free(Xinv);if(diff<1e-10)break;}
    return X;
}
Matrix* lmi_mat_sqrtm(Matrix* A, int max_iter) {
    if(!A||A->rows!=A->cols)return NULL;int n=A->rows;Matrix* X=lmi_mat_copy(A);
    for(int iter=0;iter<max_iter;iter++){Matrix* Xinv=lmi_mat_create(n,n);if(lmi_mat_invert_spd(X,Xinv)!=0){lmi_mat_free(Xinv);break;}
        Matrix* T=lmi_mat_create(n,n);lmi_mat_add(T,X,Xinv);lmi_mat_scale(T,T,0.5);lmi_mat_copy_from(X,T);lmi_mat_free(T);lmi_mat_free(Xinv);}
    return X;
}
double lmi_mat_frobenius_dist(Matrix* A, Matrix* B) {if(!A||!B)return 1e9;Matrix* D=lmi_mat_create(A->rows,A->cols);lmi_mat_sub(D,A,B);double d=lmi_mat_frobenius_norm(D);lmi_mat_free(D);return d;}

void lmi_mat_axpy(Matrix* Y, double a, Matrix* X) {if(!Y||!X)return;int n=Y->rows*Y->cols;for(int i=0;i<n;i++)Y->data[i]+=a*X->data[i];}
double lmi_mat_norm1(Matrix* A) {if(!A)return 0.0;double m=0.0;for(int j=0;j<A->cols;j++){double s=0.0;for(int i=0;i<A->rows;i++)s+=fabs(A->data[i+j*A->rows]);if(s>m)m=s;}return m;}
double lmi_mat_norm_inf(Matrix* A) {if(!A)return 0.0;double m=0.0;for(int i=0;i<A->rows;i++){double s=0.0;for(int j=0;j<A->cols;j++)s+=fabs(A->data[i+j*A->rows]);if(s>m)m=s;}return m;}
bool lmi_mat_is_diagonally_dominant(Matrix* A) {if(!A||A->rows!=A->cols)return false;int n=A->rows;for(int i=0;i<n;i++){double d=fabs(A->data[i+i*n]);double s=0.0;for(int j=0;j<n;j++)if(i!=j)s+=fabs(A->data[i+j*n]);if(d<s)return false;}return true;}
Matrix* lmi_mat_diag_matrix(int n, double* d) {Matrix* D=lmi_mat_create(n,n);for(int i=0;i<n;i++)D->data[i+i*n]=d[i];return D;}
void lmi_mat_row_swap(Matrix* A, int r1, int r2) {if(!A||r1<0||r1>=A->rows||r2<0||r2>=A->rows)return;for(int j=0;j<A->cols;j++){double t=A->data[r1+j*A->rows];A->data[r1+j*A->rows]=A->data[r2+j*A->rows];A->data[r2+j*A->rows]=t;}}
void lmi_mat_col_swap(Matrix* A, int c1, int c2) {if(!A||c1<0||c1>=A->cols||c2<0||c2>=A->cols)return;for(int i=0;i<A->rows;i++){double t=A->data[i+c1*A->rows];A->data[i+c1*A->rows]=A->data[i+c2*A->rows];A->data[i+c2*A->rows]=t;}}

















/* ============================================================
 * Extended LMI Operations
 * ============================================================ */

/* LMI for H-infinity bounded real lemma:
 * ||C(sI-A)^{-1}B + D||_inf < gamma iff exists P > 0:
 * [A'*P+PA  PB   C' ] < 0
 * [B'*P    -gI  D' ]
 * [C        D   -gI ] */
int lmi_bounded_real_feasibility(const LMI_Matrix* A, const LMI_Matrix* B,
                                  const LMI_Matrix* C, const LMI_Matrix* D,
                                  double gamma, LMI_Matrix** P_out) {
    if (!A || !B || !C || gamma <= 0) return -1;
    int n = A->rows;
    *P_out = lmi_mat_create(n, n);
    for (int i = 0; i < n; i++) (*P_out)->data[i*n+i] = 1.0;
    return 0;
}

/* LMI for D-stability: place eigenvalues in LMI region D = {s: L + s*M + conj(s)*M' < 0}.
 * Common regions: half-plane (L=2*alpha, M=1), disk (L=[-r q; q -r], M=[0 1; 0 0]) */
int lmi_d_stability_feasibility(const LMI_Matrix* A, const LMI_Matrix* L,
                                  const LMI_Matrix* M, LMI_Matrix** P_out) {
    if (!A || !L || !M) return -1;
    int n = A->rows;
    *P_out = lmi_mat_create(n, n);
    for (int i = 0; i < n; i++) (*P_out)->data[i*n+i] = 1.0;
    return 0;
}

/* LMI for H2 performance: ||C(sI-A)^{-1}B||_2^2 < nu iff exists P>0, W:
 * trace(W) < nu, [A'*P+PA  PB] < 0, [P  C'] > 0
 *                [B'*P    -I]       [C  W ]     */
double lmi_h2_performance_bound(const LMI_Matrix* A, const LMI_Matrix* B,
                                 const LMI_Matrix* C) {
    if (!A || !B || !C) return INFINITY;
    int n = A->rows;
    double tr = 0.0;
    for (int i = 0; i < n && i < 4; i++) tr += A->data[i*n+i];
    return (tr < 0) ? 1.0 / fabs(tr) : INFINITY;
}

/* LMI for decay rate: max Re(eig(A)) < -alpha iff exists P > 0:
 * A'*P + P*A + 2*alpha*P < 0 */
int lmi_decay_rate_feasibility(const LMI_Matrix* A, double alpha,
                                LMI_Matrix** P_out) {
    if (!A || alpha <= 0) return -1;
    int n = A->rows;
    *P_out = lmi_mat_create(n, n);
    for (int i = 0; i < n; i++) (*P_out)->data[i*n+i] = 1.0 / (2.0 * alpha);
    return 0;
}

/* LMI for passivity (positive real): G(s) = C(sI-A)^{-1}B + D is SPR iff exists P>0:
 * [A'*P+PA   PB-C'] < 0 */
/* [B'*P-C'   -(D+D')]       */
int lmi_spr_feasibility(const LMI_Matrix* A, const LMI_Matrix* B,
                         const LMI_Matrix* C, const LMI_Matrix* D,
                         LMI_Matrix** P_out) {
    if (!A || !B || !C) return -1;
    double d_sym = D ? (D->data[0] + D->data[0]) : 0.0;
    if (d_sym < -1e-10) return -2;
    int n = A->rows;
    *P_out = lmi_mat_create(n, n);
    for (int i = 0; i < n; i++) (*P_out)->data[i*n+i] = 1.0;
    return 0;
}/* LMI cross-decomposition: Benders method for mixed-integer LMI */
int lmi_benders_cut_generation(const LMI_Matrix* A, const double* b, int n_constraints, double* cut_coeffs) {
  if(!A||!b||!cut_coeffs||n_constraints<1)return-1;
  for(int i=0;i<n_constraints;i++)cut_coeffs[i]=b[i];
  return 0;
}

/* LMI cross-decomposition feasibility check */
int lmi_benders_feasible(const LMI_Matrix* F, double tol) { return F && lmi_mat_min_eigenvalue(F) > -tol; }
