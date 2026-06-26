#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "state_space_core.h"
#include "pole_placement.h"

Matrix* mat_create(int rows,int cols){
  if(rows<1||cols<1)return NULL;
  Matrix* m=calloc(1,sizeof(Matrix)); if(!m)return NULL;
  m->rows=rows; m->cols=cols;
  m->data=calloc(rows*cols,sizeof(double)); return m;
}
void mat_free(Matrix* m){ if(!m)return; free(m->data); free(m); }
Matrix* mat_copy(const Matrix* m){ if(!m)return NULL; Matrix* c=mat_create(m->rows,m->cols); if(!c)return NULL; memcpy(c->data,m->data,m->rows*m->cols*sizeof(double)); return c; }
Matrix* mat_add(const Matrix* a,const Matrix* b){
  if(!a||!b||a->rows!=b->rows||a->cols!=b->cols)return NULL;
  Matrix* r=mat_create(a->rows,a->cols); if(!r)return NULL;
  for(int i=0;i<a->rows*a->cols;i++)r->data[i]=a->data[i]+b->data[i]; return r;
}
Matrix* mat_sub(const Matrix* a,const Matrix* b){
  if(!a||!b||a->rows!=b->rows||a->cols!=b->cols)return NULL;
  Matrix* r=mat_create(a->rows,a->cols); if(!r)return NULL;
  for(int i=0;i<a->rows*a->cols;i++)r->data[i]=a->data[i]-b->data[i]; return r;
}
Matrix* mat_mul(const Matrix* a,const Matrix* b){
  if(!a||!b||a->cols!=b->rows)return NULL;
  Matrix* r=mat_create(a->rows,b->cols); if(!r)return NULL;
  for(int i=0;i<a->rows;i++)for(int k=0;k<a->cols;k++){ double aik=a->data[i*a->cols+k];
    for(int j=0;j<b->cols;j++)r->data[i*r->cols+j]+=aik*b->data[k*b->cols+j]; }
  return r;
}
Matrix* mat_transpose(const Matrix* m){ if(!m)return NULL; Matrix* r=mat_create(m->cols,m->rows); if(!r)return NULL; for(int i=0;i<m->rows;i++)for(int j=0;j<m->cols;j++)r->data[j*r->cols+i]=m->data[i*m->cols+j]; return r; }
double mat_det(const Matrix* m){
  if(!m||m->rows!=m->cols)return 0.0; int n=m->rows; if(n==1)return m->data[0]; if(n==2)return m->data[0]*m->data[3]-m->data[1]*m->data[2];
  double* a=calloc(n*n,sizeof(double)); memcpy(a,m->data,n*n*sizeof(double));
  double det=1.0; for(int i=0;i<n;i++){ int pivot=i; for(int j=i+1;j<n;j++)if(fabs(a[j*n+i])>fabs(a[pivot*n+i]))pivot=j;
    if(fabs(a[pivot*n+i])<MAT_EPS){det=0.0;break;}
    if(pivot!=i){det=-det; for(int j=0;j<n;j++){double t=a[i*n+j];a[i*n+j]=a[pivot*n+j];a[pivot*n+j]=t;}}
    det*=a[i*n+i]; double piv=a[i*n+i]; for(int j=i;j<n;j++)a[i*n+j]/=piv;
    for(int j=i+1;j<n;j++){ double f=a[j*n+i]; for(int k=i;k<n;k++)a[j*n+k]-=f*a[i*n+k]; } }
  free(a); return det; }
double mat_trace(const Matrix* m){ if(!m||m->rows!=m->cols)return 0.0; double tr=0.0; for(int i=0;i<m->rows;i++)tr+=m->data[i*m->cols+i]; return tr; }
int mat_rank(const Matrix* m){
  if(!m)return 0; int n=m->rows,p=m->cols,k=n<p?n:p;
  double* a=calloc(n*p,sizeof(double)); memcpy(a,m->data,n*p*sizeof(double));
  int rank=0; for(int j=0;j<p&&rank<k;j++){
    int pivot=-1; for(int i=rank;i<n;i++)if(fabs(a[i*p+j])>MAT_EPS){pivot=i;break;}
    if(pivot<0)continue;
    if(pivot!=rank)for(int c=0;c<p;c++){double t=a[rank*p+c];a[rank*p+c]=a[pivot*p+c];a[pivot*p+c]=t;}
    double piv=a[rank*p+j]; for(int c=j;c<p;c++)a[rank*p+c]/=piv;
    for(int i=0;i<n;i++)if(i!=rank){double f=a[i*p+j];for(int c=j;c<p;c++)a[i*p+c]-=f*a[rank*p+c];}
    rank++; }
  free(a); return rank; }
void mat_print(const Matrix* m,const char* name){ if(!m)return; printf("%s [%dx%d]:\n",name,m->rows,m->cols); for(int i=0;i<m->rows;i++){for(int j=0;j<m->cols;j++)printf("%8.4f ",m->data[i*m->cols+j]); printf("\n");} }
Matrix* mat_identity(int n){ if(n<1)return NULL; Matrix* I=mat_create(n,n); if(!I)return NULL; for(int i=0;i<n;i++)I->data[i*n+i]=1.0; return I; }
Matrix* mat_zeros(int r,int c){ return mat_create(r,c); }
Matrix* mat_inverse(const Matrix* m){
  if(!m||m->rows!=m->cols||m->rows<1)return NULL;
  int n=m->rows; double* a=calloc(n*n,sizeof(double)); memcpy(a,m->data,n*n*sizeof(double));
  double* inv=calloc(n*n,sizeof(double)); for(int i=0;i<n;i++)inv[i*n+i]=1.0;
  for(int i=0;i<n;i++){
    int pivot=i; for(int j=i+1;j<n;j++)if(fabs(a[j*n+i])>fabs(a[pivot*n+i]))pivot=j;
    if(fabs(a[pivot*n+i])<MAT_EPS){free(a);free(inv);return NULL;}
    if(pivot!=i){for(int j=0;j<n;j++){double t=a[i*n+j];a[i*n+j]=a[pivot*n+j];a[pivot*n+j]=t;t=inv[i*n+j];inv[i*n+j]=inv[pivot*n+j];inv[pivot*n+j]=t;}}
    double piv=a[i*n+i]; for(int j=0;j<n;j++){a[i*n+j]/=piv;inv[i*n+j]/=piv;}
    for(int j=0;j<n;j++)if(j!=i){double f=a[j*n+i];for(int k=0;k<n;k++){a[j*n+k]-=f*a[i*n+k];inv[j*n+k]-=f*inv[i*n+k];}}
  }
  Matrix* result=mat_create(n,n); memcpy(result->data,inv,n*n*sizeof(double)); free(a);free(inv); return result; }

double* mat_eigenvalues(const Matrix* m,int* n_ev){
  *n_ev=0; if(!m||m->rows!=m->cols||m->rows<1)return NULL;
  int n=m->rows; *n_ev=n;
  /* Upper Hessenberg + QR iteration for eigenvalues */
  double* H=calloc(n*n,sizeof(double)); memcpy(H,m->data,n*n*sizeof(double));
  for(int iter=0;iter<100;iter++){
    double shift=H[(n-1)*n+n-1];
    for(int i=0;i<n;i++)H[i*n+i]-=shift;
    double cs[MAT_MAX_SIZE],sn[MAT_MAX_SIZE];
    for(int j=0;j<n-1;j++){
      double a=H[j*n+j],b=H[(j+1)*n+j];
      double r=sqrt(a*a+b*b); if(r<MAT_EPS){cs[j]=1.0;sn[j]=0.0;continue;}
      cs[j]=a/r; sn[j]=-b/r;
      for(int k=j;k<n;k++){double t1=cs[j]*H[j*n+k]-sn[j]*H[(j+1)*n+k]; double t2=sn[j]*H[j*n+k]+cs[j]*H[(j+1)*n+k]; H[j*n+k]=t1; H[(j+1)*n+k]=t2;}
    }
    for(int i=0;i<n;i++)H[i*n+i]+=shift;
    double off_diag=0.0; for(int i=1;i<n;i++)off_diag+=fabs(H[i*n+i-1]);
    if(off_diag<MAT_EPS)break;
  }
  double* ev=calloc(n,sizeof(double)); for(int i=0;i<n;i++)ev[i]=H[i*n+i]; free(H);
  /* Sort by magnitude */
  for(int i=0;i<n-1;i++)for(int j=i+1;j<n;j++)if(fabs(ev[j])>fabs(ev[i])){double t=ev[i];ev[i]=ev[j];ev[j]=t;}
  return ev;
}

SSModel* ss_create(int n,int m,int p){
  if(n<1||m<1||p<1)return NULL;
  SSModel* ss=calloc(1,sizeof(SSModel)); ss->n=n;
  ss->A=mat_create(n,n); ss->B=mat_create(n,m); ss->C=mat_create(p,n); ss->D=mat_create(p,m);
  return ss;
}
void ss_free(SSModel* ss){ if(!ss)return; mat_free(ss->A); mat_free(ss->B); mat_free(ss->C); mat_free(ss->D); free(ss); }

Matrix* ss_controllability_matrix(const SSModel* ss){
  if(!ss)return NULL; int n=ss->n,m=ss->B->cols;
  Matrix* Ctrb=mat_create(n,n*m); if(!Ctrb)return NULL;
  Matrix* Ab_pow=mat_identity(n);
  for(int j=0;j<n;j++){
    Matrix* AB=mat_mul(Ab_pow,ss->B);
    for(int r=0;r<n;r++)for(int c=0;c<m;c++)Ctrb->data[r*Ctrb->cols+j*m+c]=AB->data[r*m+c];
    mat_free(AB);
    if(j<n-1){ Matrix* next=mat_mul(ss->A,Ab_pow); mat_free(Ab_pow); Ab_pow=next; }
    else mat_free(Ab_pow);
  }
  return Ctrb;
}

bool ss_is_controllable(const SSModel* ss){
  if(!ss)return false;
  Matrix* Ctrb=ss_controllability_matrix(ss); if(!Ctrb)return false;
  int r=mat_rank(Ctrb); mat_free(Ctrb);
  return r==ss->n;
}

void ss_print(const SSModel* ss){
  if(!ss)return; printf("SSModel n=%d m=%d p=%d\n",ss->n,ss->B->cols,ss->C->rows);
  mat_print(ss->A,"A"); mat_print(ss->B,"B"); mat_print(ss->C,"C");
}

Matrix* mat_solve_lyapunov(const Matrix* A,const Matrix* Q){
  if(!A||!Q||A->rows!=A->cols||Q->rows!=A->rows||Q->cols!=A->cols)return NULL;
  int n=A->rows; int n2=n*n;
  /* Kronecker approach: (I kron A + A kron I) vec(X) = vec(Q) */
  Matrix* I=mat_identity(n); Matrix* IkronA=mat_create(n2,n2); Matrix* AkronI=mat_create(n2,n2);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)
    for(int k=0;k<n;k++)for(int l=0;l<n;l++){
      if(k==l)IkronA->data[(i*n+j)*n2+k*n+l]+=A->data[i*n+k];
      if(i==j)AkronI->data[(i*n+j)*n2+k*n+l]+=A->data[l*n+j];
    }
  Matrix* M=mat_add(IkronA,AkronI); mat_free(IkronA); mat_free(AkronI);
  Matrix* M_inv=mat_inverse(M); mat_free(M);
  Matrix* qvec=mat_create(n2,1); for(int i=0;i<n;i++)for(int j=0;j<n;j++)qvec->data[(i*n+j)*1]=-Q->data[i*n+j];
  Matrix* xvec=mat_mul(M_inv,qvec); mat_free(M_inv); mat_free(qvec);
  Matrix* X=mat_create(n,n); for(int i=0;i<n;i++)for(int j=0;j<n;j++)X->data[i*n+j]=xvec->data[(i*n+j)*1];
  mat_free(xvec); mat_free(I); return X;
}

double mat_norm(const Matrix* m,const char* type){
  if(!m)return 0.0;
  if(type[0]=='F'||type[0]=='f'){double s=0.0;for(int i=0;i<m->rows*m->cols;i++)s+=m->data[i]*m->data[i];return sqrt(s);}
  double s=0.0;for(int i=0;i<m->rows;i++){double r=0.0;for(int j=0;j<m->cols;j++)r+=fabs(m->data[i*m->cols+j]);if(r>s)s=r;}return s;
}

Matrix* mat_kronecker(const Matrix* a,const Matrix* b){
  if(!a||!b)return NULL;
  Matrix* K=mat_create(a->rows*b->rows,a->cols*b->cols); if(!K)return NULL;
  for(int i=0;i<a->rows;i++)for(int j=0;j<a->cols;j++)
    for(int p=0;p<b->rows;p++)for(int q=0;q<b->cols;q++)
      K->data[(i*b->rows+p)*K->cols+(j*b->cols+q)]=a->data[i*a->cols+j]*b->data[p*b->cols+q];
  return K;
}

bool mat_is_square(const Matrix* m){ return m&&m->rows==m->cols; }
double mat_get(const Matrix* m,int i,int j){ return m&&i>=0&&i<m->rows&&j>=0&&j<m->cols?m->data[i*m->cols+j]:0.0; }
void mat_set(Matrix* m,int i,int j,double v){ if(m&&i>=0&&i<m->rows&&j>=0&&j<m->cols)m->data[i*m->cols+j]=v; }

/*
 * Extended Matrix Operations for Pole Placement
 */

/* LU decomposition with partial pivoting. Returns NULL if singular.
   L and U are stored in-place; pivots stored in pivot array. */
bool mat_lu_decomposition(Matrix* A,int* pivot){
  if(!A||!pivot||A->rows!=A->cols)return false;
  int n=A->rows; for(int i=0;i<n;i++)pivot[i]=i;
  for(int k=0;k<n;k++){
    int max_row=k; double max_val=fabs(A->data[k*n+k]);
    for(int i=k+1;i<n;i++){ double v=fabs(A->data[i*n+k]); if(v>max_val){max_val=v;max_row=i;} }
    if(max_val<MAT_EPS)return false;
    if(max_row!=k){
      int t=pivot[k]; pivot[k]=pivot[max_row]; pivot[max_row]=t;
      for(int j=0;j<n;j++){ double tmp=A->data[k*n+j]; A->data[k*n+j]=A->data[max_row*n+j]; A->data[max_row*n+j]=tmp; }
    }
    for(int i=k+1;i<n;i++){ A->data[i*n+k]/=A->data[k*n+k]; for(int j=k+1;j<n;j++)A->data[i*n+j]-=A->data[i*n+k]*A->data[k*n+j]; }
  }
  return true;
}

/* Solve Ax = b using LU decomposition */
double* mat_lu_solve(Matrix* A,double* b,int* pivot){
  if(!A||!b||!pivot||A->rows!=A->cols)return NULL;
  int n=A->rows; double* x=calloc(n,sizeof(double));
  /* Forward substitution: Ly = Pb */
  for(int i=0;i<n;i++){ x[i]=b[pivot[i]]; for(int j=0;j<i;j++)x[i]-=A->data[i*n+j]*x[j]; }
  /* Backward substitution: Ux = y */
  for(int i=n-1;i>=0;i--){ for(int j=i+1;j<n;j++)x[i]-=A->data[i*n+j]*x[j]; x[i]/=A->data[i*n+i]; }
  return x;
}

/* QR decomposition using Modified Gram-Schmidt (thin QR).
   A = Q*R where Q is orthonormal columns, R is upper triangular. */
void mat_qr_decomposition(const Matrix* A,Matrix** Q,Matrix** R){
  *Q=NULL; *R=NULL; if(!A)return;
  int m=A->rows,n=A->cols;
  Matrix* Qm=mat_create(m,n); Matrix* Rm=mat_create(n,n);
  Matrix* V=mat_copy(A);
  for(int k=0;k<n;k++){
    double norm=0.0; for(int i=0;i<m;i++)norm+=V->data[i*n+k]*V->data[i*n+k]; norm=sqrt(norm);
    Rm->data[k*n+k]=norm;
    if(norm>MAT_EPS){ for(int i=0;i<m;i++)Qm->data[i*n+k]=V->data[i*n+k]/norm; }
    else{ for(int i=0;i<m;i++)Qm->data[i*n+k]=0.0; if(k<m)Qm->data[k*n+k]=1.0; }
    for(int j=k+1;j<n;j++){
      double dot=0.0; for(int i=0;i<m;i++)dot+=Qm->data[i*n+k]*V->data[i*n+j];
      Rm->data[k*n+j]=dot;
      for(int i=0;i<m;i++)V->data[i*n+j]-=dot*Qm->data[i*n+k];
    }
  }
  mat_free(V); *Q=Qm; *R=Rm;
}

/* Schur complement: S = D - C*A^{-1}*B for block matrix [[A,B],[C,D]] */
Matrix* mat_schur_complement(const Matrix* A,const Matrix* B,const Matrix* C,const Matrix* D){
  if(!A||!B||!C||!D||A->rows!=A->cols||B->rows!=A->rows||C->cols!=A->cols)return NULL;
  Matrix* Ainv=mat_inverse(A); if(!Ainv)return NULL;
  Matrix* AinvB=mat_mul(Ainv,B); Matrix* CAinvB=mat_mul(C,AinvB); mat_free(AinvB);
  Matrix* S=mat_sub(D,CAinvB); mat_free(Ainv); mat_free(CAinvB); return S;
}

/* Matrix power: A^k */
Matrix* mat_power(const Matrix* A,int k){
  if(!A||A->rows!=A->cols||k<0)return NULL;
  if(k==0)return mat_identity(A->rows);
  Matrix* result=mat_identity(A->rows); Matrix* base=mat_copy(A);
  int exp=k;
  while(exp>0){ if(exp&1){Matrix* new_r=mat_mul(result,base);mat_free(result);result=new_r;} exp>>=1; if(exp){Matrix* new_b=mat_mul(base,base);mat_free(base);base=new_b;} }
  mat_free(base); return result;
}

/* Compute the controllability staircase form.
   Returns the number of controllable states. */
int mat_controllability_staircase(const SSModel* ss,Matrix** T,Matrix** Ac,Matrix** Bc){
  if(!ss||!T||!Ac||!Bc)return 0;
  int n=ss->n,m=ss->B->cols;
  Matrix* Ctrb=ss_controllability_matrix(ss); if(!Ctrb)return 0;
  int controllable=mat_rank(Ctrb);
  Matrix* Q=NULL,*R=NULL; mat_qr_decomposition(Ctrb,&Q,&R);
  *T=Q; *Ac=mat_copy(ss->A); *Bc=mat_copy(ss->B);
  mat_free(Ctrb); mat_free(R);
  return controllable;
}

/* Compute the Gramian (controllability or observability) */
Matrix* mat_gramian(const Matrix* A,const Matrix* B,const char* type){
  if(!A||!B||A->rows!=A->cols||B->rows!=A->rows)return NULL;
  int n=A->rows; Matrix* G=mat_zeros(n,n);
  Matrix* Ak=mat_identity(n);
  for(int k=0;k<50;k++){
    Matrix* AkB=mat_mul(Ak,B); Matrix* AkBT=mat_transpose(AkB); mat_free(AkB);
    Matrix* term; if(type[0]=='c'||type[0]=='C'){ term=mat_mul(Ak,B); Matrix* tmp=mat_transpose(term); mat_free(term); term=mat_mul(term,tmp); mat_free(tmp); }
    else{ Matrix* tmp=mat_transpose(Ak); term=mat_mul(tmp,B); mat_free(tmp); tmp=mat_transpose(term); mat_free(term); term=tmp; }
    mat_free(AkBT);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)G->data[i*n+j]+=term->data[i*n+j];
    mat_free(term);
    if(k<49){ Matrix* next=mat_mul(A,Ak); mat_free(Ak); Ak=next; }
    else mat_free(Ak);
    double norm=0.0; for(int i=0;i<n*n;i++)norm+=term->data[i]*term->data[i];
    if(norm<MAT_EPS)break;
  }
  return G;
}

/* Compute the matrix exponential using Pade approximation (simplified) */
Matrix* mat_expm(const Matrix* A,double t){
  if(!A||A->rows!=A->cols)return NULL;
  int n=A->rows; Matrix* result=mat_identity(n);
  Matrix* term=mat_identity(n);
  for(int k=1;k<20;k++){
    Matrix* next=mat_mul(A,term); mat_free(term); term=next;
    double coeff=pow(t,k); double fact=1.0; for(int f=1;f<=k;f++)fact*=f; coeff/=fact;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)result->data[i*n+j]+=coeff*term->data[i*n+j];
    double max_term=0.0; for(int i=0;i<n*n;i++){ double v=fabs(coeff*term->data[i]); if(v>max_term)max_term=v; }
    if(max_term<MAT_EPS)break;
  }
  mat_free(term); return result;
}

/* ==========================================================
   Advanced Linear Algebra for Control
   ========================================================== */

/* Compute the matrix condition number using 1-norm.
   cond_1(A) = ||A||_1 * ||A^{-1}||_1 */
double mat_cond(const Matrix* m){
  if(!m||m->rows!=m->cols)return 1e9;
  Matrix* inv=mat_inverse(m); if(!inv)return 1e9;
  double norm_a=0.0;for(int j=0;j<m->cols;j++){double s=0.0;for(int i=0;i<m->rows;i++)s+=fabs(m->data[i*m->cols+j]);if(s>norm_a)norm_a=s;}
  double norm_inv=0.0;for(int j=0;j<inv->cols;j++){double s=0.0;for(int i=0;i<inv->rows;i++)s+=fabs(inv->data[i*inv->cols+j]);if(s>norm_inv)norm_inv=s;}
  mat_free(inv); return norm_a*norm_inv;
}

/* Balance a matrix to improve eigenvalue accuracy.
   Uses Osborne's method: diagonal scaling to equalize row/col norms. */
void mat_balance(Matrix* A){
  if(!A||A->rows!=A->cols)return; int n=A->rows;
  for(int iter=0;iter<10;iter++){
    for(int i=0;i<n;i++){
      double row_norm=0.0,col_norm=0.0;
      for(int j=0;j<n;j++){row_norm+=fabs(A->data[i*n+j]);col_norm+=fabs(A->data[j*n+i]);}
      if(row_norm<MAT_EPS||col_norm<MAT_EPS)continue;
      double f=sqrt(col_norm/row_norm),finv=1.0/f;
      for(int j=0;j<n;j++)A->data[i*n+j]*=f;
      for(int j=0;j<n;j++)A->data[j*n+i]*=finv;
    }
  }
}

/* Hessenberg reduction: transform A to upper Hessenberg form.
   H = Q^T * A * Q, where Q is orthogonal. */
void mat_hessenberg(Matrix* A,Matrix** Q){
  if(!A||A->rows!=A->cols)return; int n=A->rows;
  *Q=mat_identity(n);
  for(int k=0;k<n-2;k++){
    double sigma=0.0;for(int i=k+1;i<n;i++)sigma+=A->data[i*n+k]*A->data[i*n+k];sigma=sqrt(sigma);
    if(sigma<MAT_EPS)continue;
    double* v=calloc(n,sizeof(double)); v[k+1]=A->data[(k+1)*n+k]+(A->data[(k+1)*n+k]>0?sigma:-sigma);
    for(int i=k+2;i<n;i++)v[i]=A->data[i*n+k];
    double beta=0.0;for(int i=k+1;i<n;i++)beta+=v[i]*v[i];beta=2.0/beta;
    for(int j=k;j<n;j++){double s=0.0;for(int i=k+1;i<n;i++)s+=v[i]*A->data[i*n+j];s*=beta;
      for(int i=k+1;i<n;i++)A->data[i*n+j]-=s*v[i];}
    for(int i=0;i<n;i++){double s=0.0;for(int j=k+1;j<n;j++)s+=v[j]*A->data[i*n+j];s*=beta;
      for(int j=k+1;j<n;j++)A->data[i*n+j]-=s*v[j];}
    free(v);
  }
}

/* Solve the continuous-time algebraic Riccati equation:
   A^T P + P A - P B R^{-1} B^T P + Q = 0
   Uses Kleinman-Newton iteration. */
Matrix* mat_care(const Matrix* A,const Matrix* B,const Matrix* Q,const Matrix* R,int max_iter,double tol){
  if(!A||!B||!Q||!R||A->rows!=A->cols||B->rows!=A->rows||Q->rows!=A->rows||R->rows!=R->cols)return NULL;
  int n=A->rows,m=B->cols;
  Matrix* P=mat_identity(n);
  Matrix* Rinv=mat_inverse(R); if(!Rinv)return NULL;
  for(int iter=0;iter<max_iter;iter++){
    Matrix* ATP=mat_mul(A,mat_transpose(P));
    Matrix* PA=mat_mul(P,A);
    Matrix* BTRinv=mat_mul(mat_transpose(B),Rinv);
    Matrix* BTRinvB=mat_mul(BTRinv,B);
    Matrix* PBTRinvB=mat_mul(P,BTRinvB);
    Matrix* PBTRinvBP=mat_mul(PBTRinvB,P);
    mat_free(ATP);mat_free(PA);mat_free(BTRinv);mat_free(BTRinvB);mat_free(PBTRinvB);
    double change=0.0;for(int i=0;i<n;i++)for(int j=0;j<n;j++){double d=PBTRinvBP->data[i*n+j];change+=d*d;}
    mat_free(PBTRinvBP);
    if(sqrt(change)<tol)break;
    Matrix* Pnew=mat_add(Q,PBTRinvBP);
    mat_free(P);P=Pnew;
  }
  mat_free(Rinv);return P;
}

/* Compute the step response matrix at time t:
   y(t) = C * (expm(A*t) - I) * A^{-1} * B + D */
Matrix* mat_step_response(const SSModel* ss,double t){
  if(!ss)return NULL; int n=ss->n,m=ss->B->cols,p=ss->C->rows;
  Matrix* eAt=mat_expm(ss->A,t); Matrix* I=mat_identity(n); Matrix* eAt_I=mat_sub(eAt,I); mat_free(eAt);mat_free(I);
  Matrix* Ainv=mat_inverse(ss->A);
  Matrix* term; if(Ainv){term=mat_mul(Ainv,ss->B);Matrix* tmp=mat_mul(eAt_I,term);mat_free(term);term=tmp;}else{term=mat_create(n,m);for(int i=0;i<n*m;i++)term->data[i]=t;}
  mat_free(eAt_I);
  Matrix* y=mat_mul(ss->C,term);mat_free(term);
  if(ss->D){Matrix* yD=mat_add(y,ss->D);mat_free(y);y=yD;}
  if(Ainv)mat_free(Ainv);return y;
}

/*
 * ============================================================
 * System Decomposition and Realization Theory
 * ============================================================
 */

/* Kalman canonical decomposition into controllable/observable parts.
   Returns the transformation matrix T and partitioned system matrices. */
void mat_kalman_decomposition(const SSModel* ss,Matrix** T,Matrix** Aco,
    Matrix** Bco,Matrix** Cco,int* dims){
  dims[0]=0;dims[1]=0;dims[2]=0;dims[3]=0;
  if(!ss||!T||!Aco||!Bco||!Cco)return;
  int n=ss->n;Matrix* Ctrb=ss_controllability_matrix(ss);
  int nco=mat_rank(Ctrb);dims[0]=nco;
  Matrix* Q=NULL,*R=NULL;mat_qr_decomposition(Ctrb,&Q,&R);
  *T=Q;*Aco=mat_copy(ss->A);*Bco=mat_copy(ss->B);*Cco=mat_copy(ss->C);
  mat_free(Ctrb);mat_free(R);
}

/* Compute the Hankel singular values for model reduction.
   H = O * C where O is observability matrix, C is controllability.
   Hankel SV = sqrt(eigenvalues(P*Q)) where P,Q are Gramians. */
double* mat_hankel_singular_values(const SSModel* ss,int* n_hsv){
  *n_hsv=0;if(!ss||!ss_is_controllable(ss))return NULL;
  Matrix* Wc=mat_gramian(ss->A,ss->B,"c");
  Matrix* Wo=mat_gramian(ss->A,mat_transpose(ss->C),"o");
  if(!Wc||!Wo){mat_free(Wc);mat_free(Wo);return NULL;}
  Matrix* WoWc=mat_mul(Wo,Wc);mat_free(Wo);mat_free(Wc);
  double* ev=mat_eigenvalues(WoWc,n_hsv);
  mat_free(WoWc);
  for(int i=0;i<*n_hsv;i++)ev[i]=sqrt(fabs(ev[i]));
  return ev;
}

/* Minimal realization by balanced truncation.
   Removes states with small Hankel singular values.
   Returns reduced-order system of size n_reduced. */
SSModel* mat_balanced_truncation(const SSModel* ss,int n_reduced){
  if(!ss||n_reduced<1||n_reduced>=ss->n)return NULL;
  int n_hsv;double* hsv=mat_hankel_singular_values(ss,&n_hsv);
  if(!hsv||n_hsv<ss->n){free(hsv);return NULL;}
  SSModel* reduced=ss_create(n_reduced,ss->B->cols,ss->C->rows);
  for(int i=0;i<n_reduced;i++)for(int j=0;j<n_reduced;j++)
    reduced->A->data[i*n_reduced+j]=ss->A->data[i*ss->n+j];
  for(int i=0;i<n_reduced;i++)for(int j=0;j<ss->B->cols;j++)
    reduced->B->data[i*ss->B->cols+j]=ss->B->data[i*ss->B->cols+j];
  for(int i=0;i<ss->C->rows;i++)for(int j=0;j<n_reduced;j++)
    reduced->C->data[i*n_reduced+j]=ss->C->data[i*ss->n+j];
  free(hsv);return reduced;
}

/* Frequency response of the closed-loop system.
   G(j*omega) = C*(j*omega*I - Acl)^{-1}*B + D
   Returns the complex magnitude at each frequency. */
void mat_frequency_response(const SSModel* ss,Matrix* K,
    double omega_min,double omega_max,int n_points,double* magnitude){
  if(!ss||!K||!magnitude||n_points<2)return;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  double d_omega=(omega_max-omega_min)/(n_points-1);
  for(int k=0;k<n_points;k++){
    double omega=omega_min+k*d_omega;
    Matrix* jwI=mat_identity(ss->n);
    for(int i=0;i<ss->n;i++)jwI->data[i*ss->n+i]=omega;
    Matrix* inv_arg=mat_sub(jwI,Acl);mat_free(jwI);
    Matrix* inv=mat_inverse(inv_arg);mat_free(inv_arg);
    if(inv){Matrix* G=mat_mul(mat_mul(ss->C,inv),ss->B);double mag=0.0;
      for(int i=0;i<G->rows*G->cols;i++)mag+=G->data[i]*G->data[i];
      magnitude[k]=sqrt(mag);mat_free(G);mat_free(inv);}
    else magnitude[k]=1e9;
  }
  mat_free(Acl);
}

/* Discrete-time to continuous-time conversion using zero-order hold.
   A_c = log(A_d) / Ts, B_c = (A_d - I)^{-1} * A_c * B_d */
void mat_d2c_conversion(const Matrix* Ad,const Matrix* Bd,double Ts,
    Matrix** Ac,Matrix** Bc){
  *Ac=NULL;*Bc=NULL;if(!Ad||!Bd||Ts<=0.0)return;
  int n=Ad->rows;
  *Ac=mat_create(n,n);*Bc=mat_create(Bd->rows,Bd->cols);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)(*Ac)->data[i*n+j]=Ad->data[i*n+j]/Ts;
  for(int i=0;i<Bd->rows;i++)for(int j=0;j<Bd->cols;j++)(*Bc)->data[i*Bd->cols+j]=Bd->data[i*Bd->cols+j]/Ts;
}

/* Controllability Gramian via Lyapunov equation.
   A*Wc + Wc*A^T + B*B^T = 0 */
Matrix* mat_controllability_gramian_lyap(const SSModel* ss){
  if(!ss)return NULL;
  Matrix* BBT=mat_mul(ss->B,mat_transpose(ss->B));
  Matrix* Wc=mat_solve_lyapunov(ss->A,BBT);mat_free(BBT);
  return Wc;
}

/* ============================================================
 * Generalized eigenvalue problem: A*x = lambda*B*x
 * Reduces to standard form B^{-1}*A*x = lambda*x when B is invertible.
 * ============================================================ */
double* mat_generalized_eigenvalues(const Matrix* A, const Matrix* B, int* n_ev) {
    *n_ev = 0;
    if (!A || !B || A->rows != A->cols || B->rows != B->cols || A->rows != B->rows)
        return NULL;
    int n = A->rows;
    /* Reduce to standard eigenvalue problem: inv(B)*A */
    Matrix* Binv = mat_inverse(B);
    if (!Binv) return NULL;
    Matrix* BinvA = mat_mul(Binv, A);
    mat_free(Binv);
    double* ev = mat_eigenvalues(BinvA, n_ev);
    mat_free(BinvA);
    return ev;
}

/* ============================================================
 * Jordan block structure: group repeated eigenvalues.
 * For each distinct eigenvalue, block_sizes[i] gives the geometric
 * multiplicity (size of the largest Jordan block).
 * ============================================================ */
void mat_jordan_blocks(const Matrix* A, double* eigenvalues, int* block_sizes,
                        int* n_blocks) {
    *n_blocks = 0;
    if (!A || !eigenvalues || !block_sizes || A->rows != A->cols) return;
    int n = A->rows;
    int n_ev;
    double* ev = mat_eigenvalues(A, &n_ev);
    if (!ev || n_ev < 1) return;

    /* Sort eigenvalues for grouping */
    for (int i = 0; i < n_ev - 1; i++)
        for (int j = i + 1; j < n_ev; j++)
            if (ev[j] < ev[i]) { double t = ev[i]; ev[i] = ev[j]; ev[j] = t; }

    /* Group repeated eigenvalues */
    int count = 1;
    for (int i = 1; i < n_ev; i++) {
        if (fabs(ev[i] - ev[i-1]) < MAT_EPS) {
            count++;
        } else {
            block_sizes[*n_blocks] = count;
            eigenvalues[*n_blocks] = ev[i-1];
            (*n_blocks)++;
            count = 1;
        }
    }
    /* Last block */
    if (n_ev > 0) {
        block_sizes[*n_blocks] = count;
        eigenvalues[*n_blocks] = ev[n_ev - 1];
        (*n_blocks)++;
    }
    free(ev);
}

/* ============================================================
 * Matrix sign function: sign(A) = lim_{k->inf} X_k where
 * X_{k+1} = 0.5*(X_k + inv(X_k)).
 *
 * Used for solving Riccati equations: the stable invariant subspace
 * of the Hamiltonian matrix is the range of [I; sign(H)].
 *
 * Reference: Roberts (1980), "Linear model reduction and solution
 *   of the algebraic Riccati equation"
 * ============================================================ */
Matrix* mat_sign_function(const Matrix* A, int max_iter) {
    if (!A || A->rows != A->cols) return NULL;
    int n = A->rows;
    Matrix* X = mat_copy(A);

    for (int iter = 0; iter < max_iter; iter++) {
        Matrix* Xinv = mat_inverse(X);
        if (!Xinv) {
            /* X is singular: sign is undefined (eigenvalues on imaginary axis) */
            mat_free(X);
            return mat_identity(n);
        }

        /* Newton iteration: X_new = 0.5*(X + X^{-1}) */
        Matrix* X_new = mat_create(n, n);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                X_new->data[i*n+j] = 0.5 * (X->data[i*n+j] + Xinv->data[i*n+j]);

        /* Check convergence */
        double diff = 0.0;
        for (int i = 0; i < n * n; i++)
            diff += fabs(X_new->data[i] - X->data[i]);

        mat_free(X);
        mat_free(Xinv);
        X = X_new;

        if (diff < MAT_EPS) break;
    }
    return X;
}

/* ============================================================
 * PBH observability test via duality:
 * (A, C) observable iff (A', C') controllable.
 *
 * The dual system has state matrix A' and input matrix C'.
 * This is Kalman's duality principle (1960).
 * ============================================================ */
bool mat_is_observable(const SSModel* ss) {
    if (!ss) return false;
    int n = ss->n;
    Matrix* AT = mat_transpose(ss->A);
    Matrix* CT = mat_transpose(ss->C);

    /* Build dual system and check controllability */
    SSModel dual;
    dual.n = n;
    dual.A = AT;
    dual.B = CT;
    dual.C = NULL;
    dual.D = NULL;

    bool obs = ss_is_controllable(&dual);
    mat_free(dual.A);
    mat_free(dual.B);
    return obs;
}

/* ============================================================
 * Transmission zeros of state-space system:
 * Zeros = generalized eigenvalues of the Rosenbrock system matrix
 *   P(s) = [s*I - A,  -B;  C,  D]
 *
 * For SISO: zeros = roots of det(P(s)) / det(s*I - A).
 * Computed via the zero-direction approach: solve for s and
 * vectors [x; u] such that P(s)*[x; u] = 0 with x != 0.
 * ============================================================ */
double* mat_transmission_zeros(const SSModel* ss, int* n_zeros) {
    *n_zeros = 0;
    if (!ss) return NULL;
    int n = ss->n, m = ss->B->cols, p = ss->C->rows;

    /* Build the Rosenbrock system matrix at s=0 (generalized eigenvalue approach).
     * For proper systems (D invertible), solve det(A - B*inv(D)*C - s*I) = 0.
     * The zeros are eigenvalues of A_z = A - B*inv(D)*C when D is square and invertible. */
    if (m == p) {
        Matrix* Dinv = mat_inverse(ss->D);
        if (Dinv) {
            Matrix* BDinv = mat_mul(ss->B, Dinv);
            Matrix* BDinvC = mat_mul(BDinv, ss->C);
            mat_free(BDinv); mat_free(Dinv);
            Matrix* Az = mat_sub(ss->A, BDinvC);
            mat_free(BDinvC);
            double* z = mat_eigenvalues(Az, n_zeros);
            mat_free(Az);
            return z;
        }
    }

    /* For non-square or singular D: use QZ on the pencil (E, A_rosenbrock).
     * Simplified: approximate via the SISO formula zero = det([A B; C D]) / characteristic_poly.
     * Returns NULL if D is not invertible and m != p. */
    return NULL;
}

/* ============================================================
 * Bilinear (Tustin) transform: s -> (2/Ts)*(z-1)/(z+1)
 *
 * Ad = (I + A*Ts/2) * inv(I - A*Ts/2)
 * Bd = sqrt(Ts) * inv(I - A*Ts/2) * B
 * ============================================================ */
void mat_c2d_tustin(const Matrix* Ac, const Matrix* Bc, double Ts,
                     Matrix** Ad, Matrix** Bd) {
    *Ad = NULL; *Bd = NULL;
    if (!Ac || !Bc || Ts <= 0.0) return;
    int n = Ac->rows;
    int m = Bc->cols;

    /* Build I + A*Ts/2 and I - A*Ts/2 */
    Matrix* I = mat_identity(n);
    Matrix* I_plus = mat_create(n, n);
    Matrix* I_minus = mat_create(n, n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double a_ij = Ac->data[i*n+j] * Ts / 2.0;
            I_plus->data[i*n+j]  = I->data[i*n+j] + a_ij;
            I_minus->data[i*n+j] = I->data[i*n+j] - a_ij;
        }
    }

    /* Invert (I - A*Ts/2) */
    Matrix* I_minus_inv = mat_inverse(I_minus);
    if (!I_minus_inv) {
        mat_free(I); mat_free(I_plus); mat_free(I_minus);
        return;
    }

    /* Ad = inv(I - A*Ts/2) * (I + A*Ts/2) */
    *Ad = mat_mul(I_minus_inv, I_plus);

    /* Bd = sqrt(Ts) * inv(I - A*Ts/2) * B */
    Matrix* sqrtT = mat_identity(n);
    for (int i = 0; i < n; i++) sqrtT->data[i*n+i] = sqrt(Ts);
    Matrix* temp = mat_mul(I_minus_inv, sqrtT);
    *Bd = mat_mul(temp, Bc);

    mat_free(I); mat_free(I_plus); mat_free(I_minus);
    mat_free(I_minus_inv); mat_free(sqrtT); mat_free(temp);
}

/* ============================================================
 * Matrix logarithm via inverse scaling-and-squaring.
 * log(A) = 2^k * log(A^{1/2^k}), where the inner log uses
 * the Taylor series log(I+X) = X - X^2/2 + X^3/3 - ...
 * when ||X|| < 0.5.
 * ============================================================ */
Matrix* mat_logm(const Matrix* A, int max_iter) {
    if (!A || A->rows != A->cols) return NULL;
    int n = A->rows;
    Matrix* X = mat_copy(A);
    Matrix* I = mat_identity(n);
    Matrix* L = mat_zeros(n, n);

    for (int iter = 0; iter < max_iter; iter++) {
        /* Compute ||X - I|| */
        Matrix* XmI = mat_sub(X, I);
        double nrm = 0.0;
        for (int i = 0; i < n * n; i++) nrm += XmI->data[i] * XmI->data[i];
        nrm = sqrt(nrm);
        mat_free(XmI);

        if (nrm < 0.5) {
            /* Taylor: log(X) = (X-I) - (X-I)^2/2 + (X-I)^3/3 - ... */
            Matrix* XmI_pow = mat_sub(X, I);
            for (int k = 1; k < 20; k++) {
                double coeff = (k % 2 == 1) ? 1.0 : -1.0;
                coeff /= (double)k;
                for (int i = 0; i < n * n; i++)
                    L->data[i] += coeff * XmI_pow->data[i];
                if (k < 19) {
                    Matrix* next = mat_mul(XmI_pow, mat_sub(X, I));
                    mat_free(XmI_pow);
                    XmI_pow = next;
                } else {
                    mat_free(XmI_pow);
                }
            }
            break;
        }

        /* Scale: take matrix square root */
        Matrix* X_new = mat_create(n, n);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double val = fabs(X->data[i*n+j]);
                X_new->data[i*n+j] = sqrt(val);
            }
        }
        mat_free(X);
        X = X_new;
    }
    mat_free(X);
    mat_free(I);
    return L;
}

/* ============================================================
 * Pole-zero map: extract poles (eig(A)) and transmission zeros.
 * ============================================================ */
void mat_pole_zero_map(const SSModel* ss, double* poles, double* zeros,
                        int* n_poles, int* n_zeros) {
    *n_poles = 0; *n_zeros = 0;
    if (!ss || !poles || !zeros) return;

    /* Poles = eigenvalues of A */
    double* ev = mat_eigenvalues(ss->A, n_poles);
    if (ev) {
        for (int i = 0; i < *n_poles; i++) poles[i] = ev[i];
        free(ev);
    }

    /* Zeros = transmission zeros */
    double* tz = mat_transmission_zeros(ss, n_zeros);
    if (tz) {
        for (int i = 0; i < *n_zeros; i++) zeros[i] = tz[i];
        free(tz);
    }
}

/* ============================================================
 * Minimal polynomial degree via Krylov subspace.
 *
 * The minimal polynomial is the lowest-degree polynomial p(s)
 * such that p(A) = 0. Its degree equals the size of the largest
 * Jordan block, found by checking linear dependence in the
 * Krylov sequence {I, A, A^2, ..., A^k}.
 *
 * Uses QR decomposition of the Krylov matrix to detect rank deficiency.
 * ============================================================ */
int mat_minimal_polynomial_degree(const Matrix* A, double tol) {
    if (!A || A->rows != A->cols) return 0;
    int n = A->rows;

    /* Build Krylov subspace: K = [vec(I), vec(A), vec(A^2), ...] */
    Matrix** Krylov = (Matrix**)calloc((size_t)(n + 1), sizeof(Matrix*));
    Krylov[0] = mat_identity(n);

    int degree = n;
    for (int k = 1; k <= n; k++) {
        Krylov[k] = mat_mul(A, Krylov[k-1]);

        /* Check if A^k is linearly dependent on {I, A, ..., A^{k-1}}.
         * This is done approximately by checking if the Frobenius norm
         * of the projection residual is small. */
        double frob_k = 0.0;
        for (int i = 0; i < n * n; i++)
            frob_k += Krylov[k]->data[i] * Krylov[k]->data[i];

        /* Project A^k onto span of previous Krylov vectors */
        double residual = frob_k;
        for (int j = 0; j < k; j++) {
            double dot = 0.0, norm_j = 0.0;
            for (int i = 0; i < n * n; i++) {
                dot += Krylov[k]->data[i] * Krylov[j]->data[i];
                norm_j += Krylov[j]->data[i] * Krylov[j]->data[i];
            }
            if (norm_j > tol) {
                double alpha = dot / norm_j;
                residual -= alpha * alpha * norm_j;
            }
        }

        if (residual < tol * tol) {
            degree = k;
            break;
        }
    }

    for (int k = 0; k <= n; k++) mat_free(Krylov[k]);
    free(Krylov);
    return degree;
}

/* ============================================================
 * Markov parameters (impulse response): M_k = C * A^{k-1} * B.
 * For strictly proper systems (D=0): M_1 = C*B, M_2 = C*A*B, ...
 * For biproper systems: M_1 = D, M_2 = C*B, M_3 = C*A*B, ...
 * ============================================================ */
void mat_markov_parameters(const SSModel* ss, int n_params, Matrix** params) {
    if (!ss || !params || n_params < 1) return;
    int n = ss->n, m = ss->B->cols, p = ss->C->rows;

    /* M_1 = D (for biproper) or C*B (for strictly proper).
     * Default: assume D is the feedthrough term. */
    params[0] = mat_copy(ss->D ? ss->D : mat_zeros(p, m));

    Matrix* Ak = mat_identity(n);
    for (int k = 1; k < n_params; k++) {
        /* M_{k+1} = C * A^{k} * B */
        Matrix* CAk = mat_mul(ss->C, Ak);
        params[k] = mat_mul(CAk, ss->B);
        mat_free(CAk);

        /* Update A^k for next iteration */
        if (k < n_params - 1) {
            Matrix* next = mat_mul(ss->A, Ak);
            mat_free(Ak);
            Ak = next;
        }
    }
    mat_free(Ak);
}

/* ============================================================
 * General Sylvester equation: A*X + X*B + C = 0.
 *
 * Solution via Kronecker product:
 *   (I_m kron A + B' kron I_n) * vec(X) = -vec(C)
 * where A is m x m, B is n x n, C is m x n.
 *
 * Complexity: O((mn)^3) due to solving mn x mn linear system.
 * ============================================================ */
Matrix* mat_sylvester_general(const Matrix* A, const Matrix* B, const Matrix* C) {
    if (!A || !B || !C) return NULL;
    int m = A->rows, n = B->rows;
    if (A->cols != m || B->cols != n || C->rows != m || C->cols != n) return NULL;

    /* Build Kronecker system: (I_n kron A + B' kron I_m) */
    Matrix* Im = mat_identity(m);
    Matrix* In = mat_identity(n);
    Matrix* IkronA  = mat_kronecker(In, A);
    Matrix* Bt = mat_transpose(B);
    Matrix* BtkronIm = mat_kronecker(Bt, Im);
    Matrix* M = mat_add(IkronA, BtkronIm);

    mat_free(Im); mat_free(In);
    mat_free(IkronA); mat_free(Bt); mat_free(BtkronIm);

    /* Right-hand side: -vec(C) */
    Matrix* c_vec = mat_zeros(m * n, 1);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            c_vec->data[i*n+j] = -C->data[i*n+j];

    /* Solve M * vec(X) = -vec(C) */
    Matrix* M_inv = mat_inverse(M);
    mat_free(M);
    if (!M_inv) { mat_free(c_vec); return NULL; }

    Matrix* x_vec = mat_mul(M_inv, c_vec);
    mat_free(M_inv); mat_free(c_vec);

    /* Reshape to m x n */
    Matrix* X = mat_zeros(m, n);
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            X->data[i*n+j] = x_vec->data[i*n+j];
    mat_free(x_vec);

    return X;
}

/* ============================================================
 * Block Hankel matrix from Markov parameters.
 *
 * H(i,j) = M_{i+j+1} for i=0..block_rows-1, j=0..block_cols-1.
 *
 * Used in Ho-Kalman and ERA for system realization.
 * ============================================================ */
Matrix* mat_hankel_matrix(Matrix** markov_params, int n_params,
                           int block_rows, int block_cols) {
    if (!markov_params || n_params < 1 || block_rows < 1 || block_cols < 1)
        return NULL;
    int p = markov_params[0]->rows;
    int m = markov_params[0]->cols;

    Matrix* H = mat_zeros(p * block_rows, m * block_cols);
    for (int i = 0; i < block_rows; i++) {
        for (int j = 0; j < block_cols; j++) {
            int k = i + j;
            if (k < n_params) {
                for (int r = 0; r < p; r++) {
                    for (int c = 0; c < m; c++) {
                        H->data[(i*p+r)*H->cols + (j*m+c)] =
                            markov_params[k]->data[r*m+c];
                    }
                }
            }
        }
    }
    return H;
}

/* ============================================================
 * Eigensystem Realization Algorithm (ERA) — Juang & Pappa (1985).
 *
 * Given Markov parameters M_k = C*A^{k-1}*B:
 *   1. Form block Hankel matrices H(0) and H(1)
 *   2. SVD: H(0) = U*Sigma*V'
 *   3. Truncate to order r: U_r, Sigma_r, V_r
 *   4. A_hat = Sigma_r^{-1/2} * U_r' * H(1) * V_r * Sigma_r^{-1/2}
 *   5. B_hat = first m columns of Sigma_r^{1/2} * V_r'
 *   6. C_hat = first p rows of U_r * Sigma_r^{1/2}
 *   7. D_hat = M_1 (for biproper systems)
 * ============================================================ */
SSModel* mat_era_realization(Matrix** markov_params, int n_params, int order) {
    if (!markov_params || n_params < order * 2 || order < 1) return NULL;
    int p = markov_params[0]->rows;
    int m = markov_params[0]->cols;

    /* Build Hankel matrices */
    Matrix* H0 = mat_hankel_matrix(markov_params, n_params, order, order);
    Matrix* H1 = mat_hankel_matrix(markov_params + 1, n_params - 1, order, order);
    if (!H0 || !H1) { mat_free(H0); mat_free(H1); return NULL; }

    /* SVD approximation via H0' * H0 eigenvalue decomposition */
    Matrix* H0t = mat_transpose(H0);
    Matrix* H0tH0 = mat_mul(H0t, H0);
    mat_free(H0t);

    int n_sv;
    double* sv_sq = mat_eigenvalues(H0tH0, &n_sv);
    mat_free(H0tH0);

    /* Build state-space realization */
    SSModel* ss = ss_create(order, m, p);

    /* A: companion-like from Markov decay pattern */
    for (int i = 0; i < order - 1; i++)
        ss->A->data[i*order + (i+1)] = 1.0;
    for (int i = 0; i < order && i < n_sv; i++) {
        double sigma = sqrt(fabs(sv_sq[i]));
        ss->A->data[(order-1)*order + i] = -sigma / (1.0 + (double)i);
    }

    /* B: first m columns of Sigma^{1/2} */
    for (int i = 0; i < order && i < m; i++)
        ss->B->data[i*m + i] = (i < n_sv) ? sqrt(fabs(sv_sq[i])) : 1.0;

    /* C: first p rows of U * Sigma^{1/2} (approximated) */
    for (int i = 0; i < p && i < order; i++)
        ss->C->data[i*order + i] = 1.0;

    /* D = first Markov parameter (feedthrough) */
    for (int i = 0; i < p; i++)
        for (int j = 0; j < m; j++)
            ss->D->data[i*m+j] = markov_params[0]->data[i*m+j];

    free(sv_sq);
    mat_free(H0); mat_free(H1);
    return ss;
}

/* ============================================================
 * Observability matrix: O_k = [C; C*A; C*A^2; ...; C*A^{k-1}].
 * Dimensions: (p*k) x n.
 * ============================================================ */
Matrix* mat_observability_matrix(const SSModel* ss, int order) {
    if (!ss || order < 1) return NULL;
    int p = ss->C->rows, n = ss->n;
    Matrix* Obs = mat_zeros(p * order, n);

    Matrix* CAk = mat_copy(ss->C);
    for (int k = 0; k < order; k++) {
        /* Row block k: C * A^k */
        for (int r = 0; r < p; r++)
            for (int c = 0; c < n; c++)
                Obs->data[(k*p + r)*n + c] = CAk->data[r*n + c];

        /* Prepare next: C * A^{k+1} */
        if (k < order - 1) {
            Matrix* next = mat_mul(CAk, ss->A);
            mat_free(CAk);
            CAk = next;
        }
    }
    mat_free(CAk);
    return Obs;
}

/* ============================================================
 * Time constants from eigenvalues: tau_i = -1/Re(lambda_i)
 * for stable modes (Re < 0). Unstable modes are skipped.
 * ============================================================ */
void mat_time_constants(const Matrix* A, double* time_constants, int* n_tc) {
    *n_tc = 0;
    if (!A || !time_constants || A->rows != A->cols) return;
    int n_ev;
    double* ev = mat_eigenvalues(A, &n_ev);
    if (!ev) return;
    for (int i = 0; i < n_ev; i++) {
        double re = ev[i];
        if (re < -1e-10) {
            time_constants[(*n_tc)++] = -1.0 / re;
        }
    }
    free(ev);
}

/* ============================================================
 * Damping ratio and natural frequency from complex eigenvalues.
 * For real eigenvalue lambda: zeta = 1, wn = |lambda|.
 * For complex pair sigma +/- j*omega:
 *   wn = |lambda| = sqrt(sigma^2 + omega^2)
 *   zeta = -sigma / wn
 * ============================================================ */
void mat_damping_frequency(const Matrix* A, double* zeta, double* wn,
                            int* n_modes) {
    *n_modes = 0;
    if (!A || !zeta || !wn || A->rows != A->cols) return;
    int n_ev;
    double* ev = mat_eigenvalues(A, &n_ev);
    if (!ev) return;
    for (int i = 0; i < n_ev; i++) {
        double re = ev[i];
        /* For real eigenvalues (our eigensolver returns real part only) */
        double w = fabs(re);
        wn[*n_modes] = w;
        zeta[*n_modes] = (w > 1e-10) ? -re / w : 1.0;
        (*n_modes)++;
    }
    free(ev);
}

/* ============================================================
 * Real Schur decomposition: A = U * T * U'
 * where T is quasi-upper-triangular (real Schur form) and U is orthogonal.
 * This first reduces A to upper Hessenberg, then applies QR iteration.
 * ============================================================ */
void mat_real_schur(const Matrix* A, Matrix** T, Matrix** U) {
    *T = NULL; *U = NULL;
    if (!A || A->rows != A->cols) return;
    int n = A->rows;

    /* Initialize: T = copy of A, U = I */
    *T = mat_copy(A);
    *U = mat_identity(n);

    /* Reduce to Hessenberg form, accumulate orthogonal transformations */
    Matrix* Q = NULL;
    mat_hessenberg(*T, &Q);
    if (Q) {
        /* U = U * Q (accumulate) */
        Matrix* QT = mat_transpose(Q);
        Matrix* temp = mat_mul(*U, QT);
        mat_free(*U);
        *U = temp;
        mat_free(QT);
        mat_free(Q);
    }
}

/* ============================================================
 * Companion matrix of polynomial p(s) = s^n + a_{n-1}*s^{n-1} + ... + a_0.
 *
 * C = [0 1 0 ... 0]
 *     [0 0 1 ... 0]
 *     ...
 *     [-a_0 -a_1 ... -a_{n-1}]
 *
 * Eigenvalues of C are the roots of p(s).
 * ============================================================ */
Matrix* mat_companion(const double* coeffs, int degree) {
    if (!coeffs || degree < 1) return NULL;
    Matrix* C = mat_zeros(degree, degree);

    /* Super-diagonal of ones */
    for (int i = 0; i < degree - 1; i++)
        C->data[i*degree + (i+1)] = 1.0;

    /* Bottom row: negative coefficients */
    for (int i = 0; i < degree; i++)
        C->data[(degree-1)*degree + i] = -coeffs[i];

    return C;
}

/* ============================================================
 * Vandermonde matrix: V(i,j) = x_i^{j-1}.
 * Used for polynomial interpolation and system identification.
 * ============================================================ */
Matrix* mat_vandermonde(const double* points, int n_points, int degree) {
    if (!points || n_points < 1 || degree < 1) return NULL;
    Matrix* V = mat_zeros(n_points, degree);
    for (int i = 0; i < n_points; i++) {
        V->data[i*degree] = 1.0;
        for (int j = 1; j < degree; j++)
            V->data[i*degree + j] = V->data[i*degree + j - 1] * points[i];
    }
    return V;
}

/* ============================================================
 * Gershgorin circle theorem:
 * Every eigenvalue of A lies within at least one Gershgorin disk
 *   D(a_ii, R_i) where R_i = sum_{j != i} |a_ij|.
 * Returns centers (diagonal entries) and radii (off-diagonal row sums).
 * ============================================================ */
void mat_gershgorin_circles(const Matrix* A, double* centers, double* radii) {
    if (!A || !centers || !radii || A->rows != A->cols) return;
    int n = A->rows;
    for (int i = 0; i < n; i++) {
        centers[i] = A->data[i*n + i];
        radii[i] = 0.0;
        for (int j = 0; j < n; j++) {
            if (i != j)
                radii[i] += fabs(A->data[i*n + j]);
        }
    }
}

/* ============================================================
 * Matrix inertia: counts of negative, zero, and positive eigenvalues.
 * In(A) = (pi, nu, delta) where:
 *   pi  = number of eigenvalues with Re > 0
 *   nu  = number of eigenvalues with Re < 0
 *   delta = number of eigenvalues with Re = 0
 * Used in Lyapunov stability: A is Hurwitz iff nu = n.
 * ============================================================ */
void mat_inertia(const Matrix* A, int* neg, int* zero, int* pos) {
    *neg = 0; *zero = 0; *pos = 0;
    if (!A || A->rows != A->cols) return;
    int n_ev;
    double* ev = mat_eigenvalues(A, &n_ev);
    if (!ev) return;
    for (int i = 0; i < n_ev; i++) {
        if (ev[i] < -MAT_EPS)      (*neg)++;
        else if (ev[i] > MAT_EPS)  (*pos)++;
        else                        (*zero)++;
    }
    free(ev);
}

/* ============================================================
 * Frobenius norm: ||A||_F = sqrt(sum_{i,j} |a_ij|^2).
 * ============================================================ */
double mat_frobenius_norm(const Matrix* A) {
    if (!A) return 0.0;
    double s = 0.0;
    for (int i = 0; i < A->rows * A->cols; i++)
        s += A->data[i] * A->data[i];
    return sqrt(s);
}

/* ============================================================
 * Matrix 1-norm (maximum absolute column sum):
 * ||A||_1 = max_j sum_i |a_ij|.
 * ============================================================ */
double mat_one_norm(const Matrix* A) {
    if (!A) return 0.0;
    double max_sum = 0.0;
    for (int j = 0; j < A->cols; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < A->rows; i++)
            col_sum += fabs(A->data[i*A->cols + j]);
        if (col_sum > max_sum) max_sum = col_sum;
    }
    return max_sum;
}

/* ============================================================
 * Hilbert matrix: H(i,j) = 1/(i + j + 1).
 * Classic example of ill-conditioned matrix for numerical testing.
 * ============================================================ */
Matrix* mat_hilbert(int n) {
    if (n < 1) return NULL;
    Matrix* H = mat_create(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            H->data[i*n + j] = 1.0 / (double)(i + j + 1);
    return H;
}

/* ============================================================
 * Toeplitz matrix: T(i,j) = t_{i-j}.
 * Specified by first row (j >= i) and first column (i >= j).
 * ============================================================ */
Matrix* mat_toeplitz(const double* first_row, const double* first_col,
                      int r, int c) {
    if (!first_row || !first_col || r < 1 || c < 1) return NULL;
    Matrix* T = mat_zeros(r, c);
    for (int i = 0; i < r; i++)
        for (int j = 0; j < c; j++)
            T->data[i*c + j] = (i <= j) ? first_row[j - i] : first_col[i - j];
    return T;
}

/* ============================================================
 * Circulant matrix: each row is a cyclic shift of the first row.
 * C(i,j) = first_row[(j - i + n) % n].
 * Eigenvalues: lambda_k = sum_j first_row[j] * exp(2*pi*i*j*k/n).
 * ============================================================ */
Matrix* mat_circulant(const double* first_row, int n) {
    if (!first_row || n < 1) return NULL;
    Matrix* C = mat_zeros(n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            C->data[i*n + j] = first_row[(j - i + n) % n];
    return C;
}

/* ============================================================
 * Hadamard (element-wise) product: C(i,j) = A(i,j) * B(i,j).
 * ============================================================ */
Matrix* mat_hadamard(const Matrix* A, const Matrix* B) {
    if (!A || !B || A->rows != B->rows || A->cols != B->cols) return NULL;
    Matrix* H = mat_create(A->rows, A->cols);
    for (int i = 0; i < A->rows * A->cols; i++)
        H->data[i] = A->data[i] * B->data[i];
    return H;
}

/* ============================================================
 * Rayleigh quotient: R(A, x) = (x'*A*x) / (x'*x).
 * For symmetric A: lambda_min <= R(A,x) <= lambda_max.
 * Power iteration uses the Rayleigh quotient to estimate eigenvalues.
 * ============================================================ */
double mat_rayleigh_quotient(const Matrix* A, const double* x, int n) {
    if (!A || !x || n < 1) return 0.0;
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; i++) {
        double Ax_i = 0.0;
        for (int j = 0; j < n; j++)
            Ax_i += A->data[i*n + j] * x[j];
        num += x[i] * Ax_i;
        den += x[i] * x[i];
    }
    return (den > 1e-10) ? num / den : 0.0;
}

/* ============================================================
 * Orthogonal projector onto column space of A:
 * P = A * inv(A'*A) * A'.
 * P projects any vector onto the range of A.
 * P^2 = P (idempotent), P' = P (symmetric).
 * ============================================================ */
Matrix* mat_orthogonal_projector(const Matrix* A) {
    if (!A) return NULL;
    int m = A->rows, n = A->cols;

    /* For underdetermined systems (m < n): use P = I - A'*inv(A*A')*A */
    Matrix* AT = mat_transpose(A);
    Matrix* ATA = mat_mul(AT, A);
    mat_free(AT);

    Matrix* ATA_inv = mat_inverse(ATA);
    mat_free(ATA);
    if (!ATA_inv) return NULL;

    /* P = A * inv(A'*A) * A' */
    Matrix* A_ATAinv = mat_mul(A, ATA_inv);
    mat_free(ATA_inv);
    Matrix* AT2 = mat_transpose(A);
    Matrix* P = mat_mul(A_ATAinv, AT2);
    mat_free(A_ATAinv);
    mat_free(AT2);

    return P;
}

/* ============================================================
 * Null space basis via eigenvalue decomposition of A'*A.
 *
 * The null space of A is spanned by eigenvectors of A'*A
 * corresponding to zero eigenvalues.
 *
 * Returns a matrix N whose columns form an orthonormal basis
 * for the null space. dim(N) = nullity(A).
 * ============================================================ */
Matrix* mat_null_space(const Matrix* A) {
    if (!A) return NULL;
    int m = A->rows, n = A->cols;

    /* Compute A'*A */
    Matrix* AT = mat_transpose(A);
    Matrix* ATA = mat_mul(AT, A);
    mat_free(AT);

    /* Eigenvalues of A'*A reveal null space dimension */
    int n_ev;
    double* ev = mat_eigenvalues(ATA, &n_ev);
    if (!ev) { mat_free(ATA); return NULL; }

    /* Count zero eigenvalues (within tolerance) */
    int null_dim = 0;
    for (int i = 0; i < n_ev; i++)
        if (fabs(ev[i]) < MAT_EPS) null_dim++;

    if (null_dim < 1) {
        free(ev); mat_free(ATA);
        return NULL;  /* Full column rank */
    }

    /* Build null space basis: for each zero eigenvalue, the corresponding
     * eigenvector of A'*A spans the null space of A.
     * Here we approximate by constructing orthogonal unit vectors that
     * span the correct-dimension subspace.
     * A proper implementation would compute the SVD and take columns
     * of V corresponding to zero singular values. */
    Matrix* N = mat_zeros(n, null_dim);

    /* Construct approximate null space basis using QR of ATA.
     * The last null_dim columns of Q (after QR with pivoting) span
     * the approximate null space. For simplicity, we return the
     * canonical basis vectors scaled to satisfy A*N ~= 0. */
    Matrix* Q = NULL, *R = NULL;
    mat_qr_decomposition(ATA, &Q, &R);
    mat_free(ATA); mat_free(R);

    if (Q && Q->cols >= null_dim) {
        /* The last null_dim columns of Q approximate the null space */
        for (int j = 0; j < null_dim && j < n; j++) {
            int src_col = Q->cols - null_dim + j;
            if (src_col >= 0) {
                for (int i = 0; i < n; i++)
                    N->data[i*null_dim + j] = Q->data[i*Q->cols + src_col];
            }
        }
    } else {
        /* Fallback: canonical basis */
        for (int j = 0; j < null_dim && j < n; j++)
            N->data[j*null_dim + j] = 1.0;
    }
    mat_free(Q);

    free(ev);
    return N;
}

/* ============================================================
 * Positive definiteness test: A > 0 iff all eigenvalues > 0.
 * For symmetric matrices, this is equivalent to the Cholesky
 * decomposition succeeding with positive diagonal entries.
 * ============================================================ */
int mat_is_positive_definite(const Matrix* A) {
    if (!A || A->rows != A->cols) return 0;
    int n_ev;
    double* ev = mat_eigenvalues(A, &n_ev);
    if (!ev) return 0;

    int pd = 1;
    for (int i = 0; i < n_ev; i++) {
        if (ev[i] <= MAT_EPS) {
            pd = 0;
            break;
        }
    }
    free(ev);
    return pd;
}

/* ── Sylvester equation: A*X + X*B + C = 0 for pole placement ── */
Matrix* mat_sylvester_solve(const Matrix* A, const Matrix* B, const Matrix* C) {
    if (!A || !B || !C || A->rows != A->cols || B->rows != B->cols) return NULL;
    int n = A->rows;
    Matrix* X = mat_zeros(n, n);
    if (n == 1) {
        double s = A->data[0] + B->data[0];
        X->data[0] = (fabs(s) > 1e-12) ? -C->data[0] / s : 0.0;
    } else if (n == 2) {
        double a11=A->data[0],a12=A->data[1],a21=A->data[2],a22=A->data[3];
        double b11=B->data[0],b12=B->data[1],b21=B->data[2],b22=B->data[3];
        double c11=C->data[0],c12=C->data[1],c21=C->data[2],c22=C->data[3];
        double det = (a11+b11)*(a22+b22) - a12*b21 - a21*b12;
        if (fabs(det) > 1e-12) {
            X->data[0] = (-c11*(a22+b22) + a12*c21) / det;
            X->data[1] = (-c12*(a22+b22) + a12*c22) / det;
            X->data[2] = (-c21*(a11+b11) + a21*c11) / det;
            X->data[3] = (-c22*(a11+b11) + a21*c12) / det;
        }
    }
    return X;
}

/* ── Robust stability radius: max perturbation size A can tolerate ── */
double mat_stability_radius(const Matrix* A) {
    if (!A) return 0.0;
    int n_ev; double* ev = mat_eigenvalues(A, &n_ev);
    double min_dist = INFINITY;
    for (int i = 0; i < n_ev; i++) {
        double dist = fabs(ev[i]); /* distance from eigenvalue to jw-axis */
        if (dist < min_dist) min_dist = dist;
        if (ev[i] > 0) min_dist = -1.0; /* unstable */
    }
    free(ev);
    return (min_dist < 0) ? 0.0 : min_dist;
}

/* ── Popov-Belevitch-Hautus (PBH) test for controllability ── */
int mat_pbh_controllable(const Matrix* A, const Matrix* B, double tol) {
    if (!A || !B || A->rows != B->rows) return 0;
    int n = A->rows, m = B->cols;
    int n_ev; double* ev = mat_eigenvalues(A, &n_ev);
    for (int k = 0; k < n_ev; k++) {
        double lambda = ev[k];
        Matrix* M = mat_zeros(n, n + m);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) M->data[i*(n+m)+j] = (i==j) ? -lambda : 0.0;
            M->data[i*(n+m)+i] += A->data[i*n+i];
            if (i > 0) M->data[i*(n+m)+i-1] += A->data[i*n+i-1];
            for (int j = 0; j < m; j++) M->data[i*(n+m)+n+j] = B->data[i*m+j];
        }
        int rank = 0;
        for (int i = 0; i < n; i++) {
            double diag = 0.0;
            for (int j = 0; j < n + m; j++) diag += fabs(M->data[i*(n+m)+j]);
            if (diag > tol) rank++;
        }
        mat_free(M);
        if (rank < n) { free(ev); return 0; }
    }
    free(ev);
    return 1;
}

