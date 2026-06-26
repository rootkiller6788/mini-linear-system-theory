#include "lmi_schur.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#define EPS 1e-10

BlockMatrix* schur_block_create(Matrix* A, Matrix* B, Matrix* C) {
    if(!A||!B||!C)return NULL;
    BlockMatrix* bm=(BlockMatrix*)calloc(1,sizeof(BlockMatrix));
    bm->A=lmi_mat_copy(A); bm->B=lmi_mat_copy(B); bm->C=lmi_mat_copy(C);
    bm->n=A->rows; bm->m=C->rows;
    return bm;
}
void schur_block_free(BlockMatrix* bm) { if(!bm)return; lmi_mat_free(bm->A); lmi_mat_free(bm->B); lmi_mat_free(bm->C); free(bm); }

SchurResult* schur_compute(BlockMatrix* bm) {
    if(!bm)return NULL;
    SchurResult* sr=(SchurResult*)calloc(1,sizeof(SchurResult));
    sr->C_pd=lmi_mat_is_positive_definite(bm->C);
    sr->cond_C=0.0;
    if(sr->C_pd){
        /* Compute C^{-1} via solve (simplified for n<=3) */
        int m=bm->m; Matrix* Cinv=lmi_mat_create(m,m);
        if(m==1){
            double c11=lmi_mat_get(bm->C,0,0);
            if(fabs(c11)>1e-12){lmi_mat_set(Cinv,0,0,1.0/c11); sr->cond_C=fabs(c11);}
        } else {
            lmi_mat_cholesky(bm->C, Cinv);
        }
        /* S = A - B*C^{-1}*B' */
        Matrix* Bt=lmi_mat_create(bm->m,bm->n); lmi_mat_transpose(Bt,bm->B);
        Matrix* T1=lmi_mat_create(bm->n,bm->m); lmi_mat_mul(T1,bm->B,Cinv);
        Matrix* T2=lmi_mat_create(bm->n,bm->n); lmi_mat_mul(T2,T1,Bt);
        sr->S=lmi_mat_create(bm->n,bm->n); lmi_mat_sub(sr->S,bm->A,T2);
        sr->M_pd=sr->C_pd&&lmi_mat_is_positive_definite(sr->S);
        lmi_mat_free(Cinv); lmi_mat_free(Bt); lmi_mat_free(T1); lmi_mat_free(T2);
    } else {
        sr->S=lmi_mat_copy(bm->A); sr->M_pd=false;
    }
    return sr;
}
void schur_result_free(SchurResult* sr) { if(!sr)return; lmi_mat_free(sr->S); free(sr); }
bool schur_check_pd(BlockMatrix* bm) { SchurResult* sr=schur_compute(bm); bool r=sr?sr->M_pd:false; schur_result_free(sr); return r; }
double schur_cond_upper_bound(BlockMatrix* bm) { if(!bm||!bm->C)return 1e9; return lmi_mat_max_eigenvalue(bm->C)/fmax(lmi_mat_min_eigenvalue(bm->C),1e-12); }

Matrix* schur_complement_matrix(Matrix* A, Matrix* B, Matrix* C) {
    if(!A||!B||!C)return NULL;
    BlockMatrix* bm=schur_block_create(A,B,C);
    SchurResult* sr=schur_compute(bm);
    Matrix* S=sr?lmi_mat_copy(sr->S):NULL;
    schur_result_free(sr); schur_block_free(bm);
    return S;
}
void schur_print(SchurResult* sr) {
    if(!sr){printf("Schur: NULL\n");return;}
    printf("Schur Complement: C PD=%s, M PD=%s, Cond(C)=%.2f\n",sr->C_pd?"YES":"NO",sr->M_pd?"YES":"NO",sr->cond_C);
    if(sr->S){printf("Schur S (%dx%d):\n",sr->S->rows,sr->S->cols); lmi_mat_print(sr->S);}
}

Matrix* schur_riccati_lmi(Matrix* A, Matrix* B, Matrix* Q, Matrix* R) {
    if(!A||!B||!Q||!R)return NULL;
    int n=A->rows,m=B->cols;
    /* Riccati LMI: [A'P + PA + Q   PB; B'P  -R] < 0 with P > 0 */
    Matrix* P=lmi_mat_create(n,n); lmi_mat_identity(P);
    Matrix* At=lmi_mat_create(n,n); lmi_mat_transpose(At,A);
    Matrix* AtP=lmi_mat_create(n,n); lmi_mat_mul(AtP,At,P);
    Matrix* PA=lmi_mat_create(n,n); lmi_mat_mul(PA,P,A);
    Matrix* M11=lmi_mat_create(n,n);
    lmi_mat_add(M11,AtP,PA); /* A'P+PA */
    Matrix* T=lmi_mat_create(n,n);
    lmi_mat_add(T,M11,Q); /* A'P+PA+Q */
    Matrix* PB=lmi_mat_create(n,m); lmi_mat_mul(PB,P,B);
    /* Build block matrix [T PB; PB' -R] */
    Matrix* Blk=lmi_mat_create(n+m,n+m);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)lmi_mat_set(Blk,i,j,lmi_mat_get(T,i,j));
    for(int i=0;i<n;i++)for(int j=0;j<m;j++){lmi_mat_set(Blk,i,n+j,lmi_mat_get(PB,i,j));lmi_mat_set(Blk,n+j,i,lmi_mat_get(PB,i,j));}
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)lmi_mat_set(Blk,n+i,n+j,-lmi_mat_get(R,i,j));
    lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(M11);lmi_mat_free(T);lmi_mat_free(PB);
    return Blk;
}

Matrix* schur_generalized(Matrix* A, Matrix* B, Matrix* C, Matrix* D) {
    if(!A||!B||!C||!D)return NULL;int n=A->rows,m=D->rows;Matrix* Dinv=lmi_mat_create(m,m);
    int ret=lmi_mat_invert_spd(D,Dinv);if(ret!=0){lmi_mat_free(Dinv);return lmi_mat_copy(A);}
    Matrix* BDinv=lmi_mat_create(n,m);lmi_mat_mul(BDinv,B,Dinv);Matrix* S=lmi_mat_create(n,n);lmi_mat_mul(S,BDinv,C);lmi_mat_sub(S,A,S);
    lmi_mat_free(Dinv);lmi_mat_free(BDinv);return S;
}
bool schur_diagonal_dominance(BlockMatrix* bm) {
    if(!bm||!bm->A||!bm->B||!bm->C)return false;int n=bm->n;double dmin=1e9,omax=0.0;
    for(int i=0;i<n;i++){double av=lmi_mat_get(bm->A,i,i);if(av<dmin)dmin=av;}
    for(int i=0;i<n;i++)for(int j=0;j<bm->m;j++){double bv=fabs(lmi_mat_get(bm->B,i,j));if(bv>omax)omax=bv;}
    return dmin>omax*omax*lmi_mat_max_eigenvalue(bm->C);
}
double schur_smw_determinant(Matrix* A, Matrix* U, Matrix* V) {
    if(!A||!U||!V)return 0.0;int n=A->rows,m=U->cols;Matrix* Ainv=lmi_mat_create(n,n);lmi_mat_invert_spd(A,Ainv);
    Matrix* VAinvU=lmi_mat_create(m,m);Matrix* T1=lmi_mat_create(m,n);lmi_mat_mul(T1,V,Ainv);lmi_mat_mul(VAinvU,T1,U);
    double det=1.0;for(int i=0;i<m;i++)det*=(1.0+lmi_mat_get(VAinvU,i,i));for(int i=0;i<n;i++)det*=lmi_mat_get(A,i,i);
    lmi_mat_free(Ainv);lmi_mat_free(VAinvU);lmi_mat_free(T1);return det;
}

double schur_log_det(BlockMatrix* bm) {if(!bm||!bm->C)return 0.0;SchurResult* sr=schur_compute(bm);double ld=sr&&sr->C_pd?log(fmax(lmi_mat_min_eigenvalue(bm->C),1e-12)):0.0;schur_result_free(sr);return ld;}
bool schur_is_controllable_lmi(Matrix* A, Matrix* B) {if(!A||!B)return false;int n=A->rows;Matrix* Wc=lmi_mat_create(n,n);Matrix* Ak=lmi_mat_create(n,n);lmi_mat_identity(Ak);for(int k=0;k<n;k++){Matrix* T=lmi_mat_create(n,n);lmi_mat_mul(T,Ak,B);Matrix* Tt=lmi_mat_create(B->cols,n);lmi_mat_transpose(Tt,T);for(int i=0;i<n;i++)for(int j=0;j<n;j++)Wc->data[i+j*n]+=T->data[i]*Tt->data[j];Matrix* T2=lmi_mat_create(n,n);lmi_mat_mul(T2,Ak,A);lmi_mat_copy_from(Ak,T2);lmi_mat_free(T);lmi_mat_free(Tt);lmi_mat_free(T2);}bool ctrl=lmi_mat_is_positive_definite(Wc);lmi_mat_free(Wc);lmi_mat_free(Ak);return ctrl;}

Matrix* schur_complement_symmetric(Matrix* M, int block_size) {
    if(!M||M->rows!=M->cols)return NULL;int n=M->rows,k=block_size;if(k>=n)return NULL;
    Matrix* A=lmi_mat_create(k,k);Matrix* B=lmi_mat_create(k,n-k);Matrix* C=lmi_mat_create(n-k,n-k);
    for(int i=0;i<k;i++)for(int j=0;j<k;j++)A->data[i+j*k]=M->data[i+j*n];
    for(int i=0;i<k;i++)for(int j=0;j<n-k;j++)B->data[i+j*k]=M->data[i+(k+j)*n];
    for(int i=0;i<n-k;i++)for(int j=0;j<n-k;j++)C->data[i+j*(n-k)]=M->data[k+i+(k+j)*n];
    Matrix* Cinv=lmi_mat_create(n-k,n-k);lmi_mat_invert_spd(C,Cinv);Matrix* Bt=lmi_mat_create(n-k,k);lmi_mat_transpose(Bt,B);
    Matrix* T1=lmi_mat_create(k,n-k);lmi_mat_mul(T1,B,Cinv);Matrix* T2=lmi_mat_create(k,k);lmi_mat_mul(T2,T1,Bt);
    Matrix* S=lmi_mat_create(k,k);lmi_mat_sub(S,A,T2);lmi_mat_free(A);lmi_mat_free(B);lmi_mat_free(C);lmi_mat_free(Cinv);
    lmi_mat_free(Bt);lmi_mat_free(T1);lmi_mat_free(T2);return S;
}
bool schur_is_observable_lmi(Matrix* A, Matrix* C) {
    if(!A||!C)return false;int n=A->rows;Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);
    Matrix* Ct=lmi_mat_create(C->cols,C->rows);lmi_mat_transpose(Ct,C);
    bool obs=schur_is_controllable_lmi(At,Ct);lmi_mat_free(At);lmi_mat_free(Ct);return obs;
}

double schur_condition_number_bound(BlockMatrix* bm) {
    if(!bm||!bm->C)return 1e9;double cn=lmi_mat_cond(bm->C);Matrix* S=schur_complement_matrix(bm->A,bm->B,bm->C);
    double scn=S?lmi_mat_cond(S):1e9;lmi_mat_free(S);return fmax(cn,scn);
}
int schur_inertia(BlockMatrix* bm) {
    if(!bm)return 0;int n=bm->n,m=bm->m;double lambda=lmi_mat_max_eigenvalue(bm->C);
    Matrix* S=schur_complement_matrix(bm->A,bm->B,bm->C);double sl=S?lmi_mat_min_eigenvalue(S):0.0;lmi_mat_free(S);
    int pos=0;if(lambda>0)pos++;if(sl>0)pos++;return pos;
}

Matrix* schur_augmented_lagrangian(Matrix* A, Matrix* B, double rho) {if(!A||!B)return NULL;int n=A->rows,m=B->cols,N=n+m;Matrix* M=lmi_mat_create(N,N);for(int i=0;i<n;i++)for(int j=0;j<n;j++)M->data[i+j*N]=A->data[i+j*n];for(int i=0;i<n;i++)for(int j=0;j<m;j++){M->data[i+(n+j)*N]=B->data[i+j*n];M->data[n+j+i*N]=B->data[i+j*n];}for(int i=0;i<m;i++)M->data[n+i+(n+i)*N]=rho;return M;}
double schur_rayleigh_quotient(BlockMatrix* bm, double* x, double* y) {if(!bm||!x||!y)return 0.0;int n=bm->n,m=bm->m;double num=0.0,den=0.0;for(int i=0;i<n;i++)for(int j=0;j<n;j++)num+=x[i]*bm->A->data[i+j*n]*x[j];for(int i=0;i<n;i++)for(int j=0;j<m;j++)num+=2.0*x[i]*bm->B->data[i+j*n]*y[j];for(int i=0;i<m;i++)for(int j=0;j<m;j++)num+=y[i]*bm->C->data[i+j*m]*y[j];for(int i=0;i<n;i++)den+=x[i]*x[i];for(int i=0;i<m;i++)den+=y[i]*y[i];return den>1e-12?num/den:0.0;}

/* Schur complement for non-symmetric leading block */
Matrix* schur_complement_nonsym(Matrix* A, Matrix* B, Matrix* C, Matrix* D) {
    if(!A||!B||!C||!D)return NULL;int n=A->rows,m=D->rows;
    Matrix* Dinv=lmi_mat_create(m,m);if(lmi_mat_invert_spd(D,Dinv)!=0){lmi_mat_free(Dinv);return NULL;}
    Matrix* CDinv=lmi_mat_create(C->rows,m);lmi_mat_mul(CDinv,C,Dinv);Matrix* S=lmi_mat_create(n,n);lmi_mat_mul(S,CDinv,B);lmi_mat_sub(S,A,S);
    lmi_mat_free(Dinv);lmi_mat_free(CDinv);return S;
}

/* Test if a block matrix satisfies the LMI condition via Schur */
bool schur_lmi_test(Matrix* A, Matrix* B, Matrix* C) {
    if(!A||!B||!C)return false;BlockMatrix* bm=schur_block_create(A,B,C);SchurResult* sr=schur_compute(bm);
    bool ok=sr&&sr->C_pd&&sr->M_pd;schur_result_free(sr);schur_block_free(bm);return ok;
}

/* Schur complement for Lyapunov inequality: A'P + PA + Q - PB(R)^{-1}B'P < 0 */
Matrix* schur_lyapunov_lmi(Matrix* A, Matrix* B, Matrix* Q, Matrix* R, Matrix* P_guess) {
    if(!A||!B||!Q||!R)return NULL;int n=A->rows,m=B->cols;
    Matrix* P=P_guess?lmi_mat_copy(P_guess):lmi_mat_identity_create(n);
    Matrix* Rinv=lmi_mat_create(m,m);lmi_mat_invert_spd(R,Rinv);
    Matrix* PB=lmi_mat_create(n,m);lmi_mat_mul(PB,P,B);Matrix* BtP=lmi_mat_create(m,n);lmi_mat_transpose(BtP,PB);
    Matrix* PBR=lmi_mat_create(n,m);lmi_mat_mul(PBR,PB,Rinv);Matrix* PBRBP=lmi_mat_create(n,n);lmi_mat_mul(PBRBP,PBR,BtP);
    Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);
    Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A);
    Matrix* LMI=lmi_mat_create(n,n);lmi_mat_add(LMI,AtP,PA);for(int i=0;i<n*n;i++)LMI->data[i]+=Q->data[i]-PBRBP->data[i];
    lmi_mat_free(Rinv);lmi_mat_free(PB);lmi_mat_free(BtP);lmi_mat_free(PBR);lmi_mat_free(PBRBP);lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);
    return LMI;
}

/* Condition number of the Schur complement via bounds */
double schur_cond_estimate(BlockMatrix* bm) {
    if(!bm)return 1e9;double cnC=lmi_mat_cond(bm->C);SchurResult* sr=schur_compute(bm);
    double cnS=sr?lmi_mat_cond(sr->S):1e9;schur_result_free(sr);return cnC+cnS;
}

/* Verify the matrix inversion lemma: (A - B*C^{-1}*B')^{-1} = A^{-1} + A^{-1}B(C - B'A^{-1}B)^{-1}B'A^{-1} */
int schur_verify_woodbury(Matrix* A, Matrix* B, Matrix* C, double tol) {
    if(!A||!B||!C||A->rows!=A->cols)return -1;int n=A->rows,m=C->rows;
    Matrix* Ainv=lmi_mat_create(n,n);if(lmi_mat_invert_spd(A,Ainv)!=0){lmi_mat_free(Ainv);return -2;}
    Matrix* S=schur_complement_matrix(C,B,lmi_mat_copy(A));
    Matrix* Sinv=lmi_mat_create(m,m);if(lmi_mat_invert_spd(S,Sinv)!=0){lmi_mat_free(Ainv);lmi_mat_free(S);lmi_mat_free(Sinv);return -3;}
    Matrix* BAinv=lmi_mat_create(m,n);lmi_mat_mul(BAinv,B,Ainv);Matrix* AinvBt=lmi_mat_create(n,m);lmi_mat_transpose(AinvBt,BAinv);
    Matrix* T=lmi_mat_create(n,n);lmi_mat_mul(T,AinvBt,Sinv);lmi_mat_mul(T,T,BAinv);
    for(int i=0;i<n*n;i++)T->data[i]=Ainv->data[i]-T->data[i];
    double err=lmi_mat_frobenius_dist(T,A);lmi_mat_free(Ainv);lmi_mat_free(S);lmi_mat_free(Sinv);lmi_mat_free(BAinv);lmi_mat_free(AinvBt);lmi_mat_free(T);
    return err<tol?0:1;
}

/* Block LDL decomposition for 2x2 block matrices */
int schur_block_ldl(BlockMatrix* bm, Matrix* L, Matrix* D1, Matrix* D2) {
    if(!bm||!L||!D1||!D2)return -1;int n=bm->n,m=bm->m;
    lmi_mat_zeros(L);for(int i=0;i<n;i++)L->data[i+i*n]=1.0;for(int i=0;i<m;i++)L->data[n+i+(n+i)*n]=1.0;
    Matrix* Cinv=lmi_mat_create(m,m);if(lmi_mat_invert_spd(bm->C,Cinv)!=0){lmi_mat_free(Cinv);return -2;}
    for(int i=0;i<n;i++)for(int j=0;j<m;j++){double s=0.0;for(int k=0;k<m;k++)s+=bm->B->data[i+k*n]*Cinv->data[k+j*m];L->data[n+i+(n+j)*n]=s;}
    Matrix* SC=schur_complement_matrix(bm->A,bm->B,bm->C);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)D1->data[i+j*n]=SC?SC->data[i+j*n]:0.0;
    for(int i=0;i<m;i++)for(int j=0;j<m;j++)D2->data[i+j*m]=bm->C->data[i+j*m];
    lmi_mat_free(Cinv);lmi_mat_free(SC);return 0;
}









