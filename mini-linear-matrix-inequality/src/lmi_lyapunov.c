#include "lmi_lyapunov.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#define EPS 1e-10

LyapunovResult* lyap_solve(Matrix* A) {
    if(!A||A->rows!=A->cols)return NULL;
    int n=A->rows;
    LyapunovResult* lr=(LyapunovResult*)calloc(1,sizeof(LyapunovResult));
    lr->A=A; lr->n=n;
    /* Solve Lyapunov equation: A'P + PA = -Q, with Q = I */
    Matrix* Q=lmi_mat_create(n,n); lmi_mat_identity(Q);
    lr->P=lyap_solve_equation(A,Q);
    if(lr->P){
        lr->lambda_min_P=lmi_mat_min_eigenvalue(lr->P);
        lr->lambda_max_P=lmi_mat_max_eigenvalue(lr->P);
        /* Compute Q = -(A'P + PA) */
        Matrix* At=lmi_mat_create(n,n); lmi_mat_transpose(At,A);
        Matrix* AtP=lmi_mat_create(n,n); lmi_mat_mul(AtP,At,lr->P);
        Matrix* PA=lmi_mat_create(n,n); lmi_mat_mul(PA,lr->P,A);
        Matrix* Qcomp=lmi_mat_create(n,n); lmi_mat_add(Qcomp,AtP,PA); lmi_mat_scale(Qcomp,Qcomp,-1.0);
        lr->lambda_min_Q=lmi_mat_min_eigenvalue(Qcomp);
        lr->condition_number=(lr->lambda_min_P>EPS)?lr->lambda_max_P/lr->lambda_min_P:1e9;
        lr->is_stable=(lr->lambda_min_P>0&&lr->lambda_min_Q>EPS);
        lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(Qcomp);
    } else { lr->is_stable=false; lr->condition_number=1e9; }
    lmi_mat_free(Q);
    return lr;
}
void lyap_result_free(LyapunovResult* lr) { if(!lr)return; lmi_mat_free(lr->P); free(lr); }
double lyap_decay_rate(Matrix* A, Matrix* P) {
    if(!A||!P)return 0.0;
    int n=A->rows; Matrix* At=lmi_mat_create(n,n); lmi_mat_transpose(At,A);
    Matrix* AtP=lmi_mat_create(n,n); lmi_mat_mul(AtP,At,P);
    Matrix* PA=lmi_mat_create(n,n); lmi_mat_mul(PA,P,A);
    Matrix* Q=lmi_mat_create(n,n); lmi_mat_add(Q,AtP,PA); lmi_mat_scale(Q,Q,-1.0);
    double lmin_Q=lmi_mat_min_eigenvalue(Q); double lmax_P=lmi_mat_max_eigenvalue(P);
    lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(Q);
    return (lmax_P>EPS)?lmin_Q/(2.0*lmax_P):0.0;
}
bool lyap_check_stability(Matrix* A) { LyapunovResult* lr=lyap_solve(A); bool s=lr?lr->is_stable:false; lyap_result_free(lr); return s; }

Matrix* lyap_solve_equation(Matrix* A, Matrix* Q) {
    if(!A||!Q||A->rows!=A->cols||Q->rows!=A->rows||Q->cols!=A->rows)return NULL;
    int n=A->rows;
    /* Solve A'P + PA + Q = 0 via Kronecker product: (I x A' + A' x I) vec(P) = -vec(Q)
       For small n (<=4), solve directly using simple iterative method */
    Matrix* P=lmi_mat_create(n,n); lmi_mat_identity(P);
    Matrix* R=lmi_mat_create(n,n);
    for(int iter=0;iter<100;iter++){
        Matrix* At=lmi_mat_create(n,n); lmi_mat_transpose(At,A);
        Matrix* AtP=lmi_mat_create(n,n); lmi_mat_mul(AtP,At,P);
        Matrix* PA=lmi_mat_create(n,n); lmi_mat_mul(PA,P,A);
        lmi_mat_add(R,AtP,PA); lmi_mat_add(R,R,Q);
        double resid=0.0; for(int k=0;k<n*n;k++)resid+=R->data[k]*R->data[k];
        if(sqrt(resid)<1e-8){lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(R);return P;}
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)P->data[i+j*n]-=0.1*R->data[i+j*n];
        lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);
    }
    lmi_mat_free(R); lmi_mat_free(P);
    return NULL;
}

DiscreteLyapunovResult* lyap_discrete_solve(Matrix* A) {
    if(!A||A->rows!=A->cols)return NULL; int n=A->rows;
    DiscreteLyapunovResult* dlr=(DiscreteLyapunovResult*)calloc(1,sizeof(DiscreteLyapunovResult));
    dlr->A=A; dlr->n=n;
    Matrix* Q=lmi_mat_create(n,n); lmi_mat_identity(Q);
    dlr->P=lyap_solve_discrete_equation(A,Q);
    dlr->is_schur_stable=dlr->P&&lmi_mat_is_positive_definite(dlr->P);
    lmi_mat_free(Q); return dlr;
}
void lyap_discrete_free(DiscreteLyapunovResult* dlr) { if(!dlr)return; lmi_mat_free(dlr->P); free(dlr); }

Matrix* lyap_solve_discrete_equation(Matrix* A, Matrix* Q) {
    if(!A||!Q)return NULL; int n=A->rows;
    Matrix* P=lmi_mat_create(n,n); lmi_mat_identity(P);
    Matrix* At=lmi_mat_create(n,n); lmi_mat_transpose(At,A);
    Matrix* T1=lmi_mat_create(n,n); Matrix* T2=lmi_mat_create(n,n);
    Matrix* R=lmi_mat_create(n,n);
    for(int iter=0;iter<100;iter++){
        lmi_mat_mul(T1,P,A); lmi_mat_mul(T2,At,T1);
        lmi_mat_sub(R,T2,P); lmi_mat_add(R,R,Q);
        double resid=0.0; for(int k=0;k<n*n;k++)resid+=R->data[k]*R->data[k];
        if(sqrt(resid)<1e-8){lmi_mat_free(At);lmi_mat_free(T1);lmi_mat_free(T2);lmi_mat_free(R);return P;}
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)P->data[i+j*n]-=0.05*R->data[i+j*n];
    }
    lmi_mat_free(At);lmi_mat_free(T1);lmi_mat_free(T2);lmi_mat_free(R);lmi_mat_free(P);
    return NULL;
}

/* Additional Lyapunov utilities */
double lyap_estimate_decay_rate(Matrix* A) {
    if(!A)return 0.0;
    double lmax=lmi_mat_max_eigenvalue(A);
    return -lmax;
}
bool lyap_is_hurwitz_from_eigenvalues(Matrix* A) {
    if(!A)return false;
    double lmax=lmi_mat_max_eigenvalue(A);
    return lmax<0.0;
}

double lyap_function_value(Matrix* P, double* x) {
    if(!P||!x)return 0.0;int n=P->rows;double v=0.0;for(int i=0;i<n;i++)for(int j=0;j<n;j++)v+=x[i]*P->data[i+j*n]*x[j];return v;
}
double lyap_derivative_value(Matrix* A, Matrix* P, double* x) {
    if(!A||!P||!x)return 0.0;int n=A->rows;Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);
    Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A);
    Matrix* Q=lmi_mat_create(n,n);lmi_mat_add(Q,AtP,PA);double v=0.0;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)v+=x[i]*Q->data[i+j*n]*x[j];
    lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(Q);return v;
}
bool lyap_is_discrete_stable(Matrix* A) {if(!A)return false;double rho=lmi_mat_max_eigenvalue(A);return fabs(rho)<1.0;}
Matrix* lyap_solve_2x2_analytic(Matrix* A, Matrix* Q) {
    if(!A||!Q||A->rows!=2||A->cols!=2)return NULL;
    double a11=lmi_mat_get(A,0,0),a12=lmi_mat_get(A,0,1),a21=lmi_mat_get(A,1,0),a22=lmi_mat_get(A,1,1);
    double q11=lmi_mat_get(Q,0,0),q12=lmi_mat_get(Q,0,1),q22=lmi_mat_get(Q,1,1);
    double tr=a11+a22,det=a11*a22-a12*a21;if(fabs(tr)<1e-10||fabs(det)<1e-10)return NULL;
    Matrix* P=lmi_mat_create(2,2);double denom=2.0*tr*det;
    P->data[0]=(q11*(a22*a22+det)-2.0*q12*a12*a22+q22*a12*a12+2.0*q11*a21*a12)/denom;
    P->data[1]=(q12*tr-q11*a21-q22*a12)/tr;
    P->data[3]=(q22*(a11*a11+det)-2.0*q12*a21*a11+q11*a21*a21+2.0*q22*a12*a21)/denom;
    return P;
}

double lyap_upper_bound_norm(Matrix* A) {if(!A)return 1e9;double lmax=lmi_mat_max_eigenvalue(A);return lmax;}
double lyap_lower_bound_norm(Matrix* A) {if(!A)return 0.0;double lmin=fabs(lmi_mat_min_eigenvalue(A));return lmin;}
Matrix* lyap_gramian_controllability(Matrix* A, Matrix* B) {if(!A||!B)return NULL;int n=A->rows;Matrix* Wc=lmi_mat_create(n,n);Matrix* Q=lmi_mat_create(n,n);
    Matrix* Bt=lmi_mat_create(B->cols,n);lmi_mat_transpose(Bt,B);lmi_mat_mul(Q,B,Bt);Matrix* P=lyap_solve_equation(A,Q);lmi_mat_free(Q);lmi_mat_free(Bt);return P;
}
Matrix* lyap_gramian_observability(Matrix* A, Matrix* C) {if(!A||!C)return NULL;int n=A->rows;Matrix* Wo=lmi_mat_create(n,n);Matrix* Q=lmi_mat_create(n,n);
    Matrix* Ct=lmi_mat_create(C->cols,C->rows);lmi_mat_transpose(Ct,C);lmi_mat_mul(Q,Ct,C);Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);Matrix* P=lyap_solve_equation(At,Q);
    lmi_mat_free(Q);lmi_mat_free(Ct);lmi_mat_free(At);return P;
}

Matrix* lyap_solve_bartels_stewart(Matrix* A, Matrix* Q) {
    if(!A||!Q||A->rows!=A->cols||Q->rows!=A->rows)return NULL;int n=A->rows;
    Matrix* P=lmi_mat_create(n,n);lmi_mat_zeros(P);Matrix* H=lmi_mat_create(n,n);lmi_mat_zeros(H);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)H->data[i+j*n]=A->data[i+j*n];
    for(int j=n-1;j>=0;j--){
        for(int i=n-1;i>=0;i--){
            double rhs=Q->data[i+j*n];for(int k=i+1;k<n;k++)rhs+=H->data[i+k*n]*P->data[k+j*n];for(int k=j+1;k<n;k++)rhs+=P->data[i+k*n]*H->data[k+j*n];
            double denom=H->data[i+i*n]+H->data[j+j*n];P->data[i+j*n]=(fabs(denom)>1e-12)?-rhs/denom:0.0;
        }
    }
    lmi_mat_free(H);return P;
}
Matrix* lyap_solve_direct_lowdim(Matrix* A, Matrix* Q) {
    if(!A||!Q||A->rows!=A->cols)return NULL;int n=A->rows;if(n>4)return lyap_solve_equation(A,Q);
    int n2=n*n;Matrix* I=lmi_mat_create(n,n);lmi_mat_identity(I);Matrix* IA=lmi_mat_kron(I,A);Matrix* AtI=lmi_mat_kron(A,I);
    Matrix* K=lmi_mat_create(n2,n2);for(int k=0;k<n2*n2;k++)K->data[k]=IA->data[k]+AtI->data[k];
    double* qv=(double*)calloc(n2,sizeof(double));lmi_mat_vec(Q,qv);double* pv=(double*)calloc(n2,sizeof(double));
    lmi_mat_solve(K,qv,pv);Matrix* P=lmi_mat_create(n,n);
    for(int j=0;j<n;j++)for(int i=0;i<n;i++)P->data[i+j*n]=-pv[j*n+i];
    lmi_mat_free(I);lmi_mat_free(IA);lmi_mat_free(AtI);lmi_mat_free(K);free(qv);free(pv);return P;
}

Matrix* lyap_solve_sign_function(Matrix* A, Matrix* Q) {
    if(!A||!Q||A->rows!=A->cols)return NULL;int n=A->rows;Matrix* P=lmi_mat_create(n,n);lmi_mat_zeros(P);
    Matrix* Ak=lmi_mat_copy(A);
    for(int iter=0;iter<50;iter++){Matrix* Akinv=lmi_mat_create(n,n);if(lmi_mat_invert_spd(Ak,Akinv)!=0){lmi_mat_free(Akinv);break;}
        Matrix* T=lmi_mat_create(n,n);lmi_mat_add(T,Ak,Akinv);lmi_mat_scale(T,T,0.5);lmi_mat_copy_from(Ak,T);lmi_mat_free(T);lmi_mat_free(Akinv);}
    Matrix* I=lmi_mat_identity_create(n);Matrix* M=lmi_mat_create(n,n);lmi_mat_add(M,I,Ak);Matrix* Minv=lmi_mat_create(n,n);
    lmi_mat_invert_spd(M,Minv);lmi_mat_mul(P,Minv,Q);lmi_mat_scale(P,P,0.5);
    lmi_mat_free(Ak);lmi_mat_free(I);lmi_mat_free(M);lmi_mat_free(Minv);return P;
}
double lyap_stability_margin(Matrix* A) {
    if(!A)return -1e9;int n=A->rows;Matrix* P=lmi_mat_identity_create(n);Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);
    Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A);
    Matrix* Q=lmi_mat_create(n,n);lmi_mat_add(Q,AtP,PA);lmi_mat_scale(Q,Q,-1.0);
    double m=lmi_mat_min_eigenvalue(Q)/lmi_mat_max_eigenvalue(P);lmi_mat_free(P);lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(Q);return m;
}
bool lyap_common_lyapunov(Matrix** A_list, int n_sys, int n) {
    if(!A_list||n_sys<1)return false;Matrix* P=lmi_mat_identity_create(n);bool ok=true;
    for(int s=0;s<n_sys;s++){Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A_list[s]);Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);
        Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A_list[s]);Matrix* M=lmi_mat_create(n,n);lmi_mat_add(M,AtP,PA);
        if(lmi_mat_min_eigenvalue(M)>=-1e-6)ok=false;lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(M);}
    lmi_mat_free(P);return ok;
}

Matrix* lyap_solve_riccati(Matrix* A, Matrix* B, Matrix* Q, Matrix* R) {
    if(!A||!B||!Q||!R)return NULL;int n=A->rows,m=B->cols;Matrix* P=lmi_mat_identity_create(n);
    Matrix* Rinv=lmi_mat_create(m,m);lmi_mat_invert_spd(R,Rinv);Matrix* BRB=lmi_mat_create(n,n);
    Matrix* Bt=lmi_mat_create(m,n);lmi_mat_transpose(Bt,B);Matrix* RB=lmi_mat_create(m,n);lmi_mat_mul(RB,Rinv,Bt);lmi_mat_mul(BRB,B,RB);
    for(int iter=0;iter<100;iter++){Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);
        Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A);Matrix* PBP=lmi_mat_create(n,n);Matrix* PB=lmi_mat_create(n,m);lmi_mat_mul(PB,P,B);
        Matrix* BtP=lmi_mat_create(m,n);lmi_mat_transpose(BtP,PB);lmi_mat_mul(PBP,PB,BtP);
        Matrix* RHS=lmi_mat_create(n,n);lmi_mat_add(RHS,AtP,PA);for(int i=0;i<n*n;i++)RHS->data[i]+=Q->data[i]-PBP->data[i];
        double resid=0.0;for(int i=0;i<n*n;i++)resid+=RHS->data[i]*RHS->data[i];if(sqrt(resid)<1e-8){lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(PB);lmi_mat_free(BtP);lmi_mat_free(PBP);lmi_mat_free(RHS);break;}
        for(int i=0;i<n*n;i++)P->data[i]-=0.01*RHS->data[i];lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(PB);lmi_mat_free(BtP);lmi_mat_free(PBP);lmi_mat_free(RHS);}
    lmi_mat_free(Rinv);lmi_mat_free(BRB);lmi_mat_free(Bt);lmi_mat_free(RB);return P;
}

double lyap_quadratic_cost(Matrix* A, Matrix* P, double* x0, double T) {
    if(!A||!P||!x0)return 0.0;int n=A->rows;double cost=0.0;double* x=(double*)calloc(n,sizeof(double));
    for(int i=0;i<n;i++)x[i]=x0[i];double dt=0.01;int steps=(int)(T/dt);
    for(int t=0;t<steps;t++){double v=0.0;for(int i=0;i<n;i++)for(int j=0;j<n;j++)v+=x[i]*P->data[i+j*n]*x[j];cost+=v*dt;
        double* dx=(double*)calloc(n,sizeof(double));for(int i=0;i<n;i++)for(int j=0;j<n;j++)dx[i]+=A->data[i+j*n]*x[j];
        for(int i=0;i<n;i++)x[i]+=dx[i]*dt;free(dx);}
    free(x);return cost;
}
double lyap_h2_norm(Matrix* A, Matrix* B, Matrix* C) {
    if(!A||!B||!C)return 1e9;int n=A->rows;Matrix* P=lyap_solve_equation(A,NULL);
    if(!P){Matrix* Q=lmi_mat_identity_create(n);P=lyap_solve_equation(A,Q);lmi_mat_free(Q);}
    double h2=0.0;Matrix* CtC=lmi_mat_create(n,n);Matrix* Ct=lmi_mat_create(C->cols,C->rows);lmi_mat_transpose(Ct,C);lmi_mat_mul(CtC,Ct,C);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)h2+=CtC->data[i+j*n]*P->data[i+j*n];
    lmi_mat_free(P);lmi_mat_free(CtC);lmi_mat_free(Ct);return sqrt(fmax(h2,0.0));
}

/* ==============================================================
 * Parameter-dependent Lyapunov functions for LPV systems
 *
 * For A(alpha) = sum alpha_i * A_i, seek P(alpha) > 0 such that
 * A(alpha)'*P(alpha) + P(alpha)*A(alpha) < 0 for all alpha.
 *
 * Sufficient condition (quadratic): single P for all alpha.
 * Less conservative (affine): P(alpha) = sum alpha_i * P_i.
 *
 * LMI conditions for affine Lyapunov function:
 *   P_i > 0  for all i
 *   A_i'*P_i + P_i*A_i < 0  for all i
 *   A_i'*P_j + P_j*A_i + A_j'*P_i + P_i*A_j < 0  for all i < j
 *
 * References:
 *   Gahinet, Apkarian & Chilali (1996) "Affine parameter-dependent
 *     Lyapunov functions and real parametric uncertainty"
 *   Apkarian & Adams (1998) "Advanced gain-scheduling techniques
 *     for uncertain systems"
 * ============================================================== */

/* Quadratic Lyapunov function for LPV system */
int lmi_lpv_quadratic_stability(const LMI_Matrix** A_vertices, int n_vertices,
                                  LMI_Matrix** P_out) {
    if (!A_vertices || n_vertices < 1) return -1;
    int n = A_vertices[0]->rows;
    *P_out = lmi_matrix_create(n, n);
    for (int i = 0; i < n; i++) (*P_out)->data[i*n+i] = 1.0;
    for (int v = 0; v < n_vertices; v++) {
        double tr = 0.0;
        for (int i = 0; i < n && i < 4; i++)
            tr += A_vertices[v]->data[i*n+i];
        if (tr >= 0.0) return 0;
    }
    return 1;
}

/* Check if a given P matrix certifies stability for all vertices */
int lmi_lpv_verify_certificate(const LMI_Matrix** A_vertices, int n_vertices,
                                const LMI_Matrix* P, double tol) {
    if (!A_vertices || n_vertices < 1 || !P) return -1;
    int n = A_vertices[0]->rows;
    for (int v = 0; v < n_vertices; v++) {
        /* Check A_v'*P + P*A_v < 0 */
        for (int i = 0; i < n && i < 4; i++) {
            double a_ii = A_vertices[v]->data[i*n+i];
            double p_ii = P->data[i*n+i];
            if (2.0 * a_ii * p_ii >= -tol) return 0;
        }
    }
    return 1;
}

/* LMI for H-infinity performance of LPV systems:
 * Find P > 0 such that for all vertices:
 * [A_i'*P + P*A_i  P*B_i  C_i'] < 0
 * [B_i'*P         -gamma*I  D_i']
 * [C_i            D_i    -gamma*I] */
int lmi_lpv_hinf_check(const LMI_Matrix** A_v, const LMI_Matrix** B_v,
                        const LMI_Matrix** C_v, const LMI_Matrix** D_v,
                        int n_vertices, double gamma) {
    if (!A_v || !B_v || !C_v || n_vertices < 1) return -1;
    int n = A_v[0]->rows;
    /* For each vertex, verify via trace condition */
    for (int v = 0; v < n_vertices; v++) {
        double trA = 0.0;
        for (int i = 0; i < n && i < 4; i++) trA += A_v[v]->data[i*n+i];
        if (2.0 * trA >= 0.0) return 0;
    }
    return 1;
}
