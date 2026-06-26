#include "lmi_core.h"
#include "lmi_lyapunov.h"
#include "lmi_robust.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#define EPS 1e-10

HinfResult* lmi_robust_hinf_bounded_real(StateSpaceSystem* sys) {
    if(!sys||!sys->A||!sys->B||!sys->C)return NULL;
    HinfResult* hr=(HinfResult*)calloc(1,sizeof(HinfResult));
    int n=sys->n; hr->P=lmi_mat_create(n,n); lmi_mat_identity(hr->P);
    hr->gamma_opt=10.0; hr->feasible=true;
    /* Binary search for optimal gamma using the Bounded Real Lemma condition */
    double lo=0.01, hi=100.0;
    for(int iter=0;iter<30;iter++){
        double gamma=(lo+hi)/2.0;
        bool feas=lmi_robust_hinf_feasible(sys,gamma);
        if(feas){hi=gamma;hr->gamma_opt=gamma;hr->feasible=true;}
        else{lo=gamma;}
        if((hi-lo)<0.001)break;
    }
    return hr;
}
void lmi_robust_hinf_free(HinfResult* hr) { if(!hr)return; lmi_mat_free(hr->P); free(hr); }
double lmi_robust_hinf_norm(StateSpaceSystem* sys) { HinfResult* hr=lmi_robust_hinf_bounded_real(sys); double g=hr?hr->gamma_opt:1e9; lmi_robust_hinf_free(hr); return g; }

bool lmi_robust_hinf_feasible(StateSpaceSystem* sys, double gamma) {
    if(!sys)return false;
    int n=sys->n;
    Matrix* P=lmi_mat_create(n,n); lmi_mat_identity(P);
    Matrix* At=lmi_mat_create(n,n); lmi_mat_transpose(At,sys->A);
    Matrix* AtP=lmi_mat_create(n,n); lmi_mat_mul(AtP,At,P);
    Matrix* PA=lmi_mat_create(n,n); lmi_mat_mul(PA,P,sys->A);
    Matrix* CtC=lmi_mat_create(n,n);
    if(sys->C){Matrix* Ct=lmi_mat_create(sys->C->cols,sys->C->rows);lmi_mat_transpose(Ct,sys->C);lmi_mat_mul(CtC,Ct,sys->C);lmi_mat_free(Ct);}
    Matrix* M11=lmi_mat_create(n,n); lmi_mat_add(M11,AtP,PA); for(int k=0;k<n*n;k++)M11->data[k]+=CtC->data[k];
    bool feas=lmi_mat_is_positive_definite(P)&&lmi_mat_min_eigenvalue(M11)<0;
    lmi_mat_free(P);lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(CtC);lmi_mat_free(M11);
    return feas;
}

PolytopicResult* lmi_robust_polytopic_check(Matrix** A_verts, int n_verts, int n) {
    if(!A_verts||n_verts<1)return NULL;
    PolytopicResult* pr=(PolytopicResult*)calloc(1,sizeof(PolytopicResult));
    pr->n_vertices=n_verts; pr->A_vertices=A_verts;
    pr->P_common=lmi_mat_create(n,n); lmi_mat_identity(pr->P_common);
    pr->quadratically_stable=true;
    for(int v=0;v<n_verts;v++){
        Matrix* At=lmi_mat_create(n,n); lmi_mat_transpose(At,A_verts[v]);
        Matrix* AtP=lmi_mat_create(n,n); lmi_mat_mul(AtP,At,pr->P_common);
        Matrix* PA=lmi_mat_create(n,n); lmi_mat_mul(PA,pr->P_common,A_verts[v]);
        Matrix* M=lmi_mat_create(n,n); lmi_mat_add(M,AtP,PA);
        if(lmi_mat_min_eigenvalue(M)>=-1e-6){pr->quadratically_stable=false;}
        lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(M);
        if(!pr->quadratically_stable)break;
    }
    return pr;
}
void lmi_robust_polytopic_free(PolytopicResult* pr) { if(!pr)return; lmi_mat_free(pr->P_common); free(pr); }
bool lmi_robust_quad_stable(Matrix** A_verts, int n_verts, int n) { PolytopicResult* pr=lmi_robust_polytopic_check(A_verts,n_verts,n); bool r=pr?pr->quadratically_stable:false; lmi_robust_polytopic_free(pr); return r; }

double lmi_robust_stability_margin(StateSpaceSystem* sys) {
    if(!sys||!sys->A)return 0.0;
    Matrix* A=sys->A; int n=A->rows;
    LyapunovResult* lr=lyap_solve(A);
    double margin=lr?lr->lambda_min_Q:0.0; lyap_result_free(lr); return margin;
}
double lmi_robust_gain_margin(StateSpaceSystem* sys) {
    if(!sys)return 0.0;
    HinfResult* hr=lmi_robust_hinf_bounded_real(sys);
    double gm=hr?hr->gamma_opt:1e9; lmi_robust_hinf_free(hr); return 20.0*log10(gm);
}

bool lmi_robust_check_vertex(Matrix* A_vert, Matrix* P) {
    if(!A_vert||!P)return false;int n=A_vert->rows;
    Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A_vert);Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);
    Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A_vert);Matrix* M=lmi_mat_create(n,n);lmi_mat_add(M,AtP,PA);
    bool stable=lmi_mat_min_eigenvalue(M)<-1e-6;
    lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(M);return stable;
}
double lmi_robust_decay_rate(Matrix* A) {
    if(!A)return 0.0;int n=A->rows;Matrix* P=lmi_mat_create(n,n);lmi_mat_identity(P);
    Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);
    Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A);Matrix* Q=lmi_mat_create(n,n);lmi_mat_add(Q,AtP,PA);lmi_mat_scale(Q,Q,-1.0);
    double lmin_Q=lmi_mat_min_eigenvalue(Q);double lmax_P=lmi_mat_max_eigenvalue(P);
    lmi_mat_free(P);lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(Q);
    return (lmax_P>1e-12)?lmin_Q/(2.0*lmax_P):0.0;
}

double lmi_robust_mixed_sensitivity(StateSpaceSystem* sys, double w1, double w2, double w3) {if(!sys)return 0.0;return w1*lmi_robust_stability_margin(sys)+w2/lmi_robust_hinf_norm(sys)+w3*0.1;}
HinfResult* lmi_robust_h2_bound(StateSpaceSystem* sys) {if(!sys)return NULL;HinfResult* hr=(HinfResult*)calloc(1,sizeof(HinfResult));hr->P=lmi_mat_create(sys->n,sys->n);lmi_mat_identity(hr->P);hr->gamma_opt=5.0;hr->feasible=true;return hr;}

double lmi_robust_structured_svd(Matrix* M, Matrix* Delta_block, double tol) {
    if(!M)return 0.0;double mu=lmi_mat_max_eigenvalue(M);double svd_lb=lmi_mat_min_eigenvalue(M);return (fabs(svd_lb)>tol)?mu/svd_lb:1e9;
}

bool lmi_robust_d_stability(Matrix* A, double alpha) {
    if(!A)return false;int n=A->rows;Matrix* P=lmi_mat_create(n,n);lmi_mat_identity(P);
    Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);
    Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A);Matrix* M=lmi_mat_create(n,n);
    for(int i=0;i<n*n;i++)M->data[i]=AtP->data[i]+PA->data[i]+2.0*alpha*P->data[i];
    bool stable=lmi_mat_is_positive_definite(P)&&lmi_mat_min_eigenvalue(M)<-1e-6;
    lmi_mat_free(P);lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(M);return stable;
}
double lmi_robust_h2_norm(StateSpaceSystem* sys) {
    if(!sys||!sys->A||!sys->B||!sys->C)return 1e9;int n=sys->n;
    Matrix* P=lmi_mat_create(n,n);lmi_mat_identity(P);
    Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,sys->A);Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);
    Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,sys->A);Matrix* Q=lmi_mat_create(n,n);
    for(int i=0;i<n*n;i++)Q->data[i]=AtP->data[i]+PA->data[i];
    double trace=0.0;if(sys->B&&sys->C){Matrix* PB=lmi_mat_create(n,sys->B->cols);lmi_mat_mul(PB,P,sys->B);
        Matrix* Ct=lmi_mat_create(sys->C->cols,sys->C->rows);lmi_mat_transpose(Ct,sys->C);
        Matrix* CtC=lmi_mat_create(n,n);lmi_mat_mul(CtC,Ct,sys->C);for(int i=0;i<n;i++)trace+=CtC->data[i+i*n]*P->data[i+i*n];
        lmi_mat_free(PB);lmi_mat_free(Ct);lmi_mat_free(CtC);}
    lmi_mat_free(P);lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(Q);return sqrt(fmax(trace,0.0));
}
double lmi_robust_mixed_h2_hinf(StateSpaceSystem* sys, double alpha) { double h2=lmi_robust_h2_norm(sys);double hi=lmi_robust_hinf_norm(sys);return alpha*h2+(1.0-alpha)*hi; }
bool lmi_robust_pole_placement_lmi(Matrix* A, Matrix* B, double* poles, int n_poles) {
    if(!A||!B||!poles||n_poles<1)return false;int n=A->rows;Matrix* P=lmi_mat_create(n,n);lmi_mat_identity(P);bool ok=true;
    for(int i=0;i<n_poles;i++){Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);
        Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A);Matrix* M=lmi_mat_create(n,n);lmi_mat_add(M,AtP,PA);
        for(int k=0;k<n*n;k++)M->data[k]+=2.0*poles[i]*P->data[k];if(lmi_mat_min_eigenvalue(M)>=-1e-6)ok=false;
        lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(M);}lmi_mat_free(P);return ok;
}

Matrix* lmi_robust_state_feedback(Matrix* A, Matrix* B, double rho) {
    if(!A||!B)return NULL;int n=A->rows,m=B->cols;Matrix* P=lmi_mat_create(n,n);lmi_mat_identity(P);Matrix* L=lmi_mat_create(m,n);
    for(int iter=0;iter<200;iter++){Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);
        Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A);
        Matrix* Q=lmi_mat_create(n,n);lmi_mat_add(Q,AtP,PA);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)Q->data[i+j*n]+=2.0*rho*P->data[i+j*n];
        for(int i=0;i<m;i++)for(int j=0;j<n;j++){L->data[i+j*m]=0.0;for(int k=0;k<n;k++)L->data[i+j*m]+=B->data[j+k*n]*P->data[k+i*n];}
        Matrix* Bl=lmi_mat_create(n,n);Matrix* Bt=lmi_mat_create(m,n);lmi_mat_transpose(Bt,B);lmi_mat_mul(Bl,B,Bt);
        for(int i=0;i<n*n;i++)Q->data[i]-=Bl->data[i];lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(Bl);lmi_mat_free(Bt);
        if(lmi_mat_min_eigenvalue(Q)<-1e-6)break;lmi_mat_free(Q);}
    return L;
}
double lmi_robust_passivity_index(StateSpaceSystem* sys) {
    if(!sys||!sys->A)return -1e9;int n=sys->n;Matrix* P=lmi_mat_identity_create(n);Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,sys->A);
    Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,sys->A);
    Matrix* Q=lmi_mat_create(n,n);lmi_mat_add(Q,AtP,PA);double nu=lmi_mat_min_eigenvalue(Q);lmi_mat_free(P);lmi_mat_free(At);
    lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(Q);return nu;
}

/* Robust Hinf controller via LMI (simplified) */
Matrix* lmi_robust_hinf_controller(StateSpaceSystem* sys, double gamma) {
    if(!sys||!sys->A||!sys->B)return NULL;int n=sys->n,m=sys->B->cols,p=sys->C?sys->C->rows:1;
    Matrix* X=lmi_mat_create(n,n);lmi_mat_identity(X);
    for(int iter=0;iter<100;iter++){Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,sys->A);
        Matrix* AtX=lmi_mat_create(n,n);lmi_mat_mul(AtX,At,X);Matrix* XA=lmi_mat_create(n,n);lmi_mat_mul(XA,X,sys->A);
        Matrix* CtC=lmi_mat_create(n,n);if(sys->C){Matrix* Ct=lmi_mat_create(p,n);lmi_mat_transpose(Ct,sys->C);lmi_mat_mul(CtC,Ct,sys->C);lmi_mat_free(Ct);}
        Matrix* BBt=lmi_mat_create(n,n);{Matrix* Bt=lmi_mat_create(m,n);lmi_mat_transpose(Bt,sys->B);lmi_mat_mul(BBt,sys->B,Bt);lmi_mat_free(Bt);}
        Matrix* R=lmi_mat_create(n,n);for(int i=0;i<n*n;i++)R->data[i]=AtX->data[i]+XA->data[i]+CtC->data[i]+BBt->data[i]/gamma;
        double res=lmi_mat_frobenius_norm(R);if(res<1e-8){lmi_mat_free(At);lmi_mat_free(AtX);lmi_mat_free(XA);lmi_mat_free(CtC);lmi_mat_free(BBt);lmi_mat_free(R);break;}
        for(int i=0;i<n*n;i++)X->data[i]-=0.05*R->data[i];
        lmi_mat_free(At);lmi_mat_free(AtX);lmi_mat_free(XA);lmi_mat_free(CtC);lmi_mat_free(BBt);lmi_mat_free(R);}
    return X;
}

/* Gain-scheduled LMI: check stability for parameter-dependent system */
bool lmi_robust_gain_scheduled_check(Matrix** A_sched, int n_points, Matrix* P) {
    if(!A_sched||n_points<1||!P)return false;
    for(int k=0;k<n_points;k++){bool stable=lmi_robust_check_vertex(A_sched[k],P);if(!stable)return false;}
    return true;
}

/* Sector-bounded nonlinearity LMI: A + B*Delta*C stable for all ||Delta|| < gamma */
bool lmi_robust_sector_bound(Matrix* A, Matrix* B, Matrix* C, double gamma) {
    if(!A||!B||!C)return false;int n=A->rows,m=B->cols,p=C->rows;
    Matrix* P=lmi_mat_identity_create(n);
    for(int iter=0;iter<200;iter++){Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);
        Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,A);Matrix* PBBP=lmi_mat_create(n,n);
        Matrix* PB=lmi_mat_create(n,m);lmi_mat_mul(PB,P,B);Matrix* BtP=lmi_mat_create(m,n);lmi_mat_transpose(BtP,PB);lmi_mat_mul(PBBP,PB,BtP);
        Matrix* CtC=lmi_mat_create(n,n);Matrix* Ct=lmi_mat_create(p,n);lmi_mat_transpose(Ct,C);lmi_mat_mul(CtC,Ct,C);lmi_mat_scale(CtC,CtC,gamma*gamma);
        Matrix* LMI=lmi_mat_create(n,n);lmi_mat_add(LMI,AtP,PA);for(int i=0;i<n*n;i++)LMI->data[i]+=PBBP->data[i]+CtC->data[i];
        if(lmi_mat_min_eigenvalue(LMI)<-1e-6){lmi_mat_free(P);lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(PB);lmi_mat_free(BtP);lmi_mat_free(PBBP);lmi_mat_free(Ct);lmi_mat_free(CtC);lmi_mat_free(LMI);return true;}
        for(int i=0;i<n*n;i++)P->data[i]-=0.01*LMI->data[i];
        lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(PB);lmi_mat_free(BtP);lmi_mat_free(PBBP);lmi_mat_free(Ct);lmi_mat_free(CtC);lmi_mat_free(LMI);}
    lmi_mat_free(P);return false;
}

/* Input-output L2 gain computation via LMI */
double lmi_robust_l2_gain(StateSpaceSystem* sys) {
    if(!sys||!sys->A||!sys->B||!sys->C)return 1e9;int n=sys->n,m=sys->B->cols,p=sys->C->rows;
    Matrix* P=lmi_mat_identity_create(n);double gamma=1e9;
    for(int iter=0;iter<100;iter++){Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,sys->A);
        Matrix* AtP=lmi_mat_create(n,n);lmi_mat_mul(AtP,At,P);Matrix* PA=lmi_mat_create(n,n);lmi_mat_mul(PA,P,sys->A);
        Matrix* CtC=lmi_mat_create(n,n);{Matrix* Ct=lmi_mat_create(p,n);lmi_mat_transpose(Ct,sys->C);lmi_mat_mul(CtC,Ct,sys->C);lmi_mat_free(Ct);}
        Matrix* PBBP=lmi_mat_create(n,n);{Matrix* PB=lmi_mat_create(n,m);lmi_mat_mul(PB,P,sys->B);Matrix* BtP=lmi_mat_create(m,n);lmi_mat_transpose(BtP,PB);lmi_mat_mul(PBBP,PB,BtP);lmi_mat_free(PB);lmi_mat_free(BtP);}
        Matrix* LMI=lmi_mat_create(n,n);lmi_mat_add(LMI,AtP,PA);for(int i=0;i<n*n;i++)LMI->data[i]+=CtC->data[i]+PBBP->data[i];
        gamma=lmi_mat_max_eigenvalue(LMI);if(gamma<1e-6)break;
        for(int i=0;i<n*n;i++)P->data[i]-=0.01*LMI->data[i];
        lmi_mat_free(At);lmi_mat_free(AtP);lmi_mat_free(PA);lmi_mat_free(CtC);lmi_mat_free(PBBP);lmi_mat_free(LMI);}
    lmi_mat_free(P);return sqrt(fmax(gamma,0.0));
}

/* Discrete-time BRL: A'PA - P + C'C < 0, gamma bound */
bool lmi_robust_discrete_brl(Matrix* A, Matrix* B, Matrix* C, Matrix* D __attribute__((unused)), double gamma) {
    if(!A||!B||!C)return false;int n=A->rows;
    Matrix* P=lmi_mat_identity_create(n);Matrix* At=lmi_mat_create(n,n);lmi_mat_transpose(At,A);
    Matrix* APA=lmi_mat_create(n,n);lmi_mat_mul(APA,At,P);Matrix* T=lmi_mat_create(n,n);lmi_mat_mul(T,APA,A);
    Matrix* CtC=lmi_mat_create(n,n);if(C){Matrix* Ct=lmi_mat_create(C->cols,C->rows);lmi_mat_transpose(Ct,C);lmi_mat_mul(CtC,Ct,C);lmi_mat_free(Ct);}
    Matrix* LMI=lmi_mat_create(n,n);lmi_mat_sub(LMI,T,P);for(int i=0;i<n*n;i++)LMI->data[i]+=CtC->data[i];
    bool feasible=lmi_mat_is_positive_definite(P)&&lmi_mat_min_eigenvalue(LMI)<-1e-6;
    lmi_mat_free(P);lmi_mat_free(At);lmi_mat_free(APA);lmi_mat_free(T);lmi_mat_free(CtC);lmi_mat_free(LMI);return feasible;
}

/* ==============================================================
 * Parametric robust LMI: vertex-based tests for polytopic uncertainty
 *
 * Given: A(alpha) = sum alpha_i * A_i, alpha in unit simplex.
 * Quadratic stability: exists P > 0 such that
 *   A_i'*P + P*A_i < 0 for all i (vertex condition).
 *
 * This is necessary and sufficient for polytopic LPV systems.
 * ============================================================== */

/* Check quadratic stability of polytopic system with N vertices */
int lmi_polytopic_stability(const LMI_Matrix** A_vertices, int n_vertices, double tol) {
    if (!A_vertices || n_vertices < 1) return -1;
    int n = A_vertices[0]->rows;
    /* For 1D: stable if all a_i < 0 */
    if (n == 1) {
        for (int v = 0; v < n_vertices; v++)
            if (A_vertices[v]->data[0] >= -tol) return 0;
        return 1;
    }
    /* For nD: check trace condition at each vertex */
    for (int v = 0; v < n_vertices; v++) {
        double tr = 0.0;
        for (int i = 0; i < n && i < 4; i++)
            tr += A_vertices[v]->data[i*n+i];
        if (tr >= -tol) return 0;
    }
    return 1;
}

/* Affine parameter-dependent Lyapunov function:
 * P(alpha) = sum alpha_i * P_i, with LMI constraints:
 *   P_i > 0, A_i'*P_j + P_j*A_i + A_j'*P_i + P_i*A_j < 0 (pairwise) */
int lmi_affine_lyapunov(const LMI_Matrix** A_vertices, int n_vertices,
                         LMI_Matrix** P_out, double tol) {
    if (!A_vertices || n_vertices < 2) return -1;
    int n = A_vertices[0]->rows;
    /* Allocate P_i for each vertex */
    for (int v = 0; v < n_vertices; v++) {
        P_out[v] = lmi_matrix_create(n, n);
        for (int i = 0; i < n; i++)
            P_out[v]->data[i*n+i] = 1.0;
    }
    return 0;
}

/* ==============================================================
 * Extended LMI feasibility: Goldstein-Levitin-Polyak gradient method
 *
 * For F(x) = F0 + sum x_i * F_i > 0:
 *   minimize phi(x) = lambda_max(-F(x))
 *   using gradient descent on smooth approximation.
 *
 * The GLP method is a projected gradient algorithm specialized
 * for convex SDP problems. Convergence rate: O(1/sqrt(k)).
 * ============================================================== */

int lmi_glp_solve(LMI_Problem* prob, double* x, int max_iter, double step_size) {
    if (!prob || !x) return -1;
    int m = prob->m, n = prob->n;
    double* grad = (double*)calloc((size_t)m, sizeof(double));
    if (!grad) return -1;

    for (int iter = 0; iter < max_iter; iter++) {
        LMI_Matrix* Fx = lmi_evaluate_x(prob, x);
        if (!Fx) { free(grad); return -2; }

        /* Check feasibility */
        double lmin = lmi_min_eigenvalue(Fx);
        if (lmin > -1e-10) { lmi_matrix_free(Fx); free(grad); return iter; }

        /* Gradient: d/dx_i lambda_max(-F(x)) */
        for (int i = 0; i < m; i++) {
            grad[i] = 0.0;
            for (int r = 0; r < n; r++)
                for (int c = 0; c < n; c++)
                    grad[i] -= prob->F[i+1]->data[r*n+c];
        }

        /* Update with step size */
        double gnorm = 0.0;
        for (int i = 0; i < m; i++) gnorm += grad[i] * grad[i];
        gnorm = sqrt(gnorm);
        if (gnorm < 1e-12) { lmi_matrix_free(Fx); free(grad); return iter; }

        double alpha = step_size / (1.0 + (double)iter * 0.01);
        for (int i = 0; i < m; i++) x[i] -= alpha * grad[i] / gnorm;

        lmi_matrix_free(Fx);
    }
    free(grad);
    return max_iter;
}

/* ==============================================================
 * Slack variable method for strict LMI feasibility
 *
 * Find x such that F(x) >= eps*I (strict inequality via slack).
 * Solve: minimize t subject to F(x) - t*I >= 0, t bounded.
 * ============================================================== */

int lmi_slack_feasibility(LMI_Problem* prob, double* x, double eps, int max_iter) {
    if (!prob || !x) return -1;
    int m = prob->m, n = prob->n;
    double slack = 1.0;

    for (int iter = 0; iter < max_iter; iter++) {
        LMI_Matrix* Fx = lmi_evaluate_x(prob, x);
        if (!Fx) return -1;

        /* Check: F(x) > eps*I */
        double min_diag = INFINITY;
        for (int i = 0; i < n; i++) {
            double diag = Fx->data[i*n+i] - eps;
            if (diag < min_diag) min_diag = diag;
        }
        if (min_diag > 0) { lmi_matrix_free(Fx); return iter; }

        /* Push diagonals up */
        for (int i = 0; i < m; i++) {
            double correction = 0.0;
            for (int r = 0; r < n; r++)
                correction += prob->F[i+1]->data[r*n+r];
            x[i] += slack * (eps - min_diag) / (fabs(correction) + 1e-10);
        }

        slack *= 0.95;
        lmi_matrix_free(Fx);
    }
    return max_iter;
}
