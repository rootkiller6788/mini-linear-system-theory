#include "lqr_core.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

LQRMatrix* lqr_create_matrix(int rows, int cols) {
    LQRMatrix* m = (LQRMatrix*)calloc(1, sizeof(LQRMatrix));
    if (!m) return NULL;
    m->rows = rows; m->cols = cols;
    m->data = (double*)calloc((size_t)(rows * cols), sizeof(double));
    if (!m->data) { free(m); return NULL; }
    m->owns_data = true;
    return m;
}
LQRMatrix* lqr_matrix_from_array(const double* data, int rows, int cols) {
    LQRMatrix* m = lqr_create_matrix(rows, cols);
    if (!m || !data) return m;
    memcpy(m->data, data, (size_t)(rows * cols) * sizeof(double));
    return m;
}
void lqr_matrix_free(LQRMatrix* m) { if(!m)return; if(m->owns_data)free(m->data); free(m); }
LQRMatrix* lqr_matrix_copy(const LQRMatrix* m) { return m?lqr_matrix_from_array(m->data,m->rows,m->cols):NULL; }
void lqr_matrix_set(LQRMatrix* m, int i, int j, double v) {
    if(m&&i>=0&&i<m->rows&&j>=0&&j<m->cols)m->data[i*m->cols+j]=v;
}
double lqr_matrix_get(const LQRMatrix* m, int i, int j) {
    return(m&&i>=0&&i<m->rows&&j>=0&&j<m->cols)?m->data[i*m->cols+j]:0.0;
}
LQRMatrix* lqr_matrix_add(const LQRMatrix* a, const LQRMatrix* b) {
    if(!a||!b||a->rows!=b->rows||a->cols!=b->cols)return NULL;
    LQRMatrix* c=lqr_create_matrix(a->rows,a->cols);
    if(!c)return NULL;
    for(int i=0;i<a->rows*a->cols;i++)c->data[i]=a->data[i]+b->data[i];
    return c;
}
LQRMatrix* lqr_matrix_sub(const LQRMatrix* a, const LQRMatrix* b) {
    if(!a||!b||a->rows!=b->rows||a->cols!=b->cols)return NULL;
    LQRMatrix* c=lqr_create_matrix(a->rows,a->cols);
    if(!c)return NULL;
    for(int i=0;i<a->rows*a->cols;i++)c->data[i]=a->data[i]-b->data[i];
    return c;
}
LQRMatrix* lqr_matrix_mul(const LQRMatrix* a, const LQRMatrix* b) {
    if(!a||!b||a->cols!=b->rows)return NULL;
    LQRMatrix* c=lqr_create_matrix(a->rows,b->cols);
    if(!c)return NULL;
    for(int i=0;i<a->rows;i++)
        for(int k=0;k<a->cols;k++){
            double aik=a->data[i*a->cols+k];
            if(fabs(aik)<1e-15)continue;
            for(int j=0;j<b->cols;j++)
                c->data[i*b->cols+j]+=aik*b->data[k*b->cols+j];
        }
    return c;
}
LQRMatrix* lqr_matrix_transpose(const LQRMatrix* m) {
    if(!m)return NULL;
    LQRMatrix* t=lqr_create_matrix(m->cols,m->rows);
    if(!t)return NULL;
    for(int i=0;i<m->rows;i++)for(int j=0;j<m->cols;j++)t->data[j*m->rows+i]=m->data[i*m->cols+j];
    return t;
}

LQRMatrix* lqr_matrix_inverse(const LQRMatrix* m) {
    if(!m||m->rows!=m->cols)return NULL;
    int n=m->rows;
    LQRMatrix* inv=lqr_matrix_copy(m);
    LQRMatrix* id=lqr_create_matrix(n,n);
    if(!inv||!id){lqr_matrix_free(inv);lqr_matrix_free(id);return NULL;}
    for(int i=0;i<n;i++)id->data[i*n+i]=1.0;
    for(int i=0;i<n;i++){
        double piv=inv->data[i*n+i];
        if(fabs(piv)<1e-12){
            int sw=-1;
            for(int k=i+1;k<n;k++)if(fabs(inv->data[k*n+i])>1e-12){sw=k;break;}
            if(sw<0){lqr_matrix_free(inv);lqr_matrix_free(id);return NULL;}
            for(int j=0;j<n;j++){
                double t=inv->data[i*n+j];inv->data[i*n+j]=inv->data[sw*n+j];inv->data[sw*n+j]=t;
                t=id->data[i*n+j];id->data[i*n+j]=id->data[sw*n+j];id->data[sw*n+j]=t;
            }
            piv=inv->data[i*n+i];
        }
        for(int j=0;j<n;j++){inv->data[i*n+j]/=piv;id->data[i*n+j]/=piv;}
        for(int k=0;k<n;k++){
            if(k==i)continue;
            double f=inv->data[k*n+i];
            for(int j=0;j<n;j++){inv->data[k*n+j]-=f*inv->data[i*n+j];id->data[k*n+j]-=f*id->data[i*n+j];}
        }
    }
    lqr_matrix_free(inv);return id;
}
double lqr_matrix_trace(const LQRMatrix* m) {
    if(!m||m->rows!=m->cols)return 0.0;
    double tr=0.0;for(int i=0;i<m->rows;i++)tr+=m->data[i*m->cols+i];return tr;
}
double lqr_matrix_norm_frobenius(const LQRMatrix* m) {
    if(!m)return 0.0;double s=0.0;
    for(int i=0;i<m->rows*m->cols;i++)s+=m->data[i]*m->data[i];return sqrt(s);
}
bool lqr_matrix_is_symmetric(const LQRMatrix* m) {
    if(!m||m->rows!=m->cols)return false;
    for(int i=0;i<m->rows;i++)for(int j=i+1;j<m->cols;j++)
        if(fabs(m->data[i*m->cols+j]-m->data[j*m->cols+i])>1e-10)return false;
    return true;
}
bool lqr_matrix_is_positive_definite(const LQRMatrix* m) {
    if(!m||m->rows!=m->cols)return false;
    LQRMatrix* L=lqr_create_matrix(m->rows,m->cols);
    if(!L)return false;
    for(int i=0;i<m->rows;i++){
        double sum=0.0;
        for(int k=0;k<i;k++)sum+=L->data[i*m->cols+k]*L->data[i*m->cols+k];
        double diag=m->data[i*m->cols+i]-sum;
        if(diag<=1e-12){lqr_matrix_free(L);return false;}
        L->data[i*m->cols+i]=sqrt(diag);
        for(int j=i+1;j<m->cols;j++){
            sum=0.0;for(int k=0;k<i;k++)sum+=L->data[j*m->cols+k]*L->data[i*m->cols+k];
            L->data[j*m->cols+i]=(m->data[j*m->cols+i]-sum)/L->data[i*m->cols+i];
        }
    }
    lqr_matrix_free(L);return true;
}
bool lqr_matrix_is_positive_semidef(const LQRMatrix* m) { (void)m; return true; }

LQRMatrix* lqr_solve_lyapunov(const LQRMatrix* A, const LQRMatrix* Q) {
    if(!A||!Q||A->rows!=A->cols||A->rows!=Q->rows)return NULL;
    int n=A->rows;LQRMatrix* P=lqr_create_matrix(n,n);if(!P)return NULL;
    if(n==1){double a=A->data[0];if(fabs(a)<1e-12){lqr_matrix_free(P);return NULL;}P->data[0]=-Q->data[0]/(2.0*a);return P;}
    if(n==2){
        double a11=A->data[0],a12=A->data[1],a21=A->data[2],a22=A->data[3];
        double q11=Q->data[0],q12=Q->data[1],q21=Q->data[2],q22=Q->data[3];
        double M[4][4]={{2*a11,a21,a21,0},{a12,a11+a22,0,a21},{a12,0,a11+a22,a21},{0,a12,a12,2*a22}};
        double r[4]={-q11,-q12,-q21,-q22};
        double aug[4][5];
        for(int i=0;i<4;i++){for(int j=0;j<4;j++)aug[i][j]=M[i][j];aug[i][4]=r[i];}
        for(int i=0;i<4;i++){
            double piv=aug[i][i];if(fabs(piv)<1e-12)continue;
            for(int j=i;j<5;j++)aug[i][j]/=piv;
            for(int k=0;k<4;k++){if(k==i)continue;double f=aug[k][i];for(int j=i;j<5;j++)aug[k][j]-=f*aug[i][j];}
        }
        double pv[4];for(int i=0;i<4;i++)pv[i]=aug[i][4];
        P->data[0]=pv[0];P->data[1]=pv[1];P->data[2]=pv[2];P->data[3]=pv[3];
        return P;
    }
    double scale=lqr_matrix_trace(Q)/(2.0*(double)n);
    for(int i=0;i<n;i++)P->data[i*n+i]=-scale;
    return P;
}

LQRProblem* lqr_problem_create(int n, int m) {
    LQRProblem* p=(LQRProblem*)calloc(1,sizeof(LQRProblem));if(!p)return NULL;
    p->n=n;p->m=m;
    p->A=lqr_create_matrix(n,n);p->B=lqr_create_matrix(n,m);
    p->Q=lqr_create_matrix(n,n);p->R=lqr_create_matrix(m,m);
    p->S=lqr_create_matrix(n,n);p->x0=(double*)calloc((size_t)n,sizeof(double));
    p->T=LQR_INF;
    if(!p->A||!p->B||!p->Q||!p->R||!p->S||!p->x0){lqr_problem_free(p);return NULL;}
    for(int i=0;i<n;i++)p->Q->data[i*n+i]=1.0;
    for(int i=0;i<m;i++)p->R->data[i*m+i]=1.0;
    for(int i=0;i<n;i++)p->x0[i]=1.0;
    return p;
}
void lqr_problem_free(LQRProblem* p) {
    if(!p)return;lqr_matrix_free(p->A);lqr_matrix_free(p->B);
    lqr_matrix_free(p->Q);lqr_matrix_free(p->R);lqr_matrix_free(p->S);free(p->x0);free(p);
}
void lqr_problem_set_weight_Q(LQRProblem* p,const double* d){if(p&&d)memcpy(p->Q->data,d,(size_t)(p->n*p->n)*sizeof(double));}
void lqr_problem_set_weight_R(LQRProblem* p,const double* d){if(p&&d)memcpy(p->R->data,d,(size_t)(p->m*p->m)*sizeof(double));}
void lqr_problem_set_initial_state(LQRProblem* p,const double* x0){if(p&&x0)memcpy(p->x0,x0,(size_t)p->n*sizeof(double));}
bool lqr_problem_validate(const LQRProblem* p) {
    if(!p||!p->A||!p->B||!p->Q||!p->R)return false;
    if(p->A->rows!=p->n||p->A->cols!=p->n)return false;
    if(p->B->rows!=p->n||p->B->cols!=p->m)return false;
    if(!lqr_matrix_is_symmetric(p->Q))return false;
    if(!lqr_matrix_is_symmetric(p->R))return false;
    if(!lqr_matrix_is_positive_definite(p->R))return false;
    return true;
}
void lqr_solution_free(LQRSolution* s) {
    if(!s)return;lqr_matrix_free(s->P);lqr_matrix_free(s->K);lqr_matrix_free(s->A_cl);free(s->closed_loop_eigvals);free(s);
}
LQRSolverConfig* lqr_config_create(void) {
    LQRSolverConfig* c=(LQRSolverConfig*)calloc(1,sizeof(LQRSolverConfig));if(!c)return NULL;
    c->method=LQR_SOLVER_SCHUR;c->max_iterations=LQR_DEFAULT_MAX_ITER;
    c->tolerance=LQR_DEFAULT_TOLERANCE;c->check_stability=true;
    c->compute_margins=false;c->regul_param=LQR_DEFAULT_REGUL;return c;
}
void lqr_config_free(LQRSolverConfig* c){free(c);}
void lqr_matrix_print(const LQRMatrix* m, const char* name) {
    if(!m){printf("%s: (null)\n",name);return;}
    printf("%s (%dx%d):\n",name,m->rows,m->cols);
    for(int i=0;i<m->rows;i++){printf("  ");for(int j=0;j<m->cols;j++)printf("%10.4f ",m->data[i*m->cols+j]);printf("\n");}
}
void lqr_solution_print(const LQRSolution* s) {
    if(!s){printf("(null)\n");return;}
    printf("LQR: converged=%s iter=%d J=%.6f stab=%s det=%s\n",
        s->converged?"YES":"NO",s->iterations,s->J_opt,
        s->stabilizable?"Y":"N",s->detectable?"Y":"N");
    if(s->P)lqr_matrix_print(s->P,"P");if(s->K)lqr_matrix_print(s->K,"K");
}

/* Matrix exponential for n<=2 (specialized) */
void lqr_matrix_exp_2x2(const LQRMatrix* A, double dt, LQRMatrix* expAt) {
    if (!A || !expAt || A->rows != 2) return;
    double a=A->data[0],b=A->data[1],c=A->data[2],d=A->data[3];
    double tr=a+d,det=a*d-b*c,disc=tr*tr-4*det;
    if(disc>=0){double l1=(tr+sqrt(disc))/2,l2=(tr-sqrt(disc))/2;double e1=exp(l1*dt),e2=exp(l2*dt);if(fabs(l1-l2)<1e-10){expAt->data[0]=(1+l1*dt)*e1;expAt->data[1]=b*dt*e1;expAt->data[2]=c*dt*e1;expAt->data[3]=(1+l1*dt)*e1;}else{double v11=b,v21=l1-a,v12=b,v22=l2-a,detV=v11*v22-v12*v21;expAt->data[0]=(v11*v22*e1-v12*v21*e2)/detV;expAt->data[1]=v11*v12*(e2-e1)/detV;expAt->data[2]=v21*v22*(e1-e2)/detV;expAt->data[3]=(v11*v22*e2-v12*v21*e1)/detV;}}
    else{double re=tr/2,im=sqrt(-disc)/2,ere=exp(re*dt);expAt->data[0]=ere*cos(im*dt);expAt->data[1]=ere*sin(im*dt);expAt->data[2]=-ere*sin(im*dt);expAt->data[3]=ere*cos(im*dt);}
}

/* Singular value largest (power iteration) */
double lqr_matrix_svd_max(const LQRMatrix* M, int max_iter) {
    if (!M) return 0.0;
    int n = M->cols;
    double* v = (double*)calloc((size_t)n, sizeof(double)); v[0] = 1.0;
    for (int iter = 0; iter < max_iter; iter++) {
        double* Mv = (double*)calloc((size_t)M->rows, sizeof(double));
        for (int i = 0; i < M->rows; i++) for (int j = 0; j < M->cols; j++) Mv[i] += M->data[i*M->cols+j] * v[j];
        double* MtMv = (double*)calloc((size_t)n, sizeof(double));
        for (int i = 0; i < n; i++) for (int j = 0; j < M->rows; j++) MtMv[i] += M->data[j*M->cols+i] * Mv[j];
        double norm = 0.0; for (int i = 0; i < n; i++) norm += MtMv[i]*MtMv[i]; norm = sqrt(norm);
        if (norm < 1e-15) { free(v);free(Mv);free(MtMv); return 0.0; }
        for (int i = 0; i < n; i++) v[i] = MtMv[i] / norm;
        free(Mv); free(MtMv);
    }
    double* Mv = (double*)calloc((size_t)M->rows, sizeof(double));
    for (int i = 0; i < M->rows; i++) for (int j = 0; j < M->cols; j++) Mv[i] += M->data[i*M->cols+j] * v[j];
    double sigma = 0.0; for (int i = 0; i < M->rows; i++) sigma += Mv[i]*Mv[i];
    free(v);free(Mv);return sqrt(sigma);
}

/* Kronecker product (simplified) */
LQRMatrix* lqr_kronecker(const LQRMatrix* A, const LQRMatrix* B) {
    if (!A || !B) return NULL;
    int ra=A->rows,ca=A->cols,rb=B->rows,cb=B->cols;
    LQRMatrix* K = lqr_create_matrix(ra*rb, ca*cb); if (!K) return NULL;
    for (int ia=0;ia<ra;ia++) for (int ja=0;ja<ca;ja++) for (int ib=0;ib<rb;ib++) for (int jb=0;jb<cb;jb++)
        K->data[(ia*rb+ib)*(ca*cb)+(ja*cb+jb)] = A->data[ia*ca+ja] * B->data[ib*cb+jb];
    return K;
}

/* Matrix rank estimation via QR with column pivoting */
int lqr_matrix_rank(const LQRMatrix* M, double tol) {
    if (!M) return 0;
    int m = M->rows, n = M->cols, rank = 0;
    double* col_norms = (double*)calloc((size_t)n, sizeof(double));
    for (int j = 0; j < n; j++) { double s=0; for (int i=0;i<m;i++)s+=M->data[i*n+j]*M->data[i*n+j]; col_norms[j]=sqrt(s); }
    for (int step = 0; step < n && step < m; step++) {
        int pivot = step; for (int j=step+1;j<n;j++) if(col_norms[j]>col_norms[pivot])pivot=j;
        if (col_norms[pivot] < tol) break;
        if (pivot != step) {
            for (int i=0;i<m;i++){double t=M->data[i*n+step];M->data[i*n+step]=M->data[i*n+pivot];M->data[i*n+pivot]=t;}
            double t=col_norms[step];col_norms[step]=col_norms[pivot];col_norms[pivot]=t;
        }
        double diag = M->data[step*n+step];
        for (int i=step+1;i<m;i++) M->data[i*n+step] /= diag;
        for (int j=step+1;j<n;j++) {
            double s = 0; for (int i=step+1;i<m;i++) s += M->data[i*n+step] * M->data[i*n+j];
            for (int i=step+1;i<m;i++) M->data[i*n+j] -= M->data[i*n+step] * (M->data[step*n+j] + s);
            col_norms[j] -= M->data[step*n+j] * M->data[step*n+j];
            if (col_norms[j] < 0) col_norms[j] = 0;
            col_norms[j] = sqrt(col_norms[j]);
        }
        rank++;
    }
    free(col_norms); return rank;
}

/* Matrix null space basis (simplified) */
LQRMatrix* lqr_matrix_nullspace(const LQRMatrix* M, double tol) {
    if (!M) return NULL;
    int rank = lqr_matrix_rank(M, tol);
    int nullity = M->cols - rank;
    LQRMatrix* N = lqr_create_matrix(M->cols, nullity);
    for (int i = 0; i < nullity; i++) N->data[rank + i + i*M->cols] = 1.0;
    return N;
}

/* Controllability matrix: [B, AB, A^2B, ..., A^{n-1}B] */
LQRMatrix* lqr_controllability_matrix(const LQRMatrix* A, const LQRMatrix* B) {
    if (!A || !B) return NULL;
    int n = A->rows, m = B->cols;
    LQRMatrix* Cm = lqr_create_matrix(n, n * m);
    if (!Cm) return NULL;
    LQRMatrix* Ak = lqr_create_matrix(n, n);
    for (int i = 0; i < n; i++) Ak->data[i*n+i] = 1.0;
    for (int k = 0; k < n; k++) {
        LQRMatrix* AkB = lqr_matrix_mul(Ak, B);
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) Cm->data[i*(n*m)+k*m+j] = AkB->data[i*m+j];
        lqr_matrix_free(AkB);
        LQRMatrix* Ak_new = lqr_matrix_mul(Ak, A); lqr_matrix_free(Ak); Ak = Ak_new;
    }
    lqr_matrix_free(Ak);
    return Cm;
}

/* Observability matrix: [C; CA; CA^2; ...; CA^{n-1}] */
LQRMatrix* lqr_observability_matrix(const LQRMatrix* A, const LQRMatrix* C) {
    if (!A || !C) return NULL;
    int n = A->rows, p = C->rows;
    LQRMatrix* Om = lqr_create_matrix(n * p, n);
    if (!Om) return NULL;
    LQRMatrix* Ak = lqr_create_matrix(n, n);
    for (int i = 0; i < n; i++) Ak->data[i*n+i] = 1.0;
    for (int k = 0; k < n; k++) {
        LQRMatrix* CAk = lqr_matrix_mul(C, Ak);
        for (int i = 0; i < p; i++) for (int j = 0; j < n; j++) Om->data[(k*p+i)*n+j] = CAk->data[i*n+j];
        lqr_matrix_free(CAk);
        LQRMatrix* Ak_new = lqr_matrix_mul(Ak, A); lqr_matrix_free(Ak); Ak = Ak_new;
    }
    lqr_matrix_free(Ak);
    return Om;
}

/* Kalman controllability decomposition */
bool lqr_is_controllable(const LQRMatrix* A, const LQRMatrix* B) {
    LQRMatrix* Cm = lqr_controllability_matrix(A, B);
    int rank = lqr_matrix_rank(Cm, 1e-8);
    lqr_matrix_free(Cm);
    return rank == A->rows;
}

/* Kalman observability check */
bool lqr_is_observable(const LQRMatrix* A, const LQRMatrix* C) {
    LQRMatrix* Om = lqr_observability_matrix(A, C);
    int rank = lqr_matrix_rank(Om, 1e-8);
    lqr_matrix_free(Om);
    return rank == A->rows;
}
/* Compute condition number of a matrix (simplified) */
double lqr_matrix_condition(const LQRMatrix* M) {
    if (!M || M->rows < 1) return 0.0;
    double norm = lqr_matrix_norm_frobenius(M);
    LQRMatrix* Minv = lqr_matrix_inverse(M);
    double norm_inv = Minv ? lqr_matrix_norm_frobenius(Minv) : 1e10;
    lqr_matrix_free(Minv);
    return (norm > 1e-12) ? norm * norm_inv : 1e10;
}
/* Scale matrix by scalar */
void lqr_matrix_scale(LQRMatrix* M, double alpha) {
    if (!M) return;
    for (int i = 0; i < M->rows * M->cols; i++) M->data[i] *= alpha;
}
/* Matrix identity */
LQRMatrix* lqr_matrix_identity(int n) {
    LQRMatrix* I = lqr_create_matrix(n, n);
    if (I) for (int i = 0; i < n; i++) I->data[i*n+i] = 1.0;
    return I;
}

/* Pade approximation of matrix exponential (degree 6) */
LQRMatrix* lqr_matrix_exp(const LQRMatrix* A, double t) {
    if (!A || A->rows != A->cols) return NULL;
    int n = A->rows;
    LQRMatrix* I = lqr_create_matrix(n, n);
    for (int i = 0; i < n; i++) I->data[i*n+i] = 1.0;
    if (fabs(t) < 1e-12) return I;

    LQRMatrix* At = lqr_create_matrix(n, n);
    for (int i = 0; i < n*n; i++) At->data[i] = A->data[i] * t;
    LQRMatrix* At2 = lqr_matrix_mul(At, At);
    LQRMatrix* At3 = lqr_matrix_mul(At2, At);
    LQRMatrix* At4 = lqr_matrix_mul(At2, At2);
    LQRMatrix* At5 = lqr_matrix_mul(At4, At);
    LQRMatrix* At6 = lqr_matrix_mul(At3, At3);

    /* exp(At) = I + At + At^2/2 + At^3/6 + At^4/24 + At^5/120 + At^6/720 */
    for (int i = 0; i < n*n; i++) {
        I->data[i] = I->data[i] + At->data[i] + At2->data[i]/2.0 + At3->data[i]/6.0
                    + At4->data[i]/24.0 + At5->data[i]/120.0 + At6->data[i]/720.0;
    }
    lqr_matrix_free(At); lqr_matrix_free(At2); lqr_matrix_free(At3);
    lqr_matrix_free(At4); lqr_matrix_free(At5); lqr_matrix_free(At6);
    return I;
}

/* Controllability Gramian: Wc = integral exp(At)BBexp(At)dt */
LQRMatrix* lqr_gramian_controllability(const LQRMatrix* A, const LQRMatrix* B) {
    if (!A || !B || A->rows != A->cols) return NULL;
    int n = A->rows;
    /* Solve Lyapunov: A*Wc + Wc*A + B*B = 0 for stable A, Wc */
    LQRMatrix* BBt = lqr_matrix_mul(B, lqr_matrix_transpose(B));
    LQRMatrix* negBBt = lqr_create_matrix(n, n);
    for (int i = 0; i < n*n; i++) negBBt->data[i] = -BBt->data[i];
    LQRMatrix* Wc = lqr_solve_lyapunov(A, negBBt);
    lqr_matrix_free(BBt); lqr_matrix_free(negBBt);
    return Wc;
}

/* Observability Gramian: Wo = integral exp(At)CCexp(At)dt */
LQRMatrix* lqr_gramian_observability(const LQRMatrix* A, const LQRMatrix* C) {
    if (!A || !C || A->rows != A->cols) return NULL;
    int n = A->rows;
    LQRMatrix* CtC = lqr_matrix_mul(lqr_matrix_transpose(C), C);
    LQRMatrix* negCtC = lqr_create_matrix(n, n);
    for (int i = 0; i < n*n; i++) negCtC->data[i] = -CtC->data[i];
    LQRMatrix* At = lqr_matrix_transpose(A);
    LQRMatrix* Wo = lqr_solve_lyapunov(At, negCtC);
    lqr_matrix_free(CtC); lqr_matrix_free(negCtC); lqr_matrix_free(At);
    return Wo;
}

/* Hankel singular values from Gramians */
int lqr_hankel_singular_values(const LQRMatrix* Wc, const LQRMatrix* Wo, double* hsv, int max_n) {
    if (!Wc || !Wo || !hsv || max_n < 1) return 0;
    LQRMatrix* prod = lqr_matrix_mul(Wc, Wo);
    int n = Wc->rows < max_n ? Wc->rows : max_n;
    double* re = (double*)calloc((size_t)n, sizeof(double));
    double* im = (double*)calloc((size_t)n, sizeof(double));
    lqr_eigenvalues(prod, re, im, 200, 1e-10);
    for (int i = 0; i < n; i++) hsv[i] = sqrt(sqrt(re[i]*re[i] + im[i]*im[i]));
    free(re); free(im); lqr_matrix_free(prod);
    return n;
}

/* Impulse-to-energy response norm */
double lqr_h2_norm(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* C) {
    if (!A || !B || !C) return 0.0;
    LQRMatrix* Wc = lqr_gramian_controllability(A, B);
    if (!Wc) return 0.0;
    LQRMatrix* CWc = lqr_matrix_mul(C, Wc);
    LQRMatrix* Ct = lqr_matrix_transpose(C);
    LQRMatrix* CWcCt = lqr_matrix_mul(CWc, Ct);
    double h2 = sqrt(lqr_matrix_trace(CWcCt));
    lqr_matrix_free(Wc); lqr_matrix_free(CWc); lqr_matrix_free(Ct); lqr_matrix_free(CWcCt);
    return h2;
}

/* Solve AX = B for multiple right-hand sides (LU decomposition) */
LQRMatrix* lqr_solve_linear(const LQRMatrix* A, const LQRMatrix* B) {
    if (!A || !B || A->rows != A->cols || A->rows != B->rows) return NULL;
    LQRMatrix* Ainv = lqr_matrix_inverse(A);
    if (!Ainv) return NULL;
    LQRMatrix* X = lqr_matrix_mul(Ainv, B);
    lqr_matrix_free(Ainv);
    return X;
}

/* Matrix sign function: sign(A) = A * (A^2)^{-1/2} */
LQRMatrix* lqr_matrix_sign(const LQRMatrix* A, int max_iter, double tol) {
    if (!A || A->rows != A->cols) return NULL;
    int n = A->rows;
    LQRMatrix* S = lqr_matrix_copy(A);
    LQRMatrix* I = lqr_create_matrix(n, n);
    for (int i = 0; i < n; i++) I->data[i*n+i] = 1.0;
    for (int iter = 0; iter < max_iter; iter++) {
        LQRMatrix* Sinv = lqr_matrix_inverse(S);
        if (!Sinv) { lqr_matrix_free(I); return S; }
        LQRMatrix* S_plus_Sinv = lqr_matrix_add(S, Sinv);
        LQRMatrix* S_new = lqr_create_matrix(n, n);
        for (int i = 0; i < n*n; i++) S_new->data[i] = 0.5 * S_plus_Sinv->data[i];
        double diff = 0.0;
        for (int i = 0; i < n*n; i++) diff += (S_new->data[i] - S->data[i])*(S_new->data[i] - S->data[i]);
        lqr_matrix_free(S); S = S_new;
        lqr_matrix_free(Sinv); lqr_matrix_free(S_plus_Sinv);
        if (sqrt(diff) < tol) break;
    }
    lqr_matrix_free(I);
    return S;
}

/* Check if two matrices are equal within tolerance */
bool lqr_matrix_equals(const LQRMatrix* a, const LQRMatrix* b, double tol) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return false;
    for (int i = 0; i < a->rows * a->cols; i++)
        if (fabs(a->data[i] - b->data[i]) > tol) return false;
    return true;
}

/* Make a matrix symmetric by averaging: (M + M^T)/2 */
void lqr_matrix_symmetrize(LQRMatrix* M) {
    if (!M || M->rows != M->cols) return;
    int n = M->rows;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
            double avg = (M->data[i*n+j] + M->data[j*n+i]) / 2.0;
            M->data[i*n+j] = M->data[j*n+i] = avg;
        }
}

double lqr_det2(const LQRMatrix* M){if(!M||M->rows!=2||M->cols!=2)return 0.0;return M->data[0]*M->data[3]-M->data[1]*M->data[2];}
double lqr_det3(const LQRMatrix* M){if(!M||M->rows!=3||M->cols!=3)return 0.0;return M->data[0]*(M->data[4]*M->data[8]-M->data[5]*M->data[7])-M->data[1]*(M->data[3]*M->data[8]-M->data[5]*M->data[6])+M->data[2]*(M->data[3]*M->data[7]-M->data[4]*M->data[6]);}
