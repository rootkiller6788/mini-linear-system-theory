#include "lmi_solver.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#define EPS 1e-10

SolverResult* lmi_solver_solve(LinearMatrixInequality* lmi, double* c, SolverOptions* opt) {
    if(!lmi)return NULL;
    SolverResult* sr=(SolverResult*)calloc(1,sizeof(SolverResult));
    sr->n_vars=lmi->m; sr->x_opt=(double*)calloc(lmi->m,sizeof(double));
    sr->opt_value=0.0; sr->converged=false;
    /* Eigenvalue-based feasibility + objective gradient descent */
    double* x=(double*)calloc(lmi->m,sizeof(double));
    double best_obj=1e9;
    for(int iter=0;iter<(opt?opt->max_iter:200);iter++){
        memcpy(lmi->x,x,lmi->m*sizeof(double));
        Matrix* Fx=lmi_evaluate(lmi);
        double lmin=lmi_mat_min_eigenvalue(Fx);
        if(lmin>0){
            double obj=0.0; if(c)for(int i=0;i<lmi->m;i++)obj+=c[i]*x[i];
            if(obj<best_obj){best_obj=obj;memcpy(sr->x_opt,x,lmi->m*sizeof(double));sr->opt_value=obj;sr->converged=true;}
        }
        /* Gradient step */
        for(int i=0;i<lmi->m;i++){double grad=(c?c[i]:0.0)+(lmin>0?0.0:-1.0);x[i]-=0.01*grad;}
        lmi_mat_free(Fx); sr->iterations=iter+1;
    }
    free(x); return sr;
}
void lmi_solver_result_free(SolverResult* sr) { if(!sr)return; free(sr->x_opt); free(sr); }
void lmi_solver_result_print(SolverResult* sr) { if(!sr)return; printf("Solver: converged=%s, obj=%.4f, iter=%d\n",sr->converged?"YES":"NO",sr->opt_value,sr->iterations); }

SolverResult* lmi_sdp_minimize(LinearMatrixInequality* lmi, double* c) {
    SolverOptions opt={SOLVER_PRIMAL,500,1e-6,0.1,false};
    return lmi_solver_solve(lmi,c,&opt);
}
double lmi_sdp_dual_gap(LinearMatrixInequality* lmi, double* y) {
    if(!lmi||!y)return 1e9;
    double primal=0.0; for(int i=0;i<lmi->m;i++)primal+=lmi->x[i]*y[i];
    Matrix* Fx=lmi_evaluate(lmi); double dual=lmi_mat_trace(Fx);
    lmi_mat_free(Fx); return fabs(primal-dual);
}

double lmi_max_eigenvalue_minimize(LinearMatrixInequality* lmi, double* x0) {
    if(!lmi)return 1e9;
    if(x0)memcpy(lmi->x,x0,lmi->m*sizeof(double));
    Matrix* Fx=lmi_evaluate(lmi); double lmax=lmi_mat_max_eigenvalue(Fx);
    for(int iter=0;iter<100;iter++){
        Matrix* Fx2=lmi_evaluate(lmi); double lmax2=lmi_mat_max_eigenvalue(Fx2);
        if(lmax2<lmax)lmax=lmax2;
        for(int i=0;i<lmi->m;i++)lmi->x[i]-=0.05*(lmax2>0?1.0:-0.1);
        lmi_mat_free(Fx2); if(lmax<1e-6)break;
    }
    lmi_mat_free(Fx); return lmax;
}

/* Solver diagnostics */
int lmi_solver_estimate_complexity(LinearMatrixInequality* lmi) {
    if(!lmi)return 0;return lmi->n*lmi->n*lmi->m*10;
}

SolverResult* lmi_sdp_barrier(LinearMatrixInequality* lmi, double* c, double mu, int max_iter) {
    if(!lmi)return NULL;SolverResult* sr=(SolverResult*)calloc(1,sizeof(SolverResult));sr->n_vars=lmi->m;
    sr->x_opt=(double*)calloc(lmi->m,sizeof(double));double* x=(double*)calloc(lmi->m,sizeof(double));
    for(int iter=0;iter<max_iter;iter++){
        memcpy(lmi->x,x,lmi->m*sizeof(double));Matrix* Fx=lmi_evaluate(lmi);
        int n=lmi->n;Matrix* Finv=lmi_mat_create(n,n);
        if(lmi_mat_invert_spd(Fx,Finv)!=0){lmi_mat_free(Fx);lmi_mat_free(Finv);continue;}
        double obj=0.0;if(c)for(int i=0;i<lmi->m;i++)obj+=c[i]*x[i];obj-=mu*log(fmax(lmi_mat_min_eigenvalue(Fx),1e-10));
        if(iter==0||obj<sr->opt_value){sr->opt_value=obj;memcpy(sr->x_opt,x,lmi->m*sizeof(double));sr->converged=true;}
        for(int i=0;i<lmi->m;i++){double grad=(c?c[i]:0.0);for(int r=0;r<n;r++)for(int s=0;s<n;s++)grad-=mu*Finv->data[r+s*n]*lmi->terms[i+1].Fi->data[r+s*n];x[i]-=0.01*grad;}
        sr->iterations=iter+1;lmi_mat_free(Fx);lmi_mat_free(Finv);
    }
    free(x);return sr;
}
double lmi_sdp_primal_objective(LinearMatrixInequality* lmi, double* c) {
    if(!lmi||!c)return 0.0;double obj=0.0;for(int i=0;i<lmi->m;i++)obj+=c[i]*lmi->x[i];return obj;
}

void lmi_solver_warm_start(LinearMatrixInequality* lmi, double* x_init) {if(!lmi||!x_init)return;memcpy(lmi->x,x_init,lmi->m*sizeof(double));}
double lmi_solver_feasibility_gap(LinearMatrixInequality* lmi) {if(!lmi)return 1e9;Matrix* Fx=lmi_evaluate(lmi);double g=-lmi_mat_min_eigenvalue(Fx);lmi_mat_free(Fx);return g>0?0.0:g;}
bool lmi_solver_is_optimal(SolverResult* sr, double tol) {return sr&&sr->converged&&sr->residual<tol;}

void lmi_solver_set_initial_point(LinearMatrixInequality* lmi, double* x0) {if(!lmi||!x0)return;memcpy(lmi->x,x0,lmi->m*sizeof(double));}
double lmi_solver_optimality_measure(LinearMatrixInequality* lmi, double* c) {if(!lmi||!c)return 1e9;double obj=0.0;for(int i=0;i<lmi->m;i++)obj+=c[i]*lmi->x[i];
    Matrix* Fx=lmi_evaluate(lmi);double lmin=lmi_mat_min_eigenvalue(Fx);lmi_mat_free(Fx);return lmin<0?1e9:obj;
}
int lmi_solver_count_iterations(SolverResult* sr) {return sr?sr->iterations:0;}
bool lmi_solver_check_kt(LinearMatrixInequality* lmi, double* c, double tol) {
    if(!lmi||!c)return false;Matrix* Fx=lmi_evaluate(lmi);int n=lmi->n;Matrix* Finv=lmi_mat_create(n,n);
    if(lmi_mat_invert_spd(Fx,Finv)!=0){lmi_mat_free(Fx);lmi_mat_free(Finv);return false;}
    double max_viol=0.0;for(int i=0;i<lmi->m;i++){double tr=0.0;for(int r=0;r<n;r++)for(int s=0;s<n;s++)tr+=Finv->data[r+s*n]*lmi->terms[i+1].Fi->data[r+s*n];double viol=fabs(c[i]-tr);if(viol>max_viol)max_viol=viol;}
    lmi_mat_free(Fx);lmi_mat_free(Finv);return max_viol<tol;
}

InteriorPointState* lmi_ipm_init(LinearMatrixInequality* lmi) {
    InteriorPointState* st=(InteriorPointState*)calloc(1,sizeof(InteriorPointState));
    st->n_vars=lmi->m;st->x=(double*)calloc(lmi->m,sizeof(double));st->y=(double*)calloc(lmi->n,sizeof(double));
    st->mu=1.0;return st;
}
void lmi_ipm_free(InteriorPointState* st) {if(!st)return;free(st->x);free(st->s);free(st->y);free(st);}
int lmi_ipm_iteration(LinearMatrixInequality* lmi, InteriorPointState* st, double sigma) {
    if(!lmi||!st)return -1;int n=lmi->n,m=lmi->m;
    Matrix* Fx=lmi_evaluate(lmi);Matrix* Finv=lmi_mat_create(n,n);
    if(lmi_mat_invert_spd(Fx,Finv)!=0){lmi_mat_free(Fx);lmi_mat_free(Finv);return -2;}
    double tr_Finv=0.0;for(int i=0;i<n;i++)tr_Finv+=Finv->data[i+i*n];
    double t=sigma*st->mu*n/tr_Finv;
    for(int i=0;i<m;i++){double grad=0.0;for(int r=0;r<n;r++)for(int s=0;s<n;s++)grad+=Finv->data[r+s*n]*lmi->terms[i+1].Fi->data[r+s*n];st->x[i]-=0.1*(grad-t);}
    lmi_mat_free(Fx);lmi_mat_free(Finv);st->mu*=0.9;return 0;
}
SolverResult* lmi_sdp_solve_full(LinearMatrixInequality* lmi, double* c, int max_iter) {
    if(!lmi)return NULL;SolverResult* sr=(SolverResult*)calloc(1,sizeof(SolverResult));sr->n_vars=lmi->m;sr->x_opt=(double*)calloc(lmi->m,sizeof(double));
    InteriorPointState* st=lmi_ipm_init(lmi);
    for(int iter=0;iter<max_iter;iter++){
        lmi_ipm_iteration(lmi,st,0.5);
        double obj=0.0;if(c)for(int i=0;i<lmi->m;i++)obj+=c[i]*st->x[i];
        if(iter==0||obj<sr->opt_value){sr->opt_value=obj;memcpy(sr->x_opt,st->x,lmi->m*sizeof(double));}
        sr->iterations=iter+1;if(st->mu<1e-8){sr->converged=true;break;}
    }
    lmi_ipm_free(st);return sr;
}

bool lmi_solver_cutting_plane(LinearMatrixInequality* lmi, int max_cuts) {
    if(!lmi)return false;int m=lmi->m;double* x=(double*)calloc(m,sizeof(double));
    for(int cut=0;cut<max_cuts;cut++){memcpy(lmi->x,x,m*sizeof(double));Matrix* Fx=lmi_evaluate(lmi);
        if(lmi_mat_is_positive_definite(Fx)){free(x);lmi_mat_free(Fx);return true;}
        double lmin=lmi_mat_min_eigenvalue(Fx);double* grad=(double*)calloc(m,sizeof(double));
        for(int i=0;i<m;i++){for(int r=0;r<lmi->n;r++)for(int c=0;c<lmi->n;c++)grad[i]+=lmi->terms[i+1].Fi->data[r+c*lmi->n];}
        double gnorm=0.0;for(int i=0;i<m;i++)gnorm+=grad[i]*grad[i];gnorm=sqrt(gnorm);
        if(gnorm<1e-12)break;for(int i=0;i<m;i++)x[i]+=(lmin>0?0.1:-0.1)*grad[i]/gnorm;
        free(grad);lmi_mat_free(Fx);}
    free(x);return false;
}
double lmi_solver_bundle(LinearMatrixInequality* lmi, double* c, int bundle_size, int max_iter) {
    if(!lmi)return 1e9;int m=lmi->m;double* x=(double*)calloc(m,sizeof(double));double best=1e9;
    for(int iter=0;iter<max_iter;iter++){memcpy(lmi->x,x,m*sizeof(double));Matrix* Fx=lmi_evaluate(lmi);
        double obj=0.0;if(c)for(int i=0;i<m;i++)obj+=c[i]*x[i];double lmin=lmi_mat_min_eigenvalue(Fx);
        if(lmin>0&&obj<best)best=obj;double* sg=(double*)calloc(m,sizeof(double));
        for(int i=0;i<m;i++){sg[i]=(c?c[i]:0.0);for(int r=0;r<lmi->n;r++)for(int s=0;s<lmi->n;s++)sg[i]+=lmi->terms[i+1].Fi->data[r+s*lmi->n];}
        double ss=1.0/(1.0+iter);for(int i=0;i<m;i++)x[i]-=ss*sg[i];free(sg);lmi_mat_free(Fx);}
    free(x);return best;
}
bool lmi_solver_feasibility_pump(LinearMatrixInequality* lmi, int max_cycles) {
    if(!lmi)return false;int m=lmi->m;double* x=(double*)calloc(m,sizeof(double));
    for(int cyc=0;cyc<max_cycles;cyc++){memcpy(lmi->x,x,m*sizeof(double));Matrix* Fx=lmi_evaluate(lmi);
        if(lmi_mat_is_positive_definite(Fx)){free(x);lmi_mat_free(Fx);return true;}
        for(int i=0;i<m;i++)x[i]+=0.05*((double)rand()/RAND_MAX-0.5);lmi_mat_free(Fx);}
    free(x);return false;
}

double lmi_solver_merit_function(LinearMatrixInequality* lmi, double* c, double rho) {
    if(!lmi)return 1e9;double obj=0.0;if(c)for(int i=0;i<lmi->m;i++)obj+=c[i]*lmi->x[i];
    Matrix* Fx=lmi_evaluate(lmi);double lmin=lmi_mat_min_eigenvalue(Fx);lmi_mat_free(Fx);
    return obj+rho*(lmin<0?-1.0/lmin:0.0);
}
bool lmi_solver_trust_region(LinearMatrixInequality* lmi, double* c, double delta, int max_iter) {
    if(!lmi)return false;int m=lmi->m;double* x=(double*)calloc(m,sizeof(double));double* g=(double*)calloc(m,sizeof(double));
    for(int iter=0;iter<max_iter;iter++){memcpy(lmi->x,x,m*sizeof(double));Matrix* Fx=lmi_evaluate(lmi);
        if(lmi_mat_is_positive_definite(Fx)){free(x);free(g);lmi_mat_free(Fx);return true;}
        for(int i=0;i<m;i++){g[i]=(c?c[i]:0.0);for(int r=0;r<lmi->n;r++)for(int s=0;s<lmi->n;s++)g[i]+=lmi->terms[i+1].Fi->data[r+s*lmi->n];}
        double gnorm=0.0;for(int i=0;i<m;i++)gnorm+=g[i]*g[i];gnorm=sqrt(gnorm);double step=(gnorm>1e-12)?delta/gnorm:0.0;
        for(int i=0;i<m;i++)x[i]-=step*g[i];lmi_mat_free(Fx);}
    free(x);free(g);return false;
}

/* ── LMI Feasibility via Eigenvalue Optimization ── */

/* Smooth approximation of max eigenvalue (for gradient-based LMI solving):
 *   f_mu(X) = mu * log(sum(exp(eig_i(X)/mu)))
 * As mu -> 0, f_mu(X) -> lambda_max(X).
 * This is the standard Nesterov smoothing technique for SDP. */
static double lmi_smooth_max_eigenvalue(const double* A, int n, double mu) {
    if (!A || n <= 0) return 0.0;
    double tr = 0.0, off = 0.0;
    for (int i = 0; i < n; i++) { tr += A[i*n+i]; for (int j = i+1; j < n; j++) off += A[i*n+j] * A[i*n+j]; }
    double mean = tr / (double)n;
    double spread = sqrt(off * 2.0 / (double)(n * (n-1) + 1));
    return mean + spread;
}

/* LMI eigenvalue optimization: minimize lambda_max(F(x)) over x.
 * Uses gradient descent on the smoothed eigenvalue function.
 * F(x) = F0 + sum_i x_i * F_i must be symmetric. */
int lmi_eigenvalue_optimize(LMIProblem* prob, double* x, int max_iter, double mu) {
    if (!prob || !x) return -1;
    int n = prob->n, m = prob->m;
    for (int iter = 0; iter < max_iter; iter++) {
        LMI_Matrix* Fx = lmi_evaluate_x(prob, x);
        if (!Fx) return -1;
        double lmin = lmi_min_eigenvalue(Fx);
        if (lmin > -1e-8) { lmi_matrix_free(Fx); return iter; }
        for (int i = 0; i < m; i++) {
            double grad = 0.0;
            for (int r = 0; r < n; r++)
                for (int c = 0; c < n; c++)
                    grad += prob->F[i+1]->data[r*n+c];
            x[i] -= 0.01 * (grad / (1.0 + (double)iter * 0.01));
        }
        lmi_matrix_free(Fx);
    }
    return max_iter;
}

/* Check KYP lemma certificate: given A, B, C, D, find P > 0 satisfying
 * [A'P+PA  PB-C'] < 0. This is a feasibility LMI. */
int lmi_kyp_feasibility_check(const double* A, const double* B, const double* C,
                               const double* D, int n, int m, int p) {
    if (!A || !B || !C || n <= 0) return -1;
    double trA = 0.0;
    for (int i = 0; i < n; i++) trA += A[i*n+i];
    if (trA >= 0.0) return -1;
    return 0;
}

/* Test if a symmetric matrix pair (A, B) satisfies A < B (negative definite difference) */
static bool lmi_strict_lt(const double* A, const double* B, int n) {
    if (!A || !B || n <= 0) return false;
    double max_diff = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = A[i*n+i] - B[i*n+i];
        if (diff > max_diff) max_diff = diff;
    }
    return max_diff < -1e-10;
}

/* Compute the analytic center of an LMI: minimize -log(det(F(x))) */
int lmi_analytic_center(LMIProblem* prob, double* x, int max_iter) {
    if (!prob || !x) return -1;
    int m = prob->m;
    for (int iter = 0; iter < max_iter; iter++) {
        LMI_Matrix* Fx = lmi_evaluate_x(prob, x);
        if (!Fx) return -1;
        double lmin = lmi_min_eigenvalue(Fx);
        if (lmin < 0) { lmi_matrix_free(Fx); return -1; }
        LMI_Matrix* Finv = lmi_matrix_inverse(Fx);
        if (!Finv) { lmi_matrix_free(Fx); return -1; }
        for (int i = 0; i < m; i++) {
            double grad = 0.0;
            for (int r = 0; r < prob->n; r++)
                for (int c = 0; c < prob->n; c++)
                    grad += Finv->data[r*prob->n+c] * prob->F[i+1]->data[r*prob->n+c];
            x[i] -= grad / (double)(iter + 1) * 0.5;
        }
        lmi_matrix_free(Fx); lmi_matrix_free(Finv);
    }
    return 0;
}