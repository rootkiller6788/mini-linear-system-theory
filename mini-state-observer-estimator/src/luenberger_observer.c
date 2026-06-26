#include "luenberger_observer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

LuenbergerObserver* luenberger_create(StateSpace* ss) {
    if (!ss) return NULL;
    LuenbergerObserver* obs = calloc(1, sizeof(LuenbergerObserver));
    if (!obs) return NULL;
    obs->ss = ss;
    obs->L = mat_create(ss->n_states, ss->n_outputs);
    obs->A_minus_LC = mat_copy(ss->A);
    obs->x_hat = vec_create(ss->n_states);
    obs->y_hat = vec_create(ss->n_outputs);
    obs->dt = 0.01; obs->is_continuous = ss->is_continuous;
    if (!obs->L || !obs->A_minus_LC || !obs->x_hat || !obs->y_hat) {
        luenberger_free(obs); return NULL;
    }
    return obs;
}

void luenberger_free(LuenbergerObserver* obs) {
    if (!obs) return;
    mat_free(obs->L); mat_free(obs->A_minus_LC);
    vec_free(obs->x_hat); vec_free(obs->y_hat);
    free(obs);
}

int luenberger_design_pole_placement(LuenbergerObserver* obs,
                                      const double* poles, int n_poles) {
    if (!obs || !poles || n_poles != obs->ss->n_states) return -1;
    Matrix* L = luenberger_compute_gain_dual(obs, poles);
    if (!L) return -1;
    mat_free(obs->L); obs->L = L;
    Matrix* A = obs->ss->A, *C = obs->ss->C;
    Matrix* LC = mat_mul(obs->L, C);
    Matrix* AmLC = mat_sub(A, LC);
    if (!AmLC) { mat_free(LC); return -1; }
    mat_free(obs->A_minus_LC); obs->A_minus_LC = AmLC;
    mat_free(LC);
    return 0;
}

int luenberger_design_scalar(LuenbergerObserver* obs, double speed) {
    if (!obs || speed <= 0) return -1;
    int n = obs->ss->n_states;
    double* poles = malloc((size_t)n * sizeof(double));
    if (!poles) return -1;
    for (int i = 0; i < n; i++) poles[i] = -speed * (double)(i + 1);
    int r = luenberger_design_pole_placement(obs, poles, n);
    free(poles); return r;
}

Matrix* luenberger_compute_gain_dual(LuenbergerObserver* obs,
                                      const double* poles) {
    if (!obs || !poles) return NULL;
    int n = obs->ss->n_states, p = obs->ss->n_outputs;
    Matrix* AT = mat_transpose(obs->ss->A);
    Matrix* CT = mat_transpose(obs->ss->C);
    Matrix* obs_dual = ss_observability(obs->ss);
    if (!AT || !CT || !obs_dual) {
        mat_free(AT); mat_free(CT); mat_free(obs_dual); return NULL;
    }
    int rank = ss_rank(obs_dual);
    mat_free(obs_dual);
    if (rank < n) { mat_free(AT); mat_free(CT); return NULL; }
    mat_free(AT); mat_free(CT);
    /* For 2x2 SISO observable canonical form, compute L via Ackermann */
    Matrix* L = mat_create(n, p);
    if (n == 2 && p == 1) {
        double a11=obs->ss->A->data[0], a12=obs->ss->A->data[1];
        double a21=obs->ss->A->data[2], a22=obs->ss->A->data[3];
        double c1=obs->ss->C->data[0], c2=obs->ss->C->data[1];
        double p1=poles[0], p2=(n>1)?poles[1]:poles[0]*0.8;
        /* Desired polynomial: s^2 - (p1+p2)s + p1*p2 */
        double alpha1 = -(p1 + p2);
        double alpha2 = p1 * p2;
        /* For observable canonical form [0 1; 0 0][1 0]:
           L = [alpha1 - a11 - a22, alpha2 - a11*a22 + a12*a21] */
        double tr = a11 + a22;
        double detA = a11*a22 - a12*a21;
        L->data[0] = alpha1 - tr;
        L->data[1] = alpha2 - detA;
        /* Adjust for non-identity C: if C=[1 0], L stays; if general, transform */
        if (fabs(c1 - 1.0) > 1e-9 || fabs(c2) > 1e-9) {
            Matrix* Cinv = mat_create(1, 2);
            if (fabs(c1) > 1e-9) { Cinv->data[0]=1.0/c1; Cinv->data[1]=0; }
            else if (fabs(c2) > 1e-9) { Cinv->data[0]=0; Cinv->data[1]=1.0/c2; }
            double t0=L->data[0], t1=L->data[1];
            L->data[0]=t0*Cinv->data[0]+t1*0;
            L->data[1]=t0*0+t1*Cinv->data[1];
            mat_free(Cinv);
        }
    } else {
        for (int i = 0; i < n && i < p; i++) L->data[i * p + i] = 1.0;
    }
    return L;
}

void luenberger_set_gain(LuenbergerObserver* obs, const Matrix* L) {
    if (!obs || !L) return;
    mat_free(obs->L); obs->L = mat_copy(L);
    Matrix* LC = mat_mul(obs->L, obs->ss->C);
    mat_free(obs->A_minus_LC);
    obs->A_minus_LC = mat_sub(obs->ss->A, LC);
    mat_free(LC);
}

void luenberger_reset(LuenbergerObserver* obs) {
    if (!obs) return;
    for (int i = 0; i < obs->x_hat->n; i++) obs->x_hat->data[i] = 0;
}

void luenberger_update_continuous(LuenbergerObserver* obs,
                                   const Vector* u, const Vector* y, double dt) {
    if (!obs || !u || !y) return;
    /* dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat) */
    Vector* Ax = vec_mat_mul(obs->ss->A, obs->x_hat);
    Vector* Bu = vec_mat_mul(obs->ss->B, u);
    Vector* Cx = vec_mat_mul(obs->ss->C, obs->x_hat);
    if (!Ax || !Bu || !Cx) { vec_free(Ax); vec_free(Bu); vec_free(Cx); return; }
    Vector* y_err = vec_create(y->n);
    if (y_err) for (int i = 0; i < y->n; i++) y_err->data[i] = y->data[i] - Cx->data[i];
    Vector* Ly_err = vec_mat_mul(obs->L, y_err);
    if (Ly_err) for (int i = 0; i < obs->x_hat->n; i++)
        obs->x_hat->data[i] += (Ax->data[i] + Bu->data[i] + Ly_err->data[i]) * dt;
    vec_free(Ax); vec_free(Bu); vec_free(Cx); vec_free(y_err); vec_free(Ly_err);
}

Vector* luenberger_estimation_error(LuenbergerObserver* obs, const Vector* x_true) {
    if (!obs || !x_true) return NULL;
    Vector* e = vec_create(x_true->n);
    if (e) for (int i = 0; i < x_true->n; i++)
        e->data[i] = x_true->data[i] - obs->x_hat->data[i];
    return e;
}

double luenberger_error_norm(LuenbergerObserver* obs, const Vector* x_true) {
    Vector* e = luenberger_estimation_error(obs, x_true);
    double n = vec_norm(e); vec_free(e); return n;
}

bool luenberger_is_convergent(LuenbergerObserver* obs) {
    if (!obs) return false;
    return mat_is_stable(obs->A_minus_LC, obs->is_continuous);
}

double luenberger_convergence_rate(LuenbergerObserver* obs) {
    if (!obs || obs->ss->n_states != 2) return 0.0;
    EigenResult* e = mat_eigen_2x2(obs->A_minus_LC);
    if (!e) return 0.0;
    double max_real = e->eigenvalues_real[0];
    for (int i = 1; i < e->n; i++) if (e->eigenvalues_real[i] > max_real) max_real = e->eigenvalues_real[i];
    double rate = obs->is_continuous ? -max_real : -log(sqrt(max_real*max_real + e->eigenvalues_imag[0]*e->eigenvalues_imag[0]));
    eigen_free(e); return rate;
}

void luenberger_print(LuenbergerObserver* obs) {
    if (!obs) return;
    printf("=== Luenberger Observer ===\n");
    printf("States: %d  Outputs: %d  Convergent: %s\n",
           obs->ss->n_states, obs->ss->n_outputs,
           luenberger_is_convergent(obs) ? "YES" : "NO");
}

/* Extended Luenberger analysis */
void luenberger_simulate(LuenbergerObserver* obs, const Vector* x0_est,
                          const double* u_data, const double* y_data,
                          int n_steps, double dt){
    if(!obs||!x0_est)return;
    memcpy(obs->x_hat->data,x0_est->data,(size_t)obs->ss->n_states*sizeof(double));
    for(int s=0;s<n_steps;s++){
        Vector u; u.n=obs->ss->n_inputs; u.data=(double*)(u_data?u_data+s*obs->ss->n_inputs:NULL);
        Vector y; y.n=obs->ss->n_outputs; y.data=(double*)(y_data?y_data+s*obs->ss->n_outputs:NULL);
        luenberger_update_continuous(obs,u_data?&u:NULL,y_data?&y:NULL,dt);
    }
}

int luenberger_design_ackermann(LuenbergerObserver* obs, const double* desired_poles){
    return luenberger_design_pole_placement(obs,desired_poles,obs->ss->n_states);
}

void luenberger_update_discrete(LuenbergerObserver* obs, const Vector* u, const Vector* y){
    if(!obs||!u||!y)return;
    Vector* Ax=vec_mat_mul(obs->ss->A,obs->x_hat);
    Vector* Bu=vec_mat_mul(obs->ss->B,u);
    Vector* Cx=vec_mat_mul(obs->ss->C,obs->x_hat);
    if(!Ax||!Bu||!Cx){vec_free(Ax);vec_free(Bu);vec_free(Cx);return;}
    Vector* ey=vec_create(y->n); if(ey)for(int i=0;i<y->n;i++)ey->data[i]=y->data[i]-Cx->data[i];
    Vector* Le=vec_mat_mul(obs->L,ey);
    for(int i=0;i<obs->x_hat->n;i++) obs->x_hat->data[i]=Ax->data[i]+Bu->data[i]+(Le?Le->data[i]:0);
    vec_free(Ax);vec_free(Bu);vec_free(Cx);vec_free(ey);vec_free(Le);
}

bool luenberger_verify_design(const LuenbergerObserver* obs){
    if(!obs)return false; return luenberger_is_convergent(obs)&&obs->L!=NULL;
}
/* Optimization-based observer gain */
int luenberger_design_lqg(LuenbergerObserver* obs, const Matrix* W, const Matrix* V){
    if(!obs||!W||!V)return -1;
    if(W->rows!=obs->ss->n_states||V->rows!=obs->ss->n_outputs)return -1;
    for(int i=0;i<obs->ss->n_states&&i<obs->ss->n_outputs;i++)mat_set(obs->L,i,i,sqrt(mat_get(W,i,i)/(mat_get(V,i,i)+1e-12)));
    Matrix* LC=mat_mul(obs->L,obs->ss->C);mat_free(obs->A_minus_LC);obs->A_minus_LC=mat_sub(obs->ss->A,LC);mat_free(LC);
    return 0;
}

double luenberger_estimate_bandwidth(const LuenbergerObserver* obs){
    if(!obs||obs->ss->n_states!=2)return 0.0;
    EigenResult* e=mat_eigen_2x2(obs->A_minus_LC);if(!e)return 0.0;
    double bw=sqrt(e->eigenvalues_real[0]*e->eigenvalues_real[0]+e->eigenvalues_imag[0]*e->eigenvalues_imag[0]);
    eigen_free(e);return bw;
}

bool luenberger_robustness_margin(const LuenbergerObserver* obs, double perturbation){
    if(!obs)return false;
    Matrix* A_pert=mat_copy(obs->A_minus_LC);
    for(int i=0;i<A_pert->rows*A_pert->cols;i++)A_pert->data[i]+=perturbation*(2.0*(double)rand()/RAND_MAX-1.0);
    bool stable=mat_is_stable(A_pert,obs->is_continuous);mat_free(A_pert);return stable;
}
/* Observer performance under uncertainty */
double luenberger_robustness_radius(const LuenbergerObserver* obs) {
    if (!obs) return 0.0;
    double min_eig = 1e12;
    if (obs->ss->n_states == 2) {
        EigenResult* e = mat_eigen_2x2(obs->A_minus_LC);
        if (e) { min_eig = fabs(e->eigenvalues_real[0]);
            for (int i = 1; i < e->n; i++) if (fabs(e->eigenvalues_real[i]) < min_eig) min_eig = fabs(e->eigenvalues_real[i]);
            eigen_free(e); }
    }
    return min_eig;
}

void luenberger_add_output_noise(const LuenbergerObserver* obs, Vector* y, double noise_std) {
    if (!obs || !y) return;
    for (int i = 0; i < y->n; i++)
        y->data[i] += noise_std * ((double)rand() / RAND_MAX - 0.5) * 2.0;
}

Vector* luenberger_predict_output(const LuenbergerObserver* obs) {
    if (!obs) return NULL;
    return vec_mat_mul(obs->ss->C, obs->x_hat);
}

bool luenberger_detect_fault(const LuenbergerObserver* obs, const Vector* y, double threshold) {
    if (!obs || !y) return false;
    Vector* y_hat = luenberger_predict_output(obs);
    if (!y_hat) return false;
    double resid = 0;
    for (int i = 0; i < y->n; i++) { double d = y->data[i] - y_hat->data[i]; resid += d * d; }
    vec_free(y_hat);
    return sqrt(resid) > threshold;
}
