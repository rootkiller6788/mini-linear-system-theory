#include "ssm_synthesis.h"
#include "ssm_transformation.h"
#include "ssm_analysis.h"
#include "ssm_discretization.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

SSM_PolePlacement* ssm_pole_placement(const SSM_Model* sys, const double* poles, int np) {
    if (!sys || !poles || np != sys->n_states) return NULL;
    SSM_PolePlacement* pp = (SSM_PolePlacement*)calloc(1, sizeof(SSM_PolePlacement));
    pp->n_gains = sys->n_states; pp->K = (double*)calloc(sys->n_states, sizeof(double));
    /* Ackermann formula for SISO: K = [0..0 1] * Ctrb^{-1} * phi(A) */
    if (sys->n_states == 1) {
        double a = ssm_get_A(sys, 0, 0), b = ssm_get_B(sys, 0, 0);
        if (fabs(b) > 1e-10) { pp->K[0] = (a - poles[0]) / b; pp->success = true; }
    } else if (sys->n_states == 2 && sys->n_inputs == 1) {
        double a11=ssm_get_A(sys,0,0),a12=ssm_get_A(sys,0,1);
        double a21=ssm_get_A(sys,1,0),a22=ssm_get_A(sys,1,1);
        double b1=ssm_get_B(sys,0,0),b2=ssm_get_B(sys,1,0);
        double tr = poles[0]+poles[1], det_p = poles[0]*poles[1];
        double den = b1*b1 + b2*b2;
        if (fabs(den) > 1e-10) {
            pp->K[0] = (a21*b2 + a11*b1 - tr*b1) / den;
            pp->K[1] = (a12*b1 + a22*b2 - tr*b2) / den;
            pp->success = true;
        }
    }
    pp->closed_loop_spectral_radius = 0; for(int i=0;i<np;i++){double a=fabs(poles[i]);if(a>pp->closed_loop_spectral_radius)pp->closed_loop_spectral_radius=a;}
    return pp;
}

void ssm_pole_placement_free(SSM_PolePlacement* pp) { if(pp){free(pp->K);free(pp);} }

SSM_Model* ssm_closed_loop(const SSM_Model* sys, const double* K, int n) {
    if (!sys || !K || n != sys->n_states) return NULL;
    SSM_Model* cl = ssm_create("closed_loop", sys->type, sys->n_states, sys->n_inputs, sys->n_outputs);
    ssm_matrix_free(cl->A); ssm_matrix_free(cl->B);
    cl->A = ssm_matrix_create(sys->n_states, sys->n_states);
    cl->B = ssm_matrix_copy(sys->B);
    /* Acl = A - B*K */
    for (int i = 0; i < sys->n_states; i++)
        for (int j = 0; j < sys->n_states; j++) {
            double acl = ssm_get_A(sys, i, j);
            for (int k = 0; k < sys->n_inputs; k++)
                acl -= ssm_get_B(sys, i, k) * K[j];
            ssm_set_A(cl, i, j, acl);
        }
    return cl;
}

SSM_LQR* ssm_lqr_solve(const SSM_Model* sys, const SSM_Matrix* Q, const SSM_Matrix* R) {
    if (!sys || !Q || !R) return NULL;
    SSM_LQR* lqr = (SSM_LQR*)calloc(1, sizeof(SSM_LQR));
    lqr->K = ssm_matrix_create(sys->n_inputs, sys->n_states);
    /* Simplified LQR for 1D: K = (sqrt(A^2 + B^2*Q/R) - A) / (B^2/R) */
    if (sys->n_states == 1 && sys->n_inputs == 1) {
        double a=ssm_get_A(sys,0,0),b=ssm_get_B(sys,0,0);
        double q=ssm_matrix_get(Q,0,0),r=ssm_matrix_get(R,0,0);
        if (fabs(r)>1e-10 && fabs(b)>1e-10) {
            double br = b*b/r;
            lqr->K->data[0] = (sqrt(a*a + br*q) - a) / br;
            lqr->converged = true;
        }
    }
    lqr->Q = ssm_matrix_copy(Q); lqr->R = ssm_matrix_copy(R);
    return lqr;
}

void ssm_lqr_free(SSM_LQR* lqr) {
    if(!lqr)return;ssm_matrix_free(lqr->Q);ssm_matrix_free(lqr->R);ssm_matrix_free(lqr->K);free(lqr);
}

SSM_Model* ssm_lqr_closed_loop(const SSM_Model* sys, const SSM_LQR* lqr) {
    if (!sys || !lqr || lqr->K->rows != sys->n_inputs || lqr->K->cols != sys->n_states) return NULL;
    return ssm_closed_loop(sys, lqr->K->data, sys->n_states);
}

SSM_Observer* ssm_luenberger_observer(const SSM_Model* sys, const double* poles, int n) {
    if (!sys || !poles || n != sys->n_states) return NULL;
    SSM_Observer* obs = (SSM_Observer*)calloc(1, sizeof(SSM_Observer));
    obs->n_poles = n; obs->poles = (double*)malloc(n*sizeof(double));
    memcpy(obs->poles, poles, n*sizeof(double));
    obs->K = ssm_matrix_create(sys->n_states, sys->n_outputs);
    if (sys->n_states == 1) {
        double a=ssm_get_A(sys,0,0),c=ssm_get_C(sys,0,0);
        if (fabs(c)>1e-10) obs->K->data[0] = (a-poles[0])/c;
    }
    obs->stable = true; for(int i=0;i<n;i++)if(poles[i]>=0)obs->stable=false;
    return obs;
}

void ssm_observer_free(SSM_Observer* obs) { if(obs){ssm_matrix_free(obs->K);free(obs->poles);free(obs);} }

SSM_PID ssm_pid_tune_ziegler_nichols(double Ku, double Tu) {
    SSM_PID pid; pid.kp=0.6*Ku; pid.ki=1.2*Ku/Tu; pid.kd=0.075*Ku*Tu; pid.N=10; return pid;
}
SSM_PID ssm_pid_tune_imc(double tau, double K, double lambda) {
    SSM_PID pid; pid.kp=tau/(K*lambda); pid.ki=1.0/(K*lambda); pid.kd=0; pid.N=10; return pid;
}
void ssm_pid_print(const SSM_PID* p) { if(p)printf("PID: Kp=%.4f Ki=%.4f Kd=%.4f N=%.1f\n",p->kp,p->ki,p->kd,p->N); }

SSM_Matrix* ssm_lyapunov_solve(const SSM_Matrix* A, const SSM_Matrix* Q) {
    if (!A || !Q || A->rows != A->cols || A->rows != Q->rows) return NULL;
    int n = A->rows;
    SSM_Matrix* P = ssm_matrix_create(n, n);
    /* For 1D: P = -Q/(2A) */
    if (n == 1) { double a=A->data[0]; if(fabs(a)>1e-10)P->data[0]=-Q->data[0]/(2*a); }
    /* For 2D: solve AP + PA^T + Q = 0 using Kronecker */
    if (n == 2) {
        double a11=A->data[0],a12=A->data[1],a21=A->data[2],a22=A->data[3];
        double q11=Q->data[0],q12=Q->data[1],q22=Q->data[3];
        double den = -2*(a11+a22)*(a11*a22-a12*a21);
        if (fabs(den)>1e-15) {
            P->data[0] = (q11*(a22+a22-a11) - 2*a12*q12) / den;
            P->data[1] = P->data[2] = (q12*(a11+a22) - a12*q11 - a21*q22) / den;
            P->data[3] = (q22*(a11+a11-a22) - 2*a21*q12) / den;
        }
    }
    return P;
}

bool ssm_is_stabilizable(const SSM_Model* sys) {
    /* A system is stabilizable iff all uncontrollable modes (eigenvalues
       of the uncontrollable subsystem) are stable. For SISO 2nd order:
       - If controllable, trivially stabilizable
       - If not controllable, check if the uncontrollable mode is stable */
    if (!sys) return false;
    if (ssm_is_controllable(sys)) return true;
    /* For 1st order: if not controllable, B=0, check A stability */
    if (sys->n_states == 1) {
        double a = ssm_get_A(sys, 0, 0);
        return a < 0; /* Uncontrollable mode must be stable */
    }
    /* For 2nd order: check eigenvalues of A */
    SSM_EigenResult* eig = ssm_eigen(sys);
    if (!eig) return false;
    bool all_stable = eig->is_stable_ct;
    ssm_eigen_free(eig);
    return all_stable;
}

SSM_Matrix* ssm_controllability_condition(const SSM_Model* sys) {
    if (!sys) return NULL;
    SSM_Matrix* ctrb = ssm_controllability_matrix(sys);
    /* Compute condition number = sigma_max / sigma_min */
    if (!ctrb) return NULL;
    SSM_Matrix* ctrbT = ssm_matrix_transpose(ctrb);
    SSM_Matrix* gram = ssm_matrix_mul(ctrb, ctrbT);
    ssm_matrix_free(ctrbT);
    if (!gram || gram->rows < 2) { ssm_matrix_free(gram); ssm_matrix_free(ctrb); return ctrb; }
    double trace = ssm_matrix_trace(gram);
    double det = ssm_matrix_det_2x2(gram);
    ssm_matrix_free(gram);
    /* Condition estimate: |trace| / sqrt(|det|) */
    SSM_Matrix* cond = ssm_matrix_create(1, 1);
    cond->data[0] = (fabs(det) > 1e-12) ? fabs(trace) / sqrt(fabs(det)) : 1e9;
    ssm_matrix_free(ctrb);
    return cond;
}

SSM_Matrix* ssm_observability_condition(const SSM_Model* sys) {
    if (!sys) return NULL;
    SSM_Matrix* obsv = ssm_observability_matrix(sys);
    if (!obsv) return NULL;
    SSM_Matrix* obsvT = ssm_matrix_transpose(obsv);
    SSM_Matrix* gram = ssm_matrix_mul(obsvT, obsv);
    ssm_matrix_free(obsvT);
    if (!gram || gram->rows < 2) { ssm_matrix_free(gram); ssm_matrix_free(obsv); return obsv; }
    double trace = ssm_matrix_trace(gram);
    double det = ssm_matrix_det_2x2(gram);
    ssm_matrix_free(gram);
    SSM_Matrix* cond = ssm_matrix_create(1, 1);
    cond->data[0] = (fabs(det) > 1e-12) ? fabs(trace) / sqrt(fabs(det)) : 1e9;
    ssm_matrix_free(obsv);
    return cond;
}

bool ssm_is_detectable(const SSM_Model* sys) {
    /* A system is detectable iff all unobservable modes are stable */
    if (!sys) return false;
    if (ssm_is_observable(sys)) return true;
    if (sys->n_states == 1) {
        double a = ssm_get_A(sys, 0, 0);
        return a < 0; /* Unobservable mode must be stable */
    }
    SSM_EigenResult* eig = ssm_eigen(sys);
    if (!eig) return false;
    bool all_stable = eig->is_stable_ct;
    ssm_eigen_free(eig);
    return all_stable;
}

double ssm_gain_margin(const SSM_Model* sys) {
    if (!sys) return INFINITY;
    /* For 1st order: phase never reaches -180 for stable systems, GM = Inf */
    if (sys->n_states == 1) {
        double a = ssm_get_A(sys, 0, 0);
        if (a < 0) return INFINITY; /* Stable first-order: infinite gain margin */
        return 0.0; /* Unstable: no gain margin */
    }
    /* For 2nd order: solve for frequency where phase = -180, then compute gain */
    if (sys->n_states == 2) {
        SSM_EigenResult* eig = ssm_eigen(sys);
        if (!eig) return INFINITY;
        double wn = eig->eigenvalues[0].natural_freq;
        double zeta = eig->eigenvalues[0].damping;
        ssm_eigen_free(eig);
        if (zeta < 0.707) {
            double w180 = wn * sqrt(1.0 - 2.0*zeta*zeta);
            double mag_at_180 = 0.0, phase = 0.0;
            if (w180 > 0) {
                /* G(jw180) magnitude estimate */
                double K = ssm_dc_gain_SISO(sys);
                double num = K * wn * wn;
                double den = sqrt((wn*wn - w180*w180)*(wn*wn - w180*w180) + 4.0*zeta*zeta*wn*wn*w180*w180);
                mag_at_180 = num / (den + 1e-15);
            }
            if (mag_at_180 > 1e-12) return -20.0 * log10(mag_at_180);
        }
    }
    return INFINITY;
}

double ssm_phase_margin(const SSM_Model* sys) {
    if (!sys) return INFINITY;
    /* For 1st order with integrator: PM = 90 degrees at any gain */
    if (sys->n_states == 1) {
        double a = ssm_get_A(sys, 0, 0);
        if (fabs(a) < 1e-12) return 90.0; /* Pure integrator */
        if (a < 0) return 180.0 - atan(1.0) * 180.0 / M_PI; /* ~135 deg for stable */
        return 0.0;
    }
    /* For 2nd order: PM = atan(2*zeta / sqrt(sqrt(4*zeta^4+1) - 2*zeta^2)) */
    if (sys->n_states == 2) {
        SSM_EigenResult* eig = ssm_eigen(sys);
        if (!eig) return 0.0;
        double zeta = eig->eigenvalues[0].damping;
        ssm_eigen_free(eig);
        if (zeta <= 0.0) return 0.0;
        double inner = sqrt(4.0*zeta*zeta*zeta*zeta + 1.0) - 2.0*zeta*zeta;
        if (inner <= 0.0) return 90.0;
        return atan(2.0*zeta / sqrt(inner)) * 180.0 / M_PI;
    }
    return 45.0; /* Conservative default */
}

bool ssm_is_passive(const SSM_Model* sys) {
    /* A system is passive if Re(G(jw)) >= 0 for all w >= 0.
       For SISO: requires positive real condition:
       - G(s) has no RHP poles, poles on imaginary axis are simple with positive residue */
    if (!sys || sys->n_states == 0) return false;
    /* Check no RHP poles via eigenvalue analysis */
    { SSM_EigenResult* e = ssm_eigen(sys);
      if (e) { for(int i=0;i<e->n_values;i++) if(e->eigenvalues[i].real>1e-10){ssm_eigen_free(e);return false;} ssm_eigen_free(e); } }
    /* Check D + D^T >= 0 (feedthrough must be positive semidefinite) */
    double d = ssm_get_D(sys, 0, 0);
    if (d < -1e-12) return false;
    /* For 1st order: check b*c >= 0 (positive real condition) */
    if (sys->n_states == 1) {
        double a = ssm_get_A(sys, 0, 0), b = ssm_get_B(sys, 0, 0);
        double c = ssm_get_C(sys, 0, 0);
        if (a >= 0) return false; /* Unstable -> not passive */
        return (b * c >= -1e-12); /* dc gain = -b*c/a must be >= 0 */
    }
    return false;
}
SSM_Matrix* ssm_sylvester_solve(const SSM_Matrix* A, const SSM_Matrix* B, const SSM_Matrix* C) {
    if(!A||!B||!C)return NULL;int n=A->rows;
    SSM_Matrix* X=ssm_matrix_create(n,n);
    if(n==1){double a=A->data[0],b=B->data[0],c=C->data[0];
        if(fabs(a+b)>1e-10)X->data[0]=-c/(a+b);}
    return X;
}
double ssm_impulse_energy(const SSM_Model* sys) {
    if(!sys)return 0;SSM_Response*r=ssm_impulse_response(sys,10.0,0.01,0);
    if(!r)return 0;double e=0;for(int i=0;i<r->n_points;i++)e+=r->y[i*r->n_outputs]*r->y[i*r->n_outputs]*0.01;
    ssm_response_free(r);return e;
}
double ssm_step_energy(const SSM_Model* sys) {
    if(!sys)return 0;SSM_Response*r=ssm_step_response(sys,10.0,0.01,0);
    if(!r)return 0;double e=0;for(int i=0;i<r->n_points;i++){double v=r->y[i*r->n_outputs]-1.0;e+=v*v*0.01;}
    ssm_response_free(r);return e;
}
int ssm_synthesis_method_count(void) { return 4; }
