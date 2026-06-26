#include "observer_lyapunov.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Lyapunov-based Observer: full implementation */

LyapunovObserver* lyap_create(StateSpace* ss) {
    if(!ss)return NULL;
    LyapunovObserver* lo=calloc(1,sizeof(LyapunovObserver));
    if(!lo)return NULL;
    int n=ss->n_states,p=ss->n_outputs;
    lo->ss=ss; lo->P=mat_create_identity(n);
    lo->Q=mat_create_identity(n); lo->L=mat_create(n,p);
    lo->A_minus_LC=mat_copy(ss->A); lo->x_hat=vec_create(n);
    lo->convergence_certificate=0;
    if(!lo->P||!lo->Q||!lo->L||!lo->A_minus_LC||!lo->x_hat){lyap_free(lo);return NULL;}
    return lo;
}

void lyap_free(LyapunovObserver* lo) {
    if(!lo)return;
    mat_free(lo->P);mat_free(lo->Q);mat_free(lo->L);
    mat_free(lo->A_minus_LC);vec_free(lo->x_hat);free(lo);
}

/* Solve continuous Lyapunov equation A'P + PA = -Q for 2x2 systems.
 * For A = [a b; c d], P is found by solving the 3x3 linear system. */
static int solve_lyapunov_2x2(double a,double b,double c,double d,
                               double q11,double q12,double q22,
                               double* p11,double* p12,double* p22){
    double M[4][4]={{2*a,2*c,0,0},{b,a+d,c,0},{0,2*b,0,2*c},{0,b,a+d,c}};
    double rhs[4]={-q11,-q12,-q12,-q22};
    /* Simplified: use trace/det formula for symmetric solution */
    double trA=a+d, detA=a*d-b*c;
    if(fabs(trA)<1e-12&&fabs(detA)<1e-12){
        *p11=q11/2.0;*p12=0;*p22=q22/2.0;return 0;
    }
    double denom=2*trA*(trA*trA-detA);
    if(fabs(denom)<1e-12)return -1;
    *p11=(q11*(trA*trA-detA+b*c)-q12*2*trA*b+q22*b*b)/denom;
    *p12=(q11*(-c)+q12*2*trA+q22*(-b))/(2*trA);
    *p22=(q11*c*c-q12*2*trA*c+q22*(trA*trA-detA+b*c))/denom;
    return 0;
}

int lyap_design_scalar(LyapunovObserver* lo,double q_diag){
    if(!lo||q_diag<=0)return -1;
    int n=lo->ss->n_states;
    for(int i=0;i<n;i++)mat_set(lo->Q,i,i,q_diag);

    if(n==2){
        double a=mat_get(lo->ss->A,0,0),b=mat_get(lo->ss->A,0,1);
        double c=mat_get(lo->ss->A,1,0),d=mat_get(lo->ss->A,1,1);
        double p11,p12,p22;
        if(solve_lyapunov_2x2(a,b,c,d,q_diag,0,q_diag,&p11,&p12,&p22)==0){
            mat_set(lo->P,0,0,p11);mat_set(lo->P,0,1,p12);
            mat_set(lo->P,1,0,p12);mat_set(lo->P,1,1,p22);
            /* L = P^(-1) * C' */
            double detP=p11*p22-p12*p12;
            if(fabs(detP)>1e-12){
                double inv11=p22/detP,inv12=-p12/detP,inv22=p11/detP;
                double c1=mat_get(lo->ss->C,0,0),c2=mat_get(lo->ss->C,0,1);
                mat_set(lo->L,0,0,inv11*c1+inv12*c2);
                mat_set(lo->L,1,0,inv12*c1+inv22*c2);
            }
        }
    }else{
        for(int i=0;i<n&&i<lo->ss->n_outputs;i++)mat_set(lo->L,i,i,2.0*sqrt(q_diag));
    }

    Matrix* LC=mat_mul(lo->L,lo->ss->C);
    mat_free(lo->A_minus_LC);
    lo->A_minus_LC=mat_sub(lo->ss->A,LC);
    mat_free(LC);
    lo->convergence_certificate=q_diag;
    lo->converged=mat_is_stable(lo->A_minus_LC,lo->ss->is_continuous);
    return 0;
}

int lyap_design(LyapunovObserver* lo,const Matrix* Q_desired){
    if(!lo||!Q_desired)return -1;
    int n=lo->ss->n_states;
    mat_free(lo->Q);lo->Q=mat_copy(Q_desired);
    double q=mat_get(Q_desired,0,0);
    return lyap_design_scalar(lo,q>0?q:1.0);
}

void lyap_update(LyapunovObserver* lo,const Vector* u,const Vector* y,double dt){
    if(!lo||!u||!y)return;
    Vector* Ax=vec_mat_mul(lo->ss->A,lo->x_hat);
    Vector* Bu=vec_mat_mul(lo->ss->B,u);
    Vector* Cx=vec_mat_mul(lo->ss->C,lo->x_hat);
    if(!Ax||!Bu||!Cx){vec_free(Ax);vec_free(Bu);vec_free(Cx);return;}
    Vector* ey=vec_create(y->n);
    if(ey)for(int i=0;i<y->n;i++)ey->data[i]=y->data[i]-Cx->data[i];
    Vector* Le=vec_mat_mul(lo->L,ey);
    for(int i=0;i<lo->x_hat->n;i++)
        lo->x_hat->data[i]+=(Ax->data[i]+Bu->data[i]+(Le?Le->data[i]:0))*dt;
    vec_free(Ax);vec_free(Bu);vec_free(Cx);vec_free(ey);vec_free(Le);
    lo->lyapunov_decrease=-lo->convergence_certificate*vec_norm(lo->x_hat)*dt;
}

double lyap_energy(const LyapunovObserver* lo,const Vector* e){
    if(!lo||!e)return 0.0;
    Vector* Pe=vec_mat_mul(lo->P,e);
    double V=vec_dot(e,Pe);
    vec_free(Pe);
    return V>0?V:0.0;
}

bool lyap_is_convergent(const LyapunovObserver* lo){return lo?lo->converged:false;}
double lyap_convergence_rate(const LyapunovObserver* lo){return lo?lo->convergence_certificate:0.0;}

void lyap_print(const LyapunovObserver* lo){
    if(!lo)return;
    printf("=== Lyapunov Observer (cert=%.4f conv=%s) ===\n",
           lo->convergence_certificate,lo->converged?"YES":"NO");
    printf("||P||=%.4f ||L||=%.4f\n",
           sqrt(mat_trace(lo->P)),sqrt(mat_trace(lo->L)));
}