#include "sliding_mode_observer.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

SlidingModeObserver* smo_create(StateSpace* ss){
    if(!ss)return NULL;
    SlidingModeObserver* smo=calloc(1,sizeof(SlidingModeObserver));
    if(!smo)return NULL;
    smo->ss=ss; smo->n=ss->n_states; smo->dt=0.01;
    smo->L=mat_create(ss->n_states,ss->n_outputs);
    smo->V=mat_create(ss->n_states,ss->n_outputs);
    smo->x_hat=vec_create(ss->n_states);
    smo->sliding_gain=1.0; smo->boundary_layer=0.01;
    if(!smo->L||!smo->V||!smo->x_hat){smo_free(smo);return NULL;}
    return smo;
}

void smo_free(SlidingModeObserver* smo){if(!smo)return;mat_free(smo->L);mat_free(smo->V);vec_free(smo->x_hat);free(smo);}

int smo_design(SlidingModeObserver* smo,double gain,double boundary){
    if(!smo||gain<=0)return -1;
    smo->sliding_gain=gain;
    smo->boundary_layer=boundary>0?boundary:0.01;
    /* Design injection matrix V: V = P^(-1)*C' where P from Lyapunov */
    int n=smo->ss->n_states,p=smo->ss->n_outputs;
    for(int i=0;i<n&&i<p;i++)mat_set(smo->V,i,i,gain);
    return 0;
}

void smo_design_super_twisting(SlidingModeObserver* smo,double lambda,double alpha){
    if(!smo)return;
    smo->sliding_gain=alpha;
    int n=smo->ss->n_states,p=smo->ss->n_outputs;
    for(int i=0;i<n&&i<p;i++){mat_set(smo->L,i,i,lambda);mat_set(smo->V,i,i,alpha);}
}

void smo_set_gain(SlidingModeObserver* smo,double gain){if(smo&&gain>0)smo->sliding_gain=gain;}
void smo_set_boundary_layer(SlidingModeObserver* smo,double layer){if(smo&&layer>0)smo->boundary_layer=layer;}

static double sat(double x,double layer){
    if(fabs(x)<=layer)return x/layer;
    return (x>0)?1.0:-1.0;
}

static double sign_func(double x){return (x>0)?1.0:((x<0)?-1.0:0.0);}

void smo_update(SlidingModeObserver* smo,const Vector* u,const Vector* y){
    if(!smo||!u||!y)return;
    Vector* Ax=vec_mat_mul(smo->ss->A,smo->x_hat);
    Vector* Bu=vec_mat_mul(smo->ss->B,u);
    Vector* Cx=vec_mat_mul(smo->ss->C,smo->x_hat);
    if(!Ax||!Bu||!Cx){vec_free(Ax);vec_free(Bu);vec_free(Cx);return;}
    Vector* ey=vec_create(y->n);
    if(ey)for(int i=0;i<y->n;i++)ey->data[i]=y->data[i]-Cx->data[i];
    Vector* vs=vec_create(smo->ss->n_outputs);
    if(vs){
        double chatter=0;
        for(int i=0;i<y->n;i++){
            vs->data[i]=smo->sliding_gain*sat(ey->data[i],smo->boundary_layer);
            chatter+=fabs(vs->data[i]);
        }
        smo->chattering_level=chatter/(double)y->n;
    }
    Vector* Vv=vec_mat_mul(smo->V,vs);
    for(int i=0;i<smo->x_hat->n;i++)
        smo->x_hat->data[i]+=(Ax->data[i]+Bu->data[i]+(Vv?Vv->data[i]:0))*smo->dt;
    smo->in_sliding_mode=(vec_norm(ey)<smo->boundary_layer);
    vec_free(Ax);vec_free(Bu);vec_free(Cx);vec_free(ey);vec_free(vs);vec_free(Vv);
}

double smo_sliding_surface(const SlidingModeObserver* smo,const Vector* y){
    if(!smo||!y)return 0.0;
    Vector* Cx=vec_mat_mul(smo->ss->C,smo->x_hat);
    if(!Cx)return 0.0;
    double s=0;
    for(int i=0;i<y->n&&i<Cx->n;i++){double d=y->data[i]-Cx->data[i];s+=d*d;}
    vec_free(Cx);return sqrt(s);
}

bool smo_is_sliding(const SlidingModeObserver* smo){return smo?smo->in_sliding_mode:false;}
bool smo_has_converged(const SlidingModeObserver* smo,const Vector* y,double tol){return smo&&smo_sliding_surface(smo,y)<tol;}
double smo_estimation_error_bound(const SlidingModeObserver* smo){return smo?smo->sliding_gain*smo->boundary_layer:0.0;}
void smo_reset(SlidingModeObserver* smo){if(smo)for(int i=0;i<smo->x_hat->n;i++)smo->x_hat->data[i]=0;}

void smo_print(const SlidingModeObserver* smo){
    if(!smo)return;
    printf("=== SMO: gain=%.2f layer=%.4f sliding=%s chatter=%.4f ===\n",
           smo->sliding_gain,smo->boundary_layer,smo->in_sliding_mode?"YES":"NO",smo->chattering_level);
}