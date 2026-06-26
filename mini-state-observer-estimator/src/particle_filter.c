#include "gst_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Particle Filter: Monte Carlo state estimation using weighted particles.
   Also known as Sequential Monte Carlo (SMC).
   Resampling step prevents particle degeneracy. */

typedef struct {
    double* x; double weight;
} Particle;

typedef struct {
    Particle* particles; int n_particles; int n_states;
    Vector* x_est; Vector* x_cov;
    void (*f_func)(const double*,const double*,double*,int,int);
    void (*h_func)(const double*,double*,int,int);
    double (*likelihood)(const double*,const double*,int);
    int k; bool initialized;
} ParticleFilter;

ParticleFilter* pf_create(int n_particles, int n_states, int n_outputs,
    void(*f)(const double*,const double*,double*,int,int),
    void(*h)(const double*,double*,int,int),
    double(*lik)(const double*,const double*,int)){
    if(n_particles<=0||n_states<=0||!f||!h||!lik)return NULL;
    ParticleFilter* pf=calloc(1,sizeof(ParticleFilter));
    if(!pf)return NULL;
    pf->n_particles=n_particles;pf->n_states=n_states;
    pf->particles=malloc((size_t)n_particles*sizeof(Particle));
    for(int i=0;i<n_particles;i++){pf->particles[i].x=calloc((size_t)n_states,sizeof(double));pf->particles[i].weight=1.0/n_particles;}
    pf->x_est=vec_create(n_states);pf->f_func=f;pf->h_func=h;pf->likelihood=lik;
    return pf;
}

void pf_free(ParticleFilter* pf){
    if(!pf)return;
    for(int i=0;i<pf->n_particles;i++)free(pf->particles[i].x);
    free(pf->particles);vec_free(pf->x_est);vec_free(pf->x_cov);free(pf);
}

void pf_init(ParticleFilter* pf,const Vector* x0,const Matrix* P0){
    if(!pf||!x0)return;
    for(int i=0;i<pf->n_particles;i++){
        memcpy(pf->particles[i].x,x0->data,(size_t)pf->n_states*sizeof(double));
        double std=sqrt(fabs(mat_get(P0,i%pf->n_states,i%pf->n_states)));
        pf->particles[i].x[i%pf->n_states]+=std*((double)rand()/RAND_MAX-0.5)*2.0;
        pf->particles[i].weight=1.0/(double)pf->n_particles;
    }
    pf->initialized=true;
}

void pf_predict(ParticleFilter* pf,const Vector* u){
    if(!pf||!pf->initialized)return;
    for(int i=0;i<pf->n_particles;i++)
        pf->f_func(pf->particles[i].x,u?u->data:NULL,pf->particles[i].x,pf->n_states,u?u->n:0);
}

void pf_update(ParticleFilter* pf,const Vector* y){
    if(!pf||!y||!pf->initialized)return;
    double total_w=0; double yp[16]={0};
    for(int i=0;i<pf->n_particles;i++){
        pf->h_func(pf->particles[i].x,yp,pf->n_states,0);
        pf->particles[i].weight*=pf->likelihood(yp,y->data,0);
        total_w+=pf->particles[i].weight;
    }
    for(int i=0;i<pf->n_particles;i++)pf->particles[i].weight/=(total_w+1e-12);
    for(int j=0;j<pf->n_states;j++){pf->x_est->data[j]=0;for(int i=0;i<pf->n_particles;i++)pf->x_est->data[j]+=pf->particles[i].weight*pf->particles[i].x[j];}
    double Neff=0;for(int i=0;i<pf->n_particles;i++)Neff+=pf->particles[i].weight*pf->particles[i].weight;Neff=1.0/(Neff+1e-12);
    if(Neff<pf->n_particles*0.5){
        double* cum=malloc((size_t)pf->n_particles*sizeof(double));cum[0]=pf->particles[0].weight;for(int i=1;i<pf->n_particles;i++)cum[i]=cum[i-1]+pf->particles[i].weight;
        Particle* newp=malloc((size_t)pf->n_particles*sizeof(Particle));for(int i=0;i<pf->n_particles;i++){newp[i].x=calloc((size_t)pf->n_states,sizeof(double));}
        for(int i=0;i<pf->n_particles;i++){double r=(double)rand()/RAND_MAX;int idx=0;while(idx<pf->n_particles-1&&cum[idx]<r)idx++;memcpy(newp[i].x,pf->particles[idx].x,(size_t)pf->n_states*sizeof(double));newp[i].weight=1.0/(double)pf->n_particles;}
        for(int i=0;i<pf->n_particles;i++){free(pf->particles[i].x);pf->particles[i].x=newp[i].x;pf->particles[i].weight=newp[i].weight;}
        free(cum);free(newp);
    }
    pf->k++;
}

void pf_step(ParticleFilter* pf,const Vector* u,const Vector* y){pf_predict(pf,u);pf_update(pf,y);}
Vector* pf_get_estimate(const ParticleFilter* pf){return pf?pf->x_est:NULL;}
int pf_effective_particles(const ParticleFilter* pf){if(!pf)return 0;double neff=0;for(int i=0;i<pf->n_particles;i++)neff+=pf->particles[i].weight*pf->particles[i].weight;return(int)(1.0/(neff+1e-12));}
void pf_print(const ParticleFilter* pf){if(!pf)return;printf("=== PF: particles=%d effective=%d k=%d ===\n",pf->n_particles,pf_effective_particles(pf),pf->k);}
