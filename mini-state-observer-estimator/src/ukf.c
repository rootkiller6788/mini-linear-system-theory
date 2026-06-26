#include "gst_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Unscented Kalman Filter: uses sigma points for nonlinear transformation.
   More accurate than EKF for highly nonlinear systems (Julier & Uhlmann 1997). */

typedef struct {
    Matrix* P; Matrix* Q; Matrix* R; Matrix* K; Vector* x_hat;
    int n,m,p,k; double alpha,beta,kappa,lambda;
    Vector** sigma_points; Matrix* sigma_weights; int n_sigma;
    void (*f_func)(const double*,const double*,double*,int,int);
    void (*h_func)(const double*,double*,int,int);
} UnscentedKalmanFilter;

UnscentedKalmanFilter* ukf_create(int n,int m,int p,
    void(*f)(const double*,const double*,double*,int,int),
    void(*h)(const double*,double*,int,int)){
    if(n<=0||!f||!h)return NULL;
    UnscentedKalmanFilter* ukf=calloc(1,sizeof(UnscentedKalmanFilter));
    if(!ukf)return NULL;
    ukf->n=n;ukf->m=m;ukf->p=p;ukf->alpha=0.001;ukf->beta=2;ukf->kappa=0;
    ukf->lambda=ukf->alpha*ukf->alpha*(n+ukf->kappa)-n;
    ukf->n_sigma=2*n+1;
    ukf->P=mat_create_identity(n);ukf->Q=mat_create_identity(n);ukf->R=mat_create_identity(p);
    ukf->K=mat_create(n,p);ukf->x_hat=vec_create(n);
    ukf->f_func=f;ukf->h_func=h;
    ukf->sigma_points=malloc((size_t)ukf->n_sigma*sizeof(Vector*));
    for(int i=0;i<ukf->n_sigma;i++)ukf->sigma_points[i]=vec_create(n);
    if(!ukf->P||!ukf->Q||!ukf->R||!ukf->K||!ukf->x_hat){ukf_free(ukf);return NULL;}
    return ukf;
}

void ukf_free(UnscentedKalmanFilter* ukf){
    if(!ukf)return;
    mat_free(ukf->P);mat_free(ukf->Q);mat_free(ukf->R);mat_free(ukf->K);
    vec_free(ukf->x_hat);
    if(ukf->sigma_points){for(int i=0;i<ukf->n_sigma;i++)vec_free(ukf->sigma_points[i]);free(ukf->sigma_points);}
    if(ukf->sigma_weights)mat_free(ukf->sigma_weights);
    free(ukf);
}

void ukf_set_covariances(UnscentedKalmanFilter* ukf,const Matrix* Q,const Matrix* R,const Matrix* P0){
    if(!ukf)return; if(Q){mat_free(ukf->Q);ukf->Q=mat_copy(Q);} if(R){mat_free(ukf->R);ukf->R=mat_copy(R);} if(P0){mat_free(ukf->P);ukf->P=mat_copy(P0);}
}

static void ukf_generate_sigma_points(UnscentedKalmanFilter* ukf){
    int n=ukf->n; double lambda=ukf->lambda;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)ukf->sigma_points[0]->data[j]=ukf->x_hat->data[j];
    double c=sqrt(n+lambda);
    for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){ukf->sigma_points[i+1]->data[j]=ukf->x_hat->data[j]+c*sqrt(fabs(ukf->P->data[j*n+j]));ukf->sigma_points[i+n+1]->data[j]=ukf->x_hat->data[j]-c*sqrt(fabs(ukf->P->data[j*n+j]));}
    }
}

void ukf_predict(UnscentedKalmanFilter* ukf,const Vector* u){
    if(!ukf)return;
    ukf_generate_sigma_points(ukf);
    int n=ukf->n; double zero_u[16]={0};
    for(int i=0;i<ukf->n_sigma;i++)ukf->f_func(ukf->sigma_points[i]->data,u?u->data:zero_u,ukf->sigma_points[i]->data,n,ukf->m);
    for(int j=0;j<n;j++){double sum=0;for(int i=0;i<ukf->n_sigma;i++)sum+=ukf->sigma_points[i]->data[j];ukf->x_hat->data[j]=sum/(double)ukf->n_sigma;}
    Matrix* Pn=mat_create(n,n);
    for(int i=0;i<ukf->n_sigma;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++){
        double dj=ukf->sigma_points[i]->data[j]-ukf->x_hat->data[j];
        double dk=ukf->sigma_points[i]->data[k]-ukf->x_hat->data[k];
        Pn->data[j*n+k]+=dj*dk/(double)ukf->n_sigma;
    }
    mat_free(ukf->P);ukf->P=mat_add(Pn,ukf->Q);mat_free(Pn);
}

void ukf_update(UnscentedKalmanFilter* ukf,const Vector* y){
    if(!ukf||!y)return;
    ukf_generate_sigma_points(ukf); int n=ukf->n,p=ukf->p;
    Vector** y_sigma=malloc((size_t)ukf->n_sigma*sizeof(Vector*));
    for(int i=0;i<ukf->n_sigma;i++){y_sigma[i]=vec_create(p);ukf->h_func(ukf->sigma_points[i]->data,y_sigma[i]->data,n,p);}
    double y_pred[16]={0};for(int j=0;j<p;j++){for(int i=0;i<ukf->n_sigma;i++)y_pred[j]+=y_sigma[i]->data[j];y_pred[j]/=ukf->n_sigma;}
    Matrix* Pyy=mat_create(p,p);
    for(int i=0;i<ukf->n_sigma;i++)for(int j=0;j<p;j++)for(int k=0;k<p;k++){Pyy->data[j*p+k]+=(y_sigma[i]->data[j]-y_pred[j])*(y_sigma[i]->data[k]-y_pred[k])/ukf->n_sigma;}
    Matrix* PyyR=mat_add(Pyy,ukf->R);Matrix* Si=mat_inverse(PyyR);
    if(!Si){for(int i=0;i<ukf->n_sigma;i++)vec_free(y_sigma[i]);free(y_sigma);mat_free(Pyy);mat_free(PyyR);return;}
    mat_free(ukf->K);ukf->K=mat_create(n,p);
    for(int i=0;i<n;i++)for(int j=0;j<p;j++){double sum=0;for(int s=0;s<ukf->n_sigma;s++)sum+=(ukf->sigma_points[s]->data[i]-ukf->x_hat->data[i])*(y_sigma[s]->data[j]-y_pred[j]);ukf->K->data[i*p+j]=sum*Si->data[j*p+j]/ukf->n_sigma;}
    for(int i=0;i<n;i++)for(int j=0;j<p;j++)ukf->x_hat->data[i]+=ukf->K->data[i*p+j]*(y->data[j]-y_pred[j]);
    mat_free(ukf->P);ukf->P=mat_create(n,n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int s=0;s<ukf->n_sigma;s++)ukf->P->data[i*n+j]+=(ukf->sigma_points[s]->data[i]-ukf->x_hat->data[i])*(ukf->sigma_points[s]->data[j]-ukf->x_hat->data[j])/ukf->n_sigma;
    for(int i=0;i<ukf->n_sigma;i++)vec_free(y_sigma[i]);free(y_sigma);mat_free(Pyy);mat_free(PyyR);mat_free(Si);
    ukf->k++;
}
void ukf_step(UnscentedKalmanFilter* ukf,const Vector* u,const Vector* y){ukf_predict(ukf,u);ukf_update(ukf,y);}
Vector* ukf_get_state(const UnscentedKalmanFilter* ukf){return ukf?ukf->x_hat:NULL;}
void ukf_print(const UnscentedKalmanFilter* ukf){if(!ukf)return;printf("=== UKF: n=%d m=%d p=%d k=%d ===\n",ukf->n,ukf->m,ukf->p,ukf->k);}
/* UKF extensions */
void ukf_set_parameters(UnscentedKalmanFilter* ukf, double alpha, double beta, double kappa) {
    if (!ukf) return;
    ukf->alpha = alpha; ukf->beta = beta; ukf->kappa = kappa;
    ukf->lambda = alpha * alpha * (ukf->n + kappa) - ukf->n;
}

double ukf_covariance_trace(const UnscentedKalmanFilter* ukf) {
    return ukf ? mat_trace(ukf->P) : 0.0;
}

bool ukf_has_converged(const UnscentedKalmanFilter* ukf, double tol) {
    return ukf && mat_trace(ukf->P) < tol;
}

void ukf_reset(UnscentedKalmanFilter* ukf) {
    if (!ukf) return;
    for (int i = 0; i < ukf->n; i++) ukf->x_hat->data[i] = 0;
    mat_free(ukf->P); ukf->P = mat_create_identity(ukf->n);
    ukf->k = 0;
}

Vector* ukf_predict_measurement(const UnscentedKalmanFilter* ukf) {
    if (!ukf) return NULL;
    Vector* yp = vec_create(ukf->p);
    if (yp) ukf->h_func(ukf->x_hat->data, yp->data, ukf->n, ukf->p);
    return yp;
}
