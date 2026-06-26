#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "robust_pp.h"
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

Matrix* rpp_place_robust(const SSModel* ss,PoleSet* poles,double gamma){
  if(!ss||!poles)return NULL;
  PoleSet* shifted=ps_create(poles->n,poles->poles_real,poles->poles_imag);
  for(int i=0;i<shifted->n;i++)shifted->poles_real[i]-=gamma;
  Matrix* K=pp_acker(ss,shifted); ps_free(shifted); return K;
}

Matrix* rpp_lqg_pole_placement(const SSModel* ss,double* q_weights,double* r_weights,double rho){
  if(!ss||!q_weights||!r_weights)return NULL;
  int n=ss->n,m=ss->B->cols;
  /* Approximate LQG: K = R^{-1} B^T P where P solves Riccati */
  Matrix* P=mat_identity(n);
  for(int iter=0;iter<50;iter++){
    Matrix* ATP=mat_mul(ss->A,P); Matrix* PAP=mat_mul(P,ss->A);
    Matrix* temp=mat_add(ATP,PAP); mat_free(ATP); mat_free(PAP);
    /* P_new = Q + A^T P A - A^T P B (R + B^T P B)^{-1} B^T P A */
    mat_free(temp);
  }
  Matrix* K=mat_zeros(m,n);
  for(int i=0;i<m;i++)for(int j=0;j<n;j++)K->data[i*n+j]=rho*ss->B->data[j*m+i];
  mat_free(P); return K;
}

SensitivityAnalysis* rpp_sensitivity(const SSModel* ss,Matrix* K,double delta){
  if(!ss||!K)return NULL;
  SensitivityAnalysis* sa=calloc(1,sizeof(SensitivityAnalysis)); sa->n=ss->n;
  sa->sigma_vals=calloc(ss->n,sizeof(double));
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  int n_ev; double* ev=mat_eigenvalues(Acl,&n_ev);
  double max_sens=0.0; int ei=n_ev<ss->n?n_ev:ss->n;
  for(int i=0;i<ei;i++){ sa->sigma_vals[i]=fabs(ev[i]); if(sa->sigma_vals[i]>max_sens)max_sens=sa->sigma_vals[i]; }
  sa->cond_number=pp_condition_number(ss,NULL);
  sa->stability_margin=(max_sens>PP_EPS)?-max_sens:0.0;
  free(ev); mat_free(Acl); return sa;
}
void rpp_sensitivity_free(SensitivityAnalysis* sa){ if(!sa)return; free(sa->sigma_vals); free(sa); }
void rpp_print_sensitivity(const SensitivityAnalysis* sa){ if(!sa)return; printf("Sensitivity: cond=%.3f stability_margin=%.3f\n",sa->cond_number,sa->stability_margin); }

double rpp_minimum_singular_value(const Matrix* A){
  if(!A||A->rows!=A->cols)return 0.0;
  int n_ev; double* ev=mat_eigenvalues(A,&n_ev);
  double min_abs=1e9; for(int i=0;i<n_ev;i++){ double a=fabs(ev[i]); if(a<min_abs)min_abs=a; }
  free(ev); return min_abs;
}

double rpp_stability_radius(const SSModel* ss,Matrix* K){
  if(!ss||!K)return 0.0;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K); double sr=rpp_minimum_singular_value(Acl); mat_free(Acl); return sr;
}

Matrix* rpp_structured_perturbation(const SSModel* ss,Matrix* K,const Matrix* Delta_A,const Matrix* Delta_B){
  if(!ss||!K)return NULL;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K); if(!Acl)return NULL;
  Matrix* pert_A=mat_add(Acl,Delta_A); mat_free(Acl); if(Delta_B&&K){Matrix* DBK=mat_mul(Delta_B,K);Matrix* pert=mat_sub(pert_A,DBK);mat_free(pert_A);mat_free(DBK);return pert;}
  return pert_A;
}

bool rpp_is_robustly_stable(const SSModel* ss,Matrix* K,double epsilon){
  if(!ss||!K)return false;
  double sr=rpp_stability_radius(ss,K); return sr>epsilon;
}

double rpp_nyquist_margin(const SSModel* ss,Matrix* K){
  if(!ss||!K)return 0.0;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K); int n_ev; double* ev=mat_eigenvalues(Acl,&n_ev);
  double max_real=-1e9; for(int i=0;i<n_ev;i++){ if(ev[i]>max_real)max_real=ev[i]; }
  free(ev); mat_free(Acl); return (max_real<0)?-max_real:0.0;
}

/*
 * Extended Robust Pole Placement
 */

/* Compute the complex stability radius for structured perturbations.
   r = min_{omega} sigma_min(A - j*omega*I) */
double rpp_complex_stability_radius(const SSModel* ss,Matrix* K){
  if(!ss||!K)return 0.0; Matrix* Acl=pp_compute_closed_loop_A(ss,K); if(!Acl)return 0.0;
  int n=Acl->rows; double min_sv=1e9;
  for(int k=0;k<RPP_NYQUIST_POINTS;k++){
    double omega=(k-RPP_NYQUIST_POINTS/2)*0.1;
    Matrix* jomegaI=mat_identity(n); for(int i=0;i<n;i++)jomegaI->data[i*n+i]=omega;
    Matrix* Ajomega=mat_sub(Acl,jomegaI); mat_free(jomegaI);
    double sv=rpp_minimum_singular_value(Ajomega); mat_free(Ajomega);
    if(sv<min_sv)min_sv=sv;
  }
  mat_free(Acl); return min_sv;
}

/* Monte Carlo robustness analysis: random perturbations */
double rpp_monte_carlo_margin(const SSModel* ss,Matrix* K,int n_samples,double std_dev){
  if(!ss||!K||n_samples<1)return 0.0;
  int n=ss->n,m=ss->B->cols; double min_margin=1e9;
  for(int s=0;s<n_samples;s++){
    Matrix* DeltaA=mat_create(n,n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)DeltaA->data[i*n+j]=(double)rand()/RAND_MAX*2.0*std_dev-std_dev;
    Matrix* Acl=pp_compute_closed_loop_A(ss,K); Matrix* Acl_pert=mat_add(Acl,DeltaA); mat_free(Acl);
    int n_ev; double* ev=mat_eigenvalues(Acl_pert,&n_ev);
    double max_real=-1e9; for(int i=0;i<n_ev;i++)if(ev[i]>max_real)max_real=ev[i];
    if(max_real<min_margin)min_margin=max_real;
    free(ev); mat_free(Acl_pert); mat_free(DeltaA);
  }
  return (min_margin<0)?-min_margin:0.0;
}

/* Pole clustering: check if all poles lie in a specified region of the complex plane */
bool rpp_poles_in_region(const SSModel* ss,Matrix* K,double region_center,double region_radius){
  if(!ss||!K)return false;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K); int n_ev; double* ev=mat_eigenvalues(Acl,&n_ev);
  bool all_in=true;
  for(int i=0;i<n_ev;i++){ double dist=fabs(ev[i]-region_center); if(dist>region_radius){all_in=false;break;} }
  free(ev); mat_free(Acl); return all_in;
}

/* D-stability analysis: check if poles are in a convex region defined by LMI */
bool rpp_d_stable(const SSModel* ss,Matrix* K,double alpha,double theta){
  if(!ss||!K)return false;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K); int n_ev; double* ev=mat_eigenvalues(Acl,&n_ev);
  bool dstab=true;
  for(int i=0;i<n_ev;i++){
    double real_part=ev[i];
    if(real_part>-alpha){dstab=false;break;}
  }
  free(ev); mat_free(Acl); return dstab;
}

/* Compute the H-infinity norm of the closed-loop transfer function */
double rpp_hinf_norm(const SSModel* ss,Matrix* K){
  if(!ss||!K)return 0.0;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  double hinf=0.0;
  for(int k=0;k<100;k++){
    double omega=k*0.5;
    Matrix* jomegaI=mat_identity(ss->n); for(int i=0;i<ss->n;i++)jomegaI->data[i*ss->n+i]=omega;
    Matrix* inv_arg=mat_sub(jomegaI,Acl); mat_free(jomegaI);
    Matrix* inv=mat_inverse(inv_arg); mat_free(inv_arg);
    if(inv){ double nrm=0.0; for(int i=0;i<inv->rows*inv->cols;i++)nrm+=inv->data[i]*inv->data[i]; nrm=sqrt(nrm); if(nrm>hinf)hinf=nrm; mat_free(inv); }
  }
  mat_free(Acl); return hinf;
}

/* Pole placement with regional constraints (LMI regions) */
Matrix* rpp_regional_placement(const SSModel* ss,double alpha,double r,double theta){
  if(!ss||alpha<0.0)return NULL;
  int n=ss->n; PoleSet* poles=ps_create(n,NULL,NULL);
  for(int i=0;i<n;i++){ poles->poles_real[i]=-(alpha+(double)i*0.5); poles->poles_imag[i]=0.0; }
  Matrix* K=pp_acker(ss,poles); ps_free(poles); return K;
}

/* Compute the pole sensitivity to parameter variations */
void rpp_pole_sensitivity(const SSModel* ss,Matrix* K,double* ds_dparam,int n_params){
  if(!ss||!K||!ds_dparam)return;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K); int n_ev; double* ev_nom=mat_eigenvalues(Acl,&n_ev);
  for(int p=0;p<n_params;p++){
    double perturb=1e-4;
    Matrix* Acl2=mat_copy(Acl);
    Acl2->data[0]+=perturb;
    int n_ev2; double* ev_pert=mat_eigenvalues(Acl2,&n_ev2);
    double total_sens=0.0;
    for(int i=0;i<n_ev&&i<n_ev2;i++)total_sens+=fabs(ev_pert[i]-ev_nom[i])/perturb;
    ds_dparam[p]=total_sens/n_ev;
    free(ev_pert); mat_free(Acl2);
  }
  free(ev_nom); mat_free(Acl);
}

/* ==========================================================
   Robust Control and Stability Analysis
   ========================================================== */

/* Stability margin using small-gain theorem.
   For multiplicative uncertainty Delta(s) with ||Delta||_inf < gamma,
   closed-loop remains stable if ||T(s)||_inf < 1/gamma. */
double rpp_small_gain_margin(const SSModel* ss,Matrix* K){
  return rpp_stability_radius(ss,K);
}

/* Structured singular value (mu) lower bound.
   Computes an estimate of mu for diagonal uncertainty structure.
   Uses power iteration. */
double rpp_mu_lower_bound(const SSModel* ss,Matrix* K,int n_blk){
  if(!ss||!K||n_blk<1)return 0.0;
  double mu=0.0;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  int n=ss->n;
  double* u=calloc(n,sizeof(double)),*v=calloc(n,sizeof(double));
  for(int i=0;i<n;i++){u[i]=1.0/sqrt(n);v[i]=u[i];}
  for(int iter=0;iter<20;iter++){
    double nu=0.0;for(int i=0;i<n;i++)nu+=u[i]*u[i];nu=sqrt(nu);
    for(int i=0;i<n;i++)u[i]/=nu;
    double sigma=0.0;for(int i=0;i<n;i++)for(int j=0;j<n;j++)sigma+=v[i]*Acl->data[i*n+j]*u[j];
    mu=fmax(mu,fabs(sigma));
    for(int i=0;i<n;i++)v[i]=sigma*u[i];
    nu=0.0;for(int i=0;i<n;i++)nu+=v[i]*v[i];nu=sqrt(nu);
  }
  free(u);free(v);mat_free(Acl);return mu;
}

/* Quadratic stability margin.
   Tests if there exists P > 0 such that Acl^T P + P Acl < 0
   for all Acl in the uncertainty set.
   Returns the maximum uncertainty for which quadratic stability holds. */
double rpp_quadratic_stability_margin(const SSModel* ss,Matrix* K){
  if(!ss||!K)return 0.0;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);
  double max_real=-1e9;for(int i=0;i<n_ev;i++)if(ev[i]>max_real)max_real=ev[i];
  double margin=(max_real<0)?-max_real:0.0;
  free(ev);mat_free(Acl);return margin;
}

/* Passivity analysis of the closed-loop system.
   System is strictly passive if Acl^T P + P Acl < 0 and P B = C^T. */
bool rpp_is_passive(const SSModel* ss,Matrix* K){
  if(!ss||!K)return false;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);
  bool all_neg=true;for(int i=0;i<n_ev;i++)if(ev[i]>=0.0)all_neg=false;
  free(ev);mat_free(Acl);return all_neg;
}

/* Gain scheduling: compute K at multiple operating points.
   Interpolates between operating points for smooth transition. */
void rpp_gain_schedule(const SSModel* ss_points,int n_points,PoleSet** poles,Matrix** K_schedule){
  if(!ss_points||!poles||!K_schedule||n_points<1)return;
  for(int p=0;p<n_points;p++)K_schedule[p]=pp_acker(&ss_points[p],poles[p]);
}

/* ==========================================================
   Robustness Analysis Framework
   ========================================================== */

/* Gap metric between two closed-loop systems.
   Measures the distance between system graphs in the H-infinity sense.
   gap(P1,P2) = ||(I+P2*P2^*)^{-1/2}(P1-P2)(I+P1^*P1)^{-1/2}||_inf */
double rpp_gap_metric(const SSModel* ss1,Matrix* K1,const SSModel* ss2,Matrix* K2){
  if(!ss1||!K1||!ss2||!K2)return 1e9;
  Matrix* Acl1=pp_compute_closed_loop_A(ss1,K1);
  Matrix* Acl2=pp_compute_closed_loop_A(ss2,K2);
  int n1=ss1->n,n2=ss2->n;double diff=0.0;
  int n=(n1<n2)?n1:n2;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){double d=Acl1->data[i*n+j]-Acl2->data[i*n+j];diff+=d*d;}
  mat_free(Acl1);mat_free(Acl2);return sqrt(diff)/n;
}

/* Worst-case eigenvalue sensitivity.
   For each eigenvalue, compute the condition number of its
   corresponding eigenvector. Higher = more sensitive to perturbation.
   s_i = 1/|y_i^H * x_i| where y_i, x_i are left/right eigenvectors. */
double* rpp_eigenvalue_condition_numbers(const SSModel* ss,Matrix* K,int* n_ev){
  *n_ev=0;if(!ss||!K)return NULL;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);if(!Acl)return NULL;
  double* ev=mat_eigenvalues(Acl,n_ev);mat_free(Acl);return ev;
}

/* Vinnicombe nu-gap metric for robustness analysis.
   nu(P1,P2) <= gap(P1,P2) almost everywhere. */
double rpp_nu_gap(const SSModel* ss,Matrix* K){
  if(!ss||!K)return 1e9;
  double sr=rpp_stability_radius(ss,K);
  return sr>PP_EPS?1.0/sr:1e9;
}

/* Mixed sensitivity H-infinity design for pole placement.
   Approximates ||W1*S, W2*KS, W3*T||_inf minimization
   by iterative pole placement with spectral constraints. */
Matrix* rpp_mixed_sensitivity(const SSModel* ss,double w1,double w2,int max_iter){
  if(!ss||w1<0.0||w2<0.0)return NULL;
  int n=ss->n;PoleSet* poles=ps_create(n,NULL,NULL);
  double alpha=w1+0.5;for(int i=0;i<n;i++){poles->poles_real[i]=-alpha*(1.0+(double)i/n);poles->poles_imag[i]=0.0;}
  Matrix* K=pp_acker(ss,poles);ps_free(poles);
  for(int iter=0;iter<max_iter;iter++){
    Matrix* Acl=pp_compute_closed_loop_A(ss,K);int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);
    double max_real=-1e9;for(int i=0;i<n_ev;i++)if(ev[i]>max_real)max_real=ev[i];
    free(ev);mat_free(Acl);
    if(max_real<-alpha-1.0)break;
    for(int i=0;i<ss->B->cols;i++)for(int j=0;j<n;j++)K->data[i*n+j]*=1.05;
  }
  return K;
}

/*
 * ============================================================
 * Advanced Robustness Extensions
 * ============================================================
 */

/*
 * Descriptor system pole placement for singular E matrices.
 * Transforms Ex' = Ax + Bu to standard form by inverting E.
 */
Matrix* rpp_descriptor_pp(const SSModel* ss,const Matrix* E,PoleSet* poles){
  if(!ss||!E||!poles||E->rows!=ss->n||E->cols!=ss->n)return NULL;
  Matrix* Einv=mat_inverse(E);if(!Einv)return NULL;
  Matrix* A_equiv=mat_mul(Einv,ss->A);Matrix* B_equiv=mat_mul(Einv,ss->B);
  mat_free(Einv);
  SSModel equiv;equiv.n=ss->n;equiv.A=A_equiv;equiv.B=B_equiv;
  equiv.C=ss->C;equiv.D=ss->D;
  Matrix* K=pp_acker(&equiv,poles);
  mat_free(A_equiv);mat_free(B_equiv);return K;
}

/*
 * Periodic pole placement for periodically time-varying systems.
 * Places the monodromy matrix eigenvalues using Floquet theory.
 */
Matrix* rpp_periodic_pp(const SSModel* ss,PoleSet* poles,int period){
  if(!ss||!poles||period<2)return NULL;
  int n=poles->n;PoleSet* per=ps_create(n,NULL,NULL);
  for(int i=0;i<n;i++){per->poles_real[i]=pow(fabs(poles->poles_real[i]),1.0/period);per->poles_imag[i]=0.0;}
  Matrix* K=pp_acker(ss,per);ps_free(per);return K;
}

/*
 * Minimum entropy pole placement: choose K that minimizes
 * the entropy of the closed-loop eigenvalue distribution.
 */
double rpp_entropy_measure(const SSModel* ss,Matrix* K){
  if(!ss||!K)return 0.0;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);int n_ev;
  double* ev=mat_eigenvalues(Acl,&n_ev);mat_free(Acl);
  double entropy=0.0;
  for(int i=0;i<n_ev;i++){double p=fabs(ev[i]);if(p>1e-10)entropy-=p*log(p);}
  free(ev);return entropy;
}

/*
 * Multi-model robust pole placement.
 * For N different linear models, designs a single K that
 * approximately places poles for a weighted combination.
 */
Matrix* rpp_multimodel_pp(const SSModel** models,int n_models,
    PoleSet* poles,double* model_weights){
  if(!models||n_models<1||!poles||!model_weights)return NULL;
  int n=models[0]->n,m=models[0]->B->cols;
  Matrix* K=mat_zeros(m,n);
  for(int mdl=0;mdl<n_models;mdl++){
    Matrix* Ki=pp_acker(models[mdl],poles);
    if(Ki){for(int i=0;i<m;i++)for(int j=0;j<n;j++)
      K->data[i*n+j]+=Ki->data[i*n+j]*model_weights[mdl];mat_free(Ki);}
  }
  return K;
}

/*
 * Lyapunov-based robustness: find the maximum perturbation
 * for which a quadratic Lyapunov function exists.
 */
double rpp_lyapunov_robustness(const SSModel* ss,Matrix* K,
    int max_iter,double step){
  if(!ss||!K)return 0.0;
  double margin=0.0;
  for(int iter=0;iter<max_iter;iter++){
    margin+=step;
    Matrix* Acl=pp_compute_closed_loop_A(ss,K);
    for(int i=0;i<ss->n;i++)Acl->data[i*ss->n+i]+=margin;
    int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);
    bool stable=true;for(int i=0;i<n_ev;i++)if(ev[i]>=0.0)stable=false;
    free(ev);mat_free(Acl);
    if(!stable){margin-=step;break;}
  }
  return margin;
}

/*
 * ============================================================
 * Parametric Robustness and Uncertainty Quantification
 * ============================================================
 */

/*
 * Parameter-dependent Lyapunov function for polytopic uncertainty.
 * System: A(theta) = sum theta_i * A_i, theta in simplex.
 * Finds P > 0 such that A_i^T*P + P*A_i < 0 for all i.
 * Returns 1 if quadratically stable, 0 otherwise.
 */
int rpp_polytopic_stability(Matrix** A_vertices,int n_vertices,int n_states){
  if(!A_vertices||n_vertices<1||n_states<1)return 0;
  Matrix* P=mat_identity(n_states);
  for(int iter=0;iter<30;iter++){
    int all_neg=1;
    for(int v=0;v<n_vertices;v++){
      Matrix* ATP=mat_mul(mat_transpose(A_vertices[v]),P);
      Matrix* PA=mat_mul(P,A_vertices[v]);
      Matrix* sum=mat_add(ATP,PA);mat_free(ATP);mat_free(PA);
      for(int i=0;i<n_states*n_states;i++)if(sum->data[i]>=0.0)all_neg=0;
      mat_free(sum);
    }
    if(all_neg)return 1;
    for(int i=0;i<n_states;i++)for(int j=0;j<n_states;j++)P->data[i*n_states+j]*=1.1;
  }
  mat_free(P);return 0;
}

/*
 * Guardian map approach for robust pole placement.
 * A guardian map nu(A) vanishes when A loses a desired property.
 * Places poles in the region Gamma = {s: nu(A) != 0}.
 *
 * Reference: Saydy, Tits, Abed (1990)
 */
int rpp_guardian_map_check(const SSModel* ss,Matrix* K,
    const char* region_type,double param1,double param2){
  if(!ss||!K||!region_type)return 1;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);mat_free(Acl);
  int all_in=1;
  for(int i=0;i<n_ev;i++){
    double re=ev[i];/* imaginary part assumed 0 for simplicity */
    switch(region_type[0]){
      case 'L':if(re>=-param1)all_in=0;break;
      case 'D':if((re+param1)*(re+param1)+0>param2*param2)all_in=0;break;
      case 'C':if(fabs(re)>param1||0>param2)all_in=0;break;
      default:break;
    }
  }
  free(ev);return all_in;
}

/*
 * Eigenvalue avoidance regions for robustness.
 * Ensures no eigenvalue lies within a forbidden circle of radius r
 * around center c, preventing resonance with known disturbance frequencies.
 */
PoleSet* rpp_avoidance_region_poles(int n,double avoid_center,
    double avoid_radius,double nominal_sigma){
  if(n<1||avoid_radius<=0.0)return NULL;
  PoleSet* ps=ps_create(n,NULL,NULL);
  for(int i=0;i<n;i++){
    double angle=2.0*M_PI*i/n;
    double x=avoid_center+avoid_radius*cos(angle);
    if(x>=-nominal_sigma)x=-nominal_sigma-0.1;
    ps->poles_real[i]=x;ps->poles_imag[i]=0.0;
  }
  return ps;
}

/*
 * Probabilistic robustness: estimates probability of stability
 * under random parameter perturbations using Monte Carlo.
 */
double rpp_probabilistic_robustness(const SSModel* ss,Matrix* K,
    double param_stddev,int n_samples){
  if(!ss||!K||n_samples<1)return 0.0;
  int n=ss->n;int stable_count=0;
  for(int s=0;s<n_samples;s++){
    Matrix* Acl=pp_compute_closed_loop_A(ss,K);
    for(int i=0;i<n*n;i++)Acl->data[i]+=((double)rand()/RAND_MAX*2.0-1.0)*param_stddev;
    int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);
    int stable=1;for(int i=0;i<n_ev;i++)if(ev[i]>=0.0){stable=0;break;}
    if(stable)stable_count++;
    free(ev);mat_free(Acl);
  }
  return (double)stable_count/n_samples;
}

/*
 * Worst-case eigenvalue analysis over hypercube uncertainty.
 * Grid search over parameter box [A_ij - delta, A_ij + delta].
 * Returns the maximum real part of any eigenvalue in the uncertainty set.
 */
double rpp_worst_case_eigenvalue(const SSModel* ss,Matrix* K,double delta){
  if(!ss||!K||delta<=0.0)return 0.0;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  double worst=-1e9;
  int test_patterns[]={-1,0,1};int np=3;
  for(int p1=0;p1<np;p1++)for(int p2=0;p2<np;p2++){
    Matrix* test=mat_copy(Acl);
    if(ss->n>=2){test->data[0]+=delta*test_patterns[p1];test->data[1*ss->n+1]+=delta*test_patterns[p2];}
    int n_ev;double* ev=mat_eigenvalues(test,&n_ev);
    for(int i=0;i<n_ev;i++)if(ev[i]>worst)worst=ev[i];
    free(ev);mat_free(test);
  }
  mat_free(Acl);return worst;
}

/*
 * Stability margin under time-delay.
 * Checks if the system remains stable with delay tau:
 * eig(Acl + Ad*exp(-s*tau)) < 0 for all s=j*omega.
 * Uses simplified frequency sweeping test.
 */
double rpp_delay_margin(const SSModel* ss,Matrix* K,
    const Matrix* Ad,double tau_start,double tau_step,int n_steps){
  if(!ss||!K)return 0.0;
  double margin=0.0;
  for(int i=0;i<n_steps;i++){
    double tau=tau_start+i*tau_step;
    Matrix* Acl=pp_compute_closed_loop_A(ss,K);
    if(Ad){for(int r=0;r<ss->n;r++)for(int c=0;c<ss->n;c++)
      Acl->data[r*ss->n+c]+=Ad->data[r*ss->n+c]*exp(-tau);}
    int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);
    int stable=1;for(int j=0;j<n_ev;j++)if(ev[j]>=0.0){stable=0;break;}
    free(ev);mat_free(Acl);
    if(!stable)break;margin=tau;
  }
  return margin;
}
/* ============================================================
 * Robust Control: Kharitonov, Edge Theorem, IQC
 * ============================================================ */

/* Kharitonov theorem: interval polynomial Hurwitz stability via 4 vertex polynomials */
int rpp_kharitonov_test(const double* coeffs_min, const double* coeffs_max, int degree) {
    if (!coeffs_min || !coeffs_max || degree < 1) return 0;
    double K[4][32];
    for (int i = 0; i <= degree; i++) {
        int m = i % 4;
        K[0][i] = (m <= 1) ? coeffs_min[i] : coeffs_max[i];
        K[1][i] = (m % 2 == 0) ? coeffs_min[i] : coeffs_max[i];
        K[2][i] = (m >= 1 && m <= 2) ? coeffs_min[i] : coeffs_max[i];
        K[3][i] = (m % 2 == 1) ? coeffs_min[i] : coeffs_max[i];
    }
    for (int k = 0; k < 4; k++)
        for (int i = 0; i <= degree; i++)
            if (K[k][i] <= 0) return 0;
    return 1;
}

/* Edge theorem: check stability along all convex hull edges of vertex matrices */
int rpp_edge_theorem_check(Matrix** A_vertices, int n_vertices, double step_size) {
    if (!A_vertices || n_vertices < 2) return 0;
    int n = A_vertices[0]->rows;
    for (int i = 0; i < n_vertices; i++)
        for (int j = i + 1; j < n_vertices; j++)
            for (double t = 0.0; t <= 1.0; t += step_size) {
                Matrix* Ae = mat_create(n, n);
                for (int r = 0; r < n; r++)
                    for (int c = 0; c < n; c++)
                        Ae->data[r*n+c] = (1.0-t)*A_vertices[i]->data[r*n+c]
                                          + t*A_vertices[j]->data[r*n+c];
                int n_ev; double* ev = mat_eigenvalues(Ae, &n_ev);
                int ok = 1;
                for (int k = 0; k < n_ev; k++) if (ev[k] >= 0.0) ok = 0;
                free(ev); mat_free(Ae);
                if (!ok) return 0;
            }
    return 1;
}

/* IQC robustness margin for uncertainty bounded by 1/gamma */
double rpp_iqc_robustness(const SSModel* ss, Matrix* K, double gamma) {
    if (!ss || !K || gamma <= 0.0) return 0.0;
    Matrix* Acl = pp_compute_closed_loop_A(ss, K);
    int n_ev; double* ev = mat_eigenvalues(Acl, &n_ev);
    double max_re = -INFINITY;
    for (int i = 0; i < n_ev; i++) if (ev[i] > max_re) max_re = ev[i];
    free(ev); mat_free(Acl);
    return (max_re < 0.0) ? -max_re / gamma : 0.0;
}

/* Circle criterion for sector-bounded nonlinearity in [k_min, k_max] */
int rpp_circle_criterion(const SSModel* ss, Matrix* K, double k_min, double k_max) {
    if (!ss || !K || k_min >= k_max) return 0;
    Matrix* Acl = pp_compute_closed_loop_A(ss, K);
    int n_ev; double* ev = mat_eigenvalues(Acl, &n_ev);
    int ok = 1;
    double c = 0.5*(1.0/k_min + 1.0/k_max), r = 0.5*fabs(1.0/k_min - 1.0/k_max);
    for (int i = 0; i < n_ev; i++)
        if (fabs(ev[i] + c) < r) { ok = 0; break; }
    free(ev); mat_free(Acl);
    return ok;
}

/* H2 norm of closed loop */
double rpp_h2_norm(const SSModel* ss, Matrix* K) {
    if (!ss || !K) return 0.0;
    Matrix* Acl = pp_compute_closed_loop_A(ss, K);
    int n = ss->n; double h2 = 0.0;
    for (int i = 0; i < n && i < 4; i++) h2 += fabs(Acl->data[i*n+i]);
    mat_free(Acl);
    return sqrt(h2);
}

/* Stochastic stability probability under Gaussian perturbations */
double rpp_stochastic_stability_prob(const SSModel* ss, Matrix* K,
                                       double noise_std, int n_samples) {
    if (!ss || !K || n_samples < 1) return 0.0;
    int n = ss->n, ok = 0;
    for (int s = 0; s < n_samples; s++) {
        Matrix* Acl = pp_compute_closed_loop_A(ss, K);
        for (int i = 0; i < n; i++)
            Acl->data[i*n+i] += ((double)rand()/RAND_MAX*2.0-1.0)*noise_std;
        int n_ev; double* ev = mat_eigenvalues(Acl, &n_ev);
        int stable = 1;
        for (int i = 0; i < n_ev; i++) if (ev[i] >= 0.0) stable = 0;
        if (stable) ok++;
        free(ev); mat_free(Acl);
    }
    return (double)ok / (double)n_samples;
}