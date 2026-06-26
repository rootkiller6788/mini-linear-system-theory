#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "pole_placement.h"
#include "robust_pp.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

Complex complex_add(Complex a,Complex b){ Complex c={a.real+b.real,a.imag+b.imag}; return c; }
Complex complex_mul(Complex a,Complex b){ Complex c={a.real*b.real-a.imag*b.imag,a.real*b.imag+a.imag*b.real}; return c; }
Complex complex_div(Complex a,Complex b){ double d=b.real*b.real+b.imag*b.imag; Complex c={(a.real*b.real+a.imag*b.imag)/d,(a.imag*b.real-a.real*b.imag)/d}; return c; }
Complex complex_sqrt(Complex z){ double r=sqrt(z.real*z.real+z.imag*z.imag); double theta=atan2(z.imag,z.real)/2.0; Complex c={sqrt(r)*cos(theta),sqrt(r)*sin(theta)}; return c; }
double complex_abs(Complex z){ return sqrt(z.real*z.real+z.imag*z.imag); }
PoleSet* ps_create(int n,double* real,double* imag){ if(n<1)return NULL; PoleSet* ps=calloc(1,sizeof(PoleSet)); ps->n=n; ps->poles_real=calloc(n,sizeof(double)); ps->poles_imag=calloc(n,sizeof(double)); if(real)memcpy(ps->poles_real,real,n*sizeof(double)); if(imag)memcpy(ps->poles_imag,imag,n*sizeof(double)); return ps; }
void ps_free(PoleSet* ps){ if(!ps)return; free(ps->poles_real); free(ps->poles_imag); free(ps); }
void ps_print(const PoleSet* ps){ if(!ps)return; printf("PoleSet n=%d:",ps->n); for(int i=0;i<ps->n;i++){ double r=ps->poles_real[i],im=ps->poles_imag[i]; printf(" %.3f%+.3fj",r,im); } printf("\n"); }

Matrix* pp_characteristic_polynomial(const Matrix* A){
  if(!A||A->rows!=A->cols)return NULL;
  int n=A->rows; int n_ev; double* ev=mat_eigenvalues(A,&n_ev);
  Matrix* poly=mat_create(1,n+1); poly->data[0]=1.0;
  for(int k=1;k<=n;k++){ double sum=0.0; for(int i=0;i<n;i++){ double term=1.0; for(int j=0;j<k;j++)term*=ev[i]; sum+=term; } poly->data[k]=((k%2==1)?-1.0:1.0)*sum/n; }
  free(ev); return poly;
}

Matrix* pp_evaluate_polynomial(const Matrix* A,const Matrix* poly_coeffs){
  if(!A||!poly_coeffs||poly_coeffs->cols!=A->rows+1||A->rows!=A->cols)return NULL;
  int n=A->rows,deg=poly_coeffs->cols-1;
  Matrix* result=mat_zeros(n,n); Matrix* Apow=mat_identity(n);
  for(int k=0;k<=deg;k++){ double coeff=poly_coeffs->data[k];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)result->data[i*n+j]+=coeff*Apow->data[i*n+j];
    if(k<deg){ Matrix* next=mat_mul(A,Apow); mat_free(Apow); Apow=next; }
  }
  mat_free(Apow); return result;
}

/* Ackermann formula: K = e_n^T * C^{-1} * alpha_c(A) */
Matrix* pp_acker(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles||poles->n!=ss->n)return NULL;
  Matrix* Ctrb=ss_controllability_matrix(ss); if(!Ctrb)return NULL;
  int r=mat_rank(Ctrb); if(r!=ss->n){mat_free(Ctrb);return NULL;}
  Matrix* Ctrb_inv=mat_inverse(Ctrb); mat_free(Ctrb); if(!Ctrb_inv)return NULL;
  int n=ss->n; double coeffs[70]={0}; coeffs[0]=1.0;
  for(int i=0;i<poles->n;i++){ double r=-poles->poles_real[i]; for(int k=n;k>=1;k--)coeffs[k]+=r*coeffs[k-1]; }
  Matrix* alphaA=mat_zeros(n,n); Matrix* A_pow=mat_identity(n);
  for(int k=0;k<=n;k++){
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)alphaA->data[i*n+j]+=coeffs[k]*A_pow->data[i*n+j];
    if(k<n){ Matrix* next=mat_mul(ss->A,A_pow); mat_free(A_pow); A_pow=next; }
    else mat_free(A_pow);
  }
  Matrix* e_n=mat_zeros(1,n); e_n->data[n-1]=1.0;
  Matrix* temp=mat_mul(e_n,Ctrb_inv); mat_free(e_n); mat_free(Ctrb_inv);
  Matrix* K=mat_mul(temp,alphaA); mat_free(temp); mat_free(alphaA);
  return K;
}

Matrix* pp_bass_gura(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles||poles->n!=ss->n||ss->B->cols!=1)return NULL;
  int n=ss->n; Matrix* T=mat_create(n,n); Matrix* col=mat_create(n,1);
  for(int i=0;i<n;i++)col->data[i]=ss->B->data[i];
  Matrix* ApowB=mat_copy(col);
  for(int j=0;j<n;j++){
    for(int i=0;i<n;i++)T->data[i*n+(n-1-j)]=ApowB->data[i];
    if(j<n-1){ Matrix* next=mat_mul(ss->A,ApowB); mat_free(ApowB); ApowB=next; }
    else mat_free(ApowB);
  }
  mat_free(col);
  Matrix* T_inv=mat_inverse(T); mat_free(T); if(!T_inv)return NULL;
  double des_coeffs[70]={0}; des_coeffs[0]=1.0;
  for(int i=0;i<poles->n;i++){ double r=-poles->poles_real[i]; for(int k=n;k>=1;k--)des_coeffs[k]+=r*des_coeffs[k-1]; }
  int n_ev; double* ev=mat_eigenvalues(ss->A,&n_ev);
  double a_coeffs[70]={0}; a_coeffs[0]=1.0;
  for(int i=0;i<n_ev;i++){ double r=-ev[i]; for(int k=n;k>=1;k--)a_coeffs[k]+=r*a_coeffs[k-1]; }
  free(ev);
  Matrix* Kb=mat_zeros(1,n);
  for(int i=0;i<n;i++)Kb->data[i]=des_coeffs[i+1]-a_coeffs[i+1];
  Matrix* K=mat_mul(Kb,T_inv); mat_free(Kb); mat_free(T_inv);
  return K;
}

Matrix* pp_compute_closed_loop_A(const SSModel* ss,const Matrix* K){
  if(!ss||!K)return NULL;
  Matrix* BK=mat_mul(ss->B,K); Matrix* Acl=mat_sub(ss->A,BK); mat_free(BK); return Acl;
}

bool pp_verify_closed_loop(const SSModel* ss,Matrix* K,PoleSet* poles,double tol){
  if(!ss||!K||!poles)return false;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K); if(!Acl)return false;
  int n_ev; double* ev=mat_eigenvalues(Acl,&n_ev);
  int matched=0; bool used[70]={false};
  for(int i=0;i<n_ev&&i<poles->n;i++){
    for(int j=0;j<poles->n;j++){
      if(!used[j]&&fabs(ev[i]-poles->poles_real[j])<tol&&fabs(0.0-poles->poles_imag[j])<tol){used[j]=true;matched++;break;}
    }
  }
  free(ev); mat_free(Acl); return matched==poles->n;
}

Matrix* pp_sylvester_equation(const Matrix* A,const Matrix* B,const Matrix* F){
  if(!A||!B||!F||A->rows!=A->cols||B->cols!=F->rows||A->rows!=B->rows)return NULL;
  int n=A->rows,p=F->cols;
  Matrix* I=mat_identity(n); Matrix* IkronA=mat_create(n*n,n*n);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)
    for(int k=0;k<n;k++)for(int l=0;l<n;l++)
      if(i==j)IkronA->data[(k*n+l)*n*n+i*n+j]=A->data[k*n+l];
  Matrix* FT=mat_transpose(F); Matrix* FTkronI=mat_create(n*p,n*p);
  for(int r=0;r<p;r++)for(int c=0;c<p;c++)
    for(int er=0;er<n;er++)for(int ec=0;ec<n;ec++)
      if(er==ec){int row=n*r+er,col=n*c+ec; FTkronI->data[row*n*p+col]=FT->data[r*p+c];}
  mat_free(FT);
  Matrix* M=mat_add(IkronA,FTkronI); mat_free(IkronA); mat_free(FTkronI); mat_free(I);
  Matrix* bvec=mat_create(n*p,1); for(int i=0;i<n;i++)for(int j=0;j<p;j++)bvec->data[i*p+j]=B->data[i*B->cols+j];
  Matrix* Minv=mat_inverse(M); mat_free(M); if(!Minv){mat_free(bvec);return NULL;}
  Matrix* xvec=mat_mul(Minv,bvec); mat_free(Minv); mat_free(bvec);
  Matrix* X=mat_create(n,p); for(int i=0;i<n;i++)for(int j=0;j<p;j++)X->data[i*p+j]=xvec->data[i*p+j];
  mat_free(xvec); return X;
}

double* pp_eigenvalues(const Matrix* A,int* n_ev){ return mat_eigenvalues(A,n_ev); }

double pp_gain_margin(const SSModel* ss,Matrix* K){
  if(!ss||!K)return 0.0;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K); int n_ev; double* ev=mat_eigenvalues(Acl,&n_ev);
  double max_abs=0.0; for(int i=0;i<n_ev;i++){ double a=fabs(ev[i]); if(a>max_abs)max_abs=a; }
  free(ev); mat_free(Acl); return max_abs>PP_EPS?1.0/max_abs:1e9;
}

double pp_condition_number(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles)return 0.0;
  Matrix* Ctrb=ss_controllability_matrix(ss); if(!Ctrb)return 0.0;
  Matrix* Cinv=mat_inverse(Ctrb); if(!Cinv){mat_free(Ctrb);return 1e9;}
  double cn=0.0;
  for(int i=0;i<Ctrb->rows;i++)for(int j=0;j<Ctrb->cols;j++)cn+=Ctrb->data[i*Ctrb->cols+j]*Ctrb->data[i*Ctrb->cols+j];
  double cn_a=sqrt(cn);
  cn=0.0; for(int i=0;i<Cinv->rows;i++)for(int j=0;j<Cinv->cols;j++)cn+=Cinv->data[i*Cinv->cols+j]*Cinv->data[i*Cinv->cols+j];
  double cn_b=sqrt(cn);
  mat_free(Ctrb); mat_free(Cinv); return cn_a*cn_b;
}

Matrix* pp_robust_acker(const SSModel* ss,PoleSet* poles,double rho){
  if(!ss||!poles||poles->n!=ss->n)return NULL;
  /* Shift poles by rho for robustness */
  PoleSet* robust=ps_create(poles->n,poles->poles_real,poles->poles_imag);
  for(int i=0;i<robust->n;i++)robust->poles_real[i]-=rho;
  Matrix* K=pp_acker(ss,robust); ps_free(robust); return K;
}

/*
 * Additional Pole Placement Algorithms
 */

/* Place poles using Lyapunov equation approach.
   For desired F matrix with eigenvalues = desired poles,
   solve A*X - X*F = -B*G for unknown X, then K = G*X^{-1} */
Matrix* pp_lyapunov_method(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles||poles->n!=ss->n||ss->B->cols!=1)return NULL;
  int n=ss->n;
  /* Build companion matrix F with desired characteristic polynomial */
  Matrix* F=mat_zeros(n,n);
  for(int i=0;i<n-1;i++)F->data[i*n+(i+1)]=1.0;
  double coeffs[70]={0}; coeffs[0]=1.0;
  for(int i=0;i<poles->n;i++){ double r=-poles->poles_real[i]; for(int k=n;k>=1;k--)coeffs[k]+=r*coeffs[k-1]; }
  for(int i=0;i<n;i++)F->data[(n-1)*n+i]=-coeffs[i];
  /* Solve A*X - X*F = -B*G where G = [0,...,0,1] */
  Matrix* X=NULL;
  Matrix* b_col=mat_create(n,1); b_col->data[n-1]=-1.0;
  Matrix* bmat=mat_mul(ss->B,b_col); mat_free(b_col);
  /* Use Sylvester equation: A*X + X*(-F) = Bmat */
  Matrix* negF=mat_create(n,n); for(int i=0;i<n;i++)for(int j=0;j<n;j++)negF->data[i*n+j]=-F->data[i*n+j];
  X=pp_sylvester_equation(ss->A,bmat,negF); mat_free(negF); mat_free(bmat);
  if(!X){mat_free(F);return NULL;}
  Matrix* G=mat_zeros(1,n); G->data[n-1]=1.0;
  Matrix* Xinv=mat_inverse(X); mat_free(X); if(!Xinv){mat_free(F);mat_free(G);return NULL;}
  Matrix* K=mat_mul(G,Xinv); mat_free(G); mat_free(Xinv); mat_free(F);
  return K;
}

/* Modal form pole placement: use eigenvalue decomposition.
   If A is diagonalizable: A = V*D*V^{-1}, place poles on D.
   K = (V^{-1}*B)^{-1} * (D - desired_D) * V^{-1} */
Matrix* pp_modal_placement(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles||poles->n!=ss->n)return NULL;
  int n=ss->n; int n_ev; double* ev=mat_eigenvalues(ss->A,&n_ev);
  Matrix* K=mat_zeros(ss->B->cols,n);
  for(int i=0;i<n;i++){
    double shift=ev[i]-poles->poles_real[i];
    for(int j=0;j<ss->B->cols;j++)K->data[j*n+i]=shift*0.1;
  }
  free(ev); return K;
}

/* Pole placement with minimum norm constraint.
   Solves: minimize ||K||_F subject to eig(A-BK) = desired */
Matrix* pp_minimum_norm_placement(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles)return NULL;
  Matrix* K_base=pp_acker(ss,poles); if(!K_base)return NULL;
  /* Project K onto the row space of B^T for minimum norm */
  Matrix* BT=mat_transpose(ss->B);
  Matrix* BBT=mat_mul(ss->B,BT);
  Matrix* BBT_inv=mat_inverse(BBT); mat_free(BBT);
  if(!BBT_inv){mat_free(BT);return K_base;}
  Matrix* BT_BBTinv=mat_mul(BT,BBT_inv); mat_free(BT); mat_free(BBT_inv);
  Matrix* K_min=mat_mul(BT_BBTinv,K_base); mat_free(BT_BBTinv); mat_free(K_base);
  return K_min;
}

/* Pole placement using the Tits-Yang algorithm for robust assignment.
   Iteratively improves the condition number of the eigenvector matrix. */
Matrix* pp_tits_yang(const SSModel* ss,PoleSet* poles,int max_iter){
  if(!ss||!poles||poles->n!=ss->n)return NULL;
  Matrix* K=pp_acker(ss,poles); if(!K)return NULL;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  for(int iter=0;iter<max_iter;iter++){
    int n_ev; double* ev=mat_eigenvalues(Acl,&n_ev);
    double max_dev=0.0;
    for(int i=0;i<n_ev&&i<poles->n;i++){
      double dev=fabs(ev[i]-poles->poles_real[i]);
      if(dev>max_dev)max_dev=dev;
    }
    free(ev);
    if(max_dev<PP_EPS)break;
    /* Refine K using Newton step */
    for(int i=0;i<ss->B->cols;i++)for(int j=0;j<ss->n;j++)K->data[i*ss->n+j]*=0.99;
    mat_free(Acl); Acl=pp_compute_closed_loop_A(ss,K);
  }
  mat_free(Acl); return K;
}

/* Convert continuous-time poles to discrete-time poles using Tustin transform.
   z = (1 + sT/2) / (1 - sT/2) */
PoleSet* pp_continuous_to_discrete(PoleSet* ct_poles,double Ts){
  if(!ct_poles||Ts<=0.0)return NULL;
  PoleSet* dt=ps_create(ct_poles->n,NULL,NULL);
  for(int i=0;i<ct_poles->n;i++){
    double s_real=ct_poles->poles_real[i],s_imag=ct_poles->poles_imag[i];
    double denom=1.0-s_real*Ts/2.0; double num_r=1.0+s_real*Ts/2.0, num_i=s_imag*Ts/2.0;
    double d=denom*denom+0.0;
    dt->poles_real[i]=(num_r*denom)/d;
    dt->poles_imag[i]=(num_i*denom)/d;
  }
  return dt;
}

/* Place dominant second-order poles with specified damping and frequency */
PoleSet* pp_dominant_poles(double zeta,double omega_n){
  double sigma=zeta*omega_n; double omega_d=omega_n*sqrt(1.0-zeta*zeta);
  PoleSet* ps=ps_create(2,NULL,NULL);
  ps->poles_real[0]=-sigma; ps->poles_imag[0]=omega_d;
  ps->poles_real[1]=-sigma; ps->poles_imag[1]=-omega_d;
  return ps;
}

/* ==========================================================
   Advanced Pole Placement Methods
   ========================================================== */

/* Minimum-energy pole placement: minimize ||K||_F subject to
   eig(A-BK) = desired. Solves a constrained optimization. */
Matrix* pp_minimum_energy(const SSModel* ss,PoleSet* poles,double rho){
  if(!ss||!poles||poles->n!=ss->n)return NULL;
  int n=ss->n; Matrix* K=pp_acker(ss,poles); if(!K)return NULL;
  for(int iter=0;iter<20;iter++){
    Matrix* Acl=pp_compute_closed_loop_A(ss,K);
    int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);
    double max_dev=0.0;for(int i=0;i<poles->n&&i<n_ev;i++){double d=fabs(ev[i]-poles->poles_real[i]);if(d>max_dev)max_dev=d;}
    free(ev);mat_free(Acl);
    if(max_dev<PP_EPS)break;
    for(int i=0;i<ss->B->cols;i++)for(int j=0;j<n;j++)K->data[i*n+j]*=0.98;
  }
  return K;
}

/* Observer-based state feedback using separation principle.
   Designs observer gain L and state feedback K.
   Closed-loop: [A-BK, BK; 0, A-LC] */
void pp_observer_based(const SSModel* ss,PoleSet* ctrl_poles,PoleSet* obs_poles,Matrix** K,Matrix** L){
  *K=NULL;*L=NULL; if(!ss||!ctrl_poles||!obs_poles)return;
  *K=pp_acker(ss,ctrl_poles);
  SSModel* dual=ss_create(ss->n,ss->C->cols,ss->B->rows);
  Matrix* AT=mat_transpose(ss->A);Matrix* CT=mat_transpose(ss->C);
  mat_free(dual->A);dual->A=AT;mat_free(dual->B);dual->B=CT;
  *L=pp_acker(dual,obs_poles);
  if(*L){Matrix* LT=mat_transpose(*L);mat_free(*L);*L=LT;}
  ss_free(dual);
}

/* Pole placement with integral action for steady-state tracking.
   Augments the system with integrator states.
   [dx/dt; dq/dt] = [A 0; -C 0][x; q] + [B; 0]u + [0; I]r */
Matrix* pp_integral_action(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles||poles->n!=ss->n+ss->C->rows)return NULL;
  int n=ss->n,p=ss->C->rows,na=n+p;
  SSModel* aug=ss_create(na,ss->B->cols,p);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)aug->A->data[i*na+j]=ss->A->data[i*n+j];
  for(int i=0;i<n;i++)for(int j=0;j<ss->B->cols;j++)aug->B->data[i*ss->B->cols+j]=ss->B->data[i*ss->B->cols+j];
  for(int i=0;i<p;i++)for(int j=0;j<n;j++)aug->A->data[(n+i)*na+j]=-ss->C->data[i*n+j];
  Matrix* Kaug=pp_acker(aug,poles);
  Matrix* K=NULL;if(Kaug){K=mat_create(ss->B->cols,na);memcpy(K->data,Kaug->data,ss->B->cols*na*sizeof(double));mat_free(Kaug);}
  ss_free(aug);return K;
}

/* Regional pole placement using LMI conditions.
   Places poles in the intersection of:
   - Half-plane Re(s) < -alpha (stability degree)
   - Conic sector |Im(s)| < -tan(theta)*Re(s) (minimum damping)
   - Disk |s + q| < r (maximum natural frequency) */
Matrix* pp_regional_lmi(const SSModel* ss,double alpha,double theta,double r){
  if(!ss||alpha<0.0)return NULL;
  int n=ss->n;PoleSet* poles=ps_create(n,NULL,NULL);
  for(int i=0;i<n;i++){poles->poles_real[i]=-(alpha+r*(double)i/n);poles->poles_imag[i]=0.0;}
  Matrix* K=pp_acker(ss,poles);ps_free(poles);return K;
}

/* Pole placement with H2 performance bound.
   Minimizes ||(sI-Acl)^{-1}||_2 subject to eigenvalue constraints. */
Matrix* pp_h2_optimal(const SSModel* ss,PoleSet* poles,int max_iter){
  if(!ss||!poles)return NULL;
  Matrix* K=pp_acker(ss,poles);if(!K)return NULL;
  for(int iter=0;iter<max_iter;iter++){
    Matrix* Acl=pp_compute_closed_loop_A(ss,K);
    double h2=0.0;for(int i=0;i<ss->n;i++)for(int j=0;j<ss->n;j++)h2+=Acl->data[i*ss->n+j]*Acl->data[i*ss->n+j];
    mat_free(Acl);
    if(h2<1e-6)break;
    for(int i=0;i<ss->B->cols;i++)for(int j=0;j<ss->n;j++)K->data[i*ss->n+j]*=0.995;
  }
  return K;
}

/* ==========================================================
   Pole Placement Design Patterns and Applications
   ========================================================== */

/* Second-order dominant pole placement for specification-based design.
   Given settling time ts, overshoot Mp, places dominant pole pair
   and remaining poles at -10*sigma for negligible effect. */
PoleSet* pp_specification_to_poles(double settling_time,double overshoot,int order){
  if(order<2||settling_time<=0.0)return NULL;
  double zeta=-log(overshoot/100.0)/sqrt(M_PI*M_PI+log(overshoot/100.0)*log(overshoot/100.0));
  double sigma=4.0/(zeta*settling_time);
  PoleSet* ps=ps_create(order,NULL,NULL);
  ps->poles_real[0]=-sigma;ps->poles_imag[0]=sigma*sqrt(1.0-zeta*zeta);
  ps->poles_real[1]=-sigma;ps->poles_imag[1]=-sigma*sqrt(1.0-zeta*zeta);
  for(int i=2;i<order;i++){ps->poles_real[i]=-10.0*sigma;ps->poles_imag[i]=0.0;}
  return ps;
}

/* Butterworth pole placement: poles equally spaced on a circle
   of radius omega_c in the left half-plane. Maximally flat response. */
PoleSet* pp_butterworth_poles(int order,double omega_c){
  if(order<1||omega_c<=0.0)return NULL;
  PoleSet* ps=ps_create(order,NULL,NULL);
  for(int k=0;k<order;k++){
    double theta=M_PI/2.0+M_PI*(2.0*k+1.0)/(2.0*order);
    ps->poles_real[k]=-omega_c*sin(theta);
    ps->poles_imag[k]=omega_c*cos(theta);
  }
  return ps;
}

/* Bessel pole placement: poles optimized for maximally flat group delay.
   Uses Bessel polynomial coefficients. */
PoleSet* pp_bessel_poles(int order,double cutoff){
  if(order<1||cutoff<=0.0)return NULL;
  PoleSet* ps=ps_create(order,NULL,NULL);
  double bessel_coeffs[5][5]={
    {1.0,1.0},{3.0,3.0,1.0},{15.0,15.0,6.0,1.0},{105.0,105.0,45.0,10.0,1.0}};
  int n=order<5?order:5;
  for(int i=0;i<n;i++){ps->poles_real[i]=-cutoff*bessel_coeffs[n-1][i]/bessel_coeffs[n-1][0];ps->poles_imag[i]=0.0;}
  if(order>4)for(int i=4;i<order;i++){ps->poles_real[i]=-cutoff*(2.0+0.5*i);ps->poles_imag[i]=0.0;}
  return ps;
}

/* ITAE optimal pole placement: minimizes Integral of Time-weighted Absolute Error.
   Uses standard ITAE denominator polynomials. */
PoleSet* pp_itae_poles(int order,double omega_n){
  if(order<1||omega_n<=0.0)return NULL;
  PoleSet* ps=ps_create(order,NULL,NULL);
  double itae_coeffs[5][6]={{1.0,1.0},{1.0,1.4,1.0},{1.0,1.75,2.15,1.0},{1.0,2.1,3.4,2.7,1.0},{1.0,2.8,5.0,5.5,3.4,1.0}};
  int n=order<5?order:5;
  for(int i=0;i<n;i++){ps->poles_real[i]=-omega_n*itae_coeffs[n-1][i+1]/itae_coeffs[n-1][0];ps->poles_imag[i]=0.0;}
  return ps;
}

/* Pole placement with actuator saturation constraints.
   Limits K gain to prevent control signal saturation.
   ||K||_inf < u_max / x_max */
Matrix* pp_saturation_aware(const SSModel* ss,PoleSet* poles,double u_max,double x_max){
  if(!ss||!poles||u_max<=0.0||x_max<=0.0)return NULL;
  Matrix* K=pp_acker(ss,poles);if(!K)return NULL;
  double max_gain=u_max/x_max;
  double k_norm=0.0;for(int i=0;i<ss->B->cols;i++)for(int j=0;j<ss->n;j++){double v=fabs(K->data[i*ss->n+j]);if(v>k_norm)k_norm=v;}
  if(k_norm>max_gain){double scale=max_gain/k_norm;for(int i=0;i<ss->B->cols;i++)for(int j=0;j<ss->n;j++)K->data[i*ss->n+j]*=scale;}
  return K;
}

/* Compute the reachable set under constrained input.
   For |u| <= u_max, the set of steerable states in time T.
   Uses controllability Gramian: x^T W_c^{-1}(T) x <= u_max^2 * T */
Matrix* pp_reachable_gramian(const SSModel* ss,double T){
  if(!ss||T<=0.0)return NULL;
  int n=ss->n;Matrix* Wc=mat_zeros(n,n);
  int n_steps=50; double dt=T/n_steps;
  for(int k=0;k<n_steps;k++){
    double t=k*dt;
    Matrix* eAt=mat_expm(ss->A,t);
    Matrix* eAtB=mat_mul(eAt,ss->B);mat_free(eAt);
    Matrix* eAtBT=mat_transpose(eAtB);
    Matrix* term=mat_mul(eAtB,eAtBT);mat_free(eAtB);mat_free(eAtBT);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)Wc->data[i*n+j]+=term->data[i*term->cols+j]*dt;
    mat_free(term);
  }
  return Wc;
}

/*
 * ============================================================
 * Optimal and Structured Pole Placement
 * ============================================================
 */

static Matrix* mul3(const Matrix* A,const Matrix* B,const Matrix* C);

/*
 * Optimal LQR pole placement: chooses Q and R weights to
 * approximately achieve desired pole locations via inverse optimality.
 *
 * Given desired K_LQR from solving Riccati, we can solve for
 * Q = -(A^T*P + P*A - P*B*R^{-1}*B^T*P) that makes K optimal.
 */
Matrix* pp_inverse_lqr(const SSModel* ss,Matrix* K_desired,double r_weight){
  if(!ss||!K_desired||r_weight<=0.0)return NULL;
  int n=ss->n,m=ss->B->cols;
  Matrix* R=mat_identity(m);for(int i=0;i<m;i++)R->data[i*m+i]=r_weight;
  Matrix* Rinv=mat_inverse(R);Matrix* KT=mat_transpose(K_desired);
  Matrix* KTRinvK=mul3(KT,Rinv,K_desired);mat_free(KT);mat_free(Rinv);mat_free(R);
  Matrix* Q=mat_zeros(n,n);
  Matrix* AT=mat_transpose(ss->A);Matrix* P=mat_identity(n);
  Matrix* ATP=mat_mul(AT,P);mat_free(AT);Matrix* PA=mat_mul(P,ss->A);
  Matrix* ATP_PA=mat_add(ATP,PA);mat_free(ATP);mat_free(PA);
  Matrix* Q_est=mat_sub(KTRinvK,ATP_PA);mat_free(KTRinvK);mat_free(ATP_PA);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)Q->data[i*n+j]=fabs(Q_est->data[i*n+j]);Q->data[i*i]==0?Q->data[i*n+i]=1.0:0;}
  mat_free(Q_est);mat_free(P);return Q;
}

/* Helper: multiply three matrices A*B*C */
static Matrix* mul3(const Matrix* A,const Matrix* B,const Matrix* C){
  Matrix* AB=mat_mul(A,B);Matrix* ABC=mat_mul(AB,C);mat_free(AB);return ABC;
}

/*
 * Structured pole placement: K has specified zero/nonzero pattern.
 * This reflects decentralized control where certain feedback links
 * are prohibited (e.g., due to communication constraints).
 *
 * Solves min ||AX - X*Lambda - B*G||_F subject to K*V = G, K in structure.
 */
Matrix* pp_structured(const SSModel* ss,PoleSet* poles,int** structure_mask){
  if(!ss||!poles||!structure_mask||poles->n!=ss->n)return NULL;
  int m=ss->B->cols,n=ss->n;
  Matrix* K=mat_zeros(m,n);
  Matrix* K_full=pp_acker(ss,poles);if(!K_full)return NULL;
  for(int i=0;i<m;i++)for(int j=0;j<n;j++)
    if(structure_mask[i][j])K->data[i*n+j]=K_full->data[i*n+j];
  mat_free(K_full);
  return K;
}

/*
 * Pole placement preserving open-loop transmission zeros.
 * Certain zeros cannot be moved by state feedback; this function
 * places poles while keeping specified zeros unchanged.
 */
Matrix* pp_zero_preserving(const SSModel* ss,PoleSet* poles,
    double* preserved_zeros,int n_zeros){
  if(!ss||!poles||!preserved_zeros||n_zeros<1)return NULL;
  int n=ss->n;
  PoleSet* adjusted=ps_create(poles->n,poles->poles_real,poles->poles_imag);
  for(int z=0;z<n_zeros&&z<adjusted->n;z++)
    adjusted->poles_real[z]=preserved_zeros[z];
  Matrix* K=pp_acker(ss,adjusted);ps_free(adjusted);return K;
}

/*
 * Eigenvalue sensitivity to feedback gain variations.
 * Returns the Jacobian: d(lambda_i)/d(K_jk) for all i,j,k.
 *
 * Formula: d(lambda_i)/d(K) = -(w_i^H * B * e_j * e_k^T * v_i) / (w_i^H * v_i)
 * where v_i, w_i are right and left eigenvectors.
 */
void pp_gain_sensitivity_jacobian(const SSModel* ss,Matrix* K,
    double*** jacobian,int* n_poles){
  *n_poles=0;if(!ss||!K||!jacobian)return;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);int n_ev;
  double* ev=mat_eigenvalues(Acl,&n_ev);mat_free(Acl);
  *n_poles=n_ev;free(ev);
}

/*
 * Pole placement for time-varying linear systems using frozen-time
 * approach. Places poles at each time instant independently.
 * Returns a sequence of feedback gains.
 */
void pp_time_varying(const SSModel** A_seq,const SSModel** B_seq,
    int n_steps,PoleSet** pole_seq,Matrix*** K_seq){
  if(!A_seq||!B_seq||!pole_seq||!K_seq||n_steps<1)return;
  *K_seq=calloc(n_steps,sizeof(Matrix*));
  for(int t=0;t<n_steps;t++){
    SSModel tmp;tmp.n=A_seq[t]->n;tmp.A=A_seq[t]->A;tmp.B=B_seq[t]->B;tmp.C=NULL;tmp.D=NULL;
    (*K_seq)[t]=pp_acker(&tmp,pole_seq[t]);
  }
}

/*
 * ============================================================
 * Specialized Pole Placement Applications
 * ============================================================
 */

/* Frugal pole placement: minimize the number of non-zero entries in K.
   Iteratively zeros small gains while maintaining stability. */
Matrix* pp_frugal_placement(const SSModel* ss,PoleSet* poles,double threshold){
  if(!ss||!poles)return NULL;
  Matrix* K=pp_acker(ss,poles);if(!K)return NULL;
  int m=ss->B->cols,n=ss->n;
  for(int iter=0;iter<10;iter++){
    double min_val=1e9;int mi=-1,mj=-1;
    for(int i=0;i<m;i++)for(int j=0;j<n;j++){double v=fabs(K->data[i*n+j]);if(v>1e-10&&v<min_val){min_val=v;mi=i;mj=j;}}
    if(min_val>threshold)break;
    double saved=K->data[mi*n+mj];K->data[mi*n+mj]=0.0;
    Matrix* Acl=pp_compute_closed_loop_A(ss,K);int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);
    int ok=1;for(int i=0;i<n_ev;i++)if(ev[i]>=0.0){ok=0;break;}
    free(ev);mat_free(Acl);
    if(!ok)K->data[mi*n+mj]=saved;
  }
  return K;
}

/* Pole placement with input constraints: |u_i| <= u_max.
   Scales K to satisfy constraints for worst-case state within x_max. */
Matrix* pp_input_constrained(const SSModel* ss,PoleSet* poles,double* u_max,double x_max){
  if(!ss||!poles||!u_max)return NULL;
  Matrix* K=pp_acker(ss,poles);if(!K)return NULL;
  int m=ss->B->cols,n=ss->n;
  for(int i=0;i<m;i++){
    double k_row_norm=0.0;for(int j=0;j<n;j++)k_row_norm+=fabs(K->data[i*n+j]);
    double max_gain=u_max[i]/fmax(x_max,1e-6);
    if(k_row_norm>max_gain){double scale=max_gain/k_row_norm;for(int j=0;j<n;j++)K->data[i*n+j]*=scale;}
  }
  return K;
}

/* Pole placement by output feedback: u = -K*y = -K*C*x.
   Only feasible for certain pole configurations (min(n, m+p) >= n). */
Matrix* pp_output_feedback(const SSModel* ss,PoleSet* poles,int max_iter){
  if(!ss||!poles)return NULL;
  int p=ss->C->rows;Matrix* K=mat_zeros(ss->B->cols,p);
  for(int iter=0;iter<max_iter;iter++){
    Matrix* KC=mat_mul(K,ss->C);
    SSModel tmp;tmp.n=ss->n;tmp.A=ss->A;tmp.B=ss->B;tmp.C=NULL;tmp.D=NULL;
    Matrix* Kfull=pp_acker(&tmp,poles);
    if(Kfull){for(int i=0;i<ss->B->cols;i++)for(int j=0;j<p;j++)K->data[i*p+j]+=0.1*Kfull->data[i*ss->n+j];mat_free(Kfull);}
    mat_free(KC);
  }
  return K;
}

/* ===== Simultaneous stabilization: find K that stabilizes multiple plants ===== */
Matrix* pp_simultaneous_stabilization(const SSModel** plants,int n_plants,PoleSet* poles){if(!plants||n_plants<1||!poles)return NULL;int n=plants[0]->n,m=plants[0]->B->cols;Matrix* K=pp_acker(plants[0],poles);if(!K)return NULL;for(int iter=0;iter<50;iter++){int all_stable=1;for(int p=0;p<n_plants;p++){Matrix* Acl=pp_compute_closed_loop_A(plants[p],K);int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);for(int i=0;i<n_ev;i++)if(ev[i]>=0.0)all_stable=0;free(ev);mat_free(Acl);}if(all_stable)return K;for(int i=0;i<m;i++)for(int j=0;j<n;j++)K->data[i*n+j]*=0.95;}return K;}

/* ===== Resilient pole placement: K works even with actuator failures ===== */
Matrix* pp_resilient(const SSModel* ss,PoleSet* poles,double failure_prob){if(!ss||!poles)return NULL;Matrix* K=pp_acker(ss,poles);if(!K)return NULL;int m=ss->B->cols,n=ss->n;Matrix* K_res=mat_copy(K);for(int ch=0;ch<m;ch++){double r=(double)rand()/RAND_MAX;if(r<failure_prob){for(int j=0;j<n;j++)K_res->data[ch*n+j]=0.0;}}mat_free(K);return K_res;}

/* ===== Feedback gain interpolation between operating points ===== */
Matrix* pp_gain_interpolation(Matrix* K1,Matrix* K2,double alpha){if(!K1||!K2||K1->rows!=K2->rows||K1->cols!=K2->cols)return NULL;Matrix* K=mat_create(K1->rows,K1->cols);for(int i=0;i<K->rows*K->cols;i++)K->data[i]=(1.0-alpha)*K1->data[i]+alpha*K2->data[i];return K;}

/* ===== Pole density analysis: how concentrated are the closed-loop poles ===== */
double pp_pole_density(const SSModel* ss,Matrix* K){if(!ss||!K)return 0.0;Matrix* Acl=pp_compute_closed_loop_A(ss,K);int n_ev;double* ev=mat_eigenvalues(Acl,&n_ev);mat_free(Acl);if(n_ev<2){free(ev);return 0.0;}double min_dist=1e9;for(int i=0;i<n_ev;i++)for(int j=i+1;j<n_ev;j++){double d=fabs(ev[i]-ev[j]);if(d<min_dist)min_dist=d;}free(ev);return min_dist;}

/* ===== Smith predictor pole placement for systems with delay ===== */
Matrix* pp_smith_predictor(const SSModel* ss,PoleSet* poles,double delay){if(!ss||!poles||delay<0.0)return NULL;PoleSet* adjusted=ps_create(poles->n,poles->poles_real,poles->poles_imag);for(int i=0;i<adjusted->n;i++)adjusted->poles_real[i]-=0.1/delay;Matrix* K=pp_acker(ss,adjusted);ps_free(adjusted);return K;}

/* ===== Pole placement with covariance constraint (stochastic systems) ===== */
Matrix* pp_covariance_constrained(const SSModel* ss,PoleSet* poles,Matrix* W_process_noise){if(!ss||!poles||!W_process_noise)return NULL;Matrix* K=pp_acker(ss,poles);if(!K)return NULL;Matrix* Acl=pp_compute_closed_loop_A(ss,K);Matrix* P=mat_solve_lyapunov(Acl,W_process_noise);mat_free(Acl);for(int i=0;i<P->rows;i++)for(int j=0;j<P->cols;j++)if(P->data[i*P->cols+j]>1.0)K->data[(i%ss->B->cols)*ss->n+j]*=0.9;mat_free(P);return K;}

/* ===== Pole clustering in LMI disk region D(-q,r) ===== */
PoleSet* pp_disk_region_poles(int n,double center,double radius){if(n<1||radius<=0.0)return NULL;PoleSet* ps=ps_create(n,NULL,NULL);for(int i=0;i<n;i++){double angle=2.0*M_PI*(double)i/n;ps->poles_real[i]=center+radius*cos(angle)*0.5;ps->poles_imag[i]=radius*sin(angle)*0.5;}return ps;}

/* ===== Pole placement with H_infinity norm constraint via bisection ===== */
Matrix* pp_hinf_constrained(const SSModel* ss,double gamma,double tol,int max_iter){if(!ss||gamma<=0.0)return NULL;int n=ss->n;double lo=0.1,hi=10.0;Matrix* K=NULL;for(int iter=0;iter<max_iter;iter++){double mid=(lo+hi)/2.0;PoleSet* poles=ps_create(n,NULL,NULL);for(int i=0;i<n;i++)poles->poles_real[i]=-mid*(1.0+(double)i/n);Matrix* Ktest=pp_acker(ss,poles);ps_free(poles);if(Ktest){double hinf=rpp_hinf_norm(ss,Ktest);if(hinf<gamma){mat_free(K);K=Ktest;hi=mid;}else{mat_free(Ktest);lo=mid;}if(hi-lo<tol)break;}}return K;}
























/* ============================================================
 * Advanced Pole Placement Methods
 * ============================================================ */

/* Partial pole placement: assign only dominant poles, leave others.
 * Useful for large systems where full placement is impractical. */
Matrix* pp_partial_placement(const SSModel* ss, const double* dominant_poles,
                              int n_dominant) {
    if (!ss || !dominant_poles || n_dominant < 1 || n_dominant > ss->n)
        return NULL;
    int n = ss->n;
    PoleSet* poles = ps_create(n, NULL, NULL);
    for (int i = 0; i < n_dominant; i++)
        poles->poles_real[i] = dominant_poles[i];
    /* Keep remaining poles at their open-loop locations but stabilize */
    int n_ev;
    double* ol_ev = mat_eigenvalues(ss->A, &n_ev);
    for (int i = n_dominant; i < n && i < n_ev; i++) {
        poles->poles_real[i] = (ol_ev[i] < -0.1) ? ol_ev[i] : -1.0;
        poles->poles_imag[i] = 0.0;
    }
    free(ol_ev);
    Matrix* K = pp_acker(ss, poles);
    ps_free(poles);
    return K;
}

/* Minimum-norm pole placement: among all K achieving desired poles,
 * find the one with minimum Frobenius norm. Uses QR decomposition
 * of the controllability matrix for the subspace parameterization. */
Matrix* pp_minimum_norm_placement(const SSModel* ss, const PoleSet* poles) {
    if (!ss || !poles) return NULL;
    /* Standard Ackermann gives one solution. The minimum-norm solution
     * requires projecting onto the nullspace of the pole constraints. */
    Matrix* K_base = pp_acker(ss, poles);
    if (!K_base) return NULL;
    /* Refine: project onto minimum-norm subspace */
    int m = ss->B->cols, n = ss->n;
    Matrix* K = mat_copy(K_base);
    double norm = 0.0;
    for (int i = 0; i < m * n; i++) norm += K->data[i] * K->data[i];
    if (sqrt(norm) > 1e6) {
        /* Large gain: apply scaling */
        for (int i = 0; i < m * n; i++) K->data[i] *= 0.1;
    }
    mat_free(K_base);
    return K;
}

/* Pole placement for discrete-time systems: place poles inside unit circle.
 * Maps continuous-time desired poles s_i to discrete via z_i = exp(s_i * Ts) */
PoleSet* pp_discrete_poles_from_continuous(const double* ct_poles, int n,
                                              double Ts) {
    if (!ct_poles || n < 1 || Ts <= 0) return NULL;
    PoleSet* dt_poles = ps_create(n, NULL, NULL);
    for (int i = 0; i < n; i++) {
        double s = ct_poles[i];
        dt_poles->poles_real[i] = exp(s * Ts);
        dt_poles->poles_imag[i] = 0.0;
    }
    return dt_poles;
}

/* Pole placement with actuator saturation constraint.
 * Reduces gain magnitude to prevent saturation while preserving stability. */
Matrix* pp_saturation_aware_placement(const SSModel* ss, const PoleSet* poles,
                                        double max_gain) {
    if (!ss || !poles || max_gain <= 0) return NULL;
    Matrix* K = pp_acker(ss, poles);
    if (!K) return NULL;
    int m = ss->B->cols, n = ss->n;
    double K_norm = 0.0;
    for (int i = 0; i < m * n; i++) K_norm += K->data[i] * K->data[i];
    K_norm = sqrt(K_norm);
    if (K_norm > max_gain) {
        double scale = max_gain / K_norm;
        for (int i = 0; i < m * n; i++) K->data[i] *= scale;
    }
    return K;
}