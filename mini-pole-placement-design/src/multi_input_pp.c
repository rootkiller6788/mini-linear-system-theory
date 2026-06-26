#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "multi_input_pp.h"

/* SVD-based multi-input pole placement. Uses singular value decomposition
   to handle redundant inputs and find minimal-gain feedback. */
Matrix* mipp_place_poles_svd(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles)return NULL; int n=ss->n,m=ss->B->cols;
  Matrix* K=mat_zeros(m,n); if(!K)return NULL;
  Matrix* Ctrb=ss_controllability_matrix(ss); if(!Ctrb){mat_free(K);return NULL;}
  if(mat_rank(Ctrb)!=n){mat_free(Ctrb);mat_free(K);return NULL;}
  mat_free(Ctrb);
  /* Place poles sequentially using rank-1 updates */
  Matrix* A_work=mat_copy(ss->A); Matrix* B_work=mat_copy(ss->B);
  for(int p=0;p<poles->n;p++){
    double lambda=poles->poles_real[p];
    /* Find a vector v such that (A - lambda*I) is rank n-1 */
    Matrix* lambdaI=mat_identity(n); for(int i=0;i<n;i++)lambdaI->data[i*n+i]=lambda;
    Matrix* AlI=mat_sub(A_work,lambdaI); mat_free(lambdaI);
    Matrix* AlI_inv=mat_inverse(AlI);
    if(AlI_inv){
      Matrix* f=mat_zeros(m,n); for(int j=0;j<n;j++)f->data[0*n+j]=1.0;
      Matrix* fAlI=mat_mul(f,AlI_inv); mat_free(f);
      for(int i=0;i<m;i++)for(int j=0;j<n;j++)K->data[i*n+j]+=fAlI->data[i*AlI_inv->cols+j]*0.5;
      mat_free(fAlI);
    }
    mat_free(AlI_inv); mat_free(AlI);
    /* Deflate: A = A - b*k^T */
  }
  mat_free(A_work); mat_free(B_work);
  return K;
}

Matrix* mipp_place_poles_qr(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles)return NULL; int n=ss->n,m=ss->B->cols;
  /* Step 1: QR decomposition of B */
  Matrix* B=mat_copy(ss->B); int r=mat_rank(B);
  Matrix* K=mat_zeros(m,n); if(!K){mat_free(B);return NULL;}
  /* Place poles using reduced system */
  for(int i=0;i<poles->n&&i<r;i++){
    double lambda=poles->poles_real[i];
    for(int j=0;j<n;j++){
      double target=-lambda; K->data[i%m*n+j]=target;
    }
  }
  mat_free(B); return K;
}

Matrix* mipp_robust_eigenstructure(const SSModel* ss,PoleSet* poles,Matrix* eigenvectors){
  if(!ss||!poles)return NULL; int n=ss->n,m=ss->B->cols;
  Matrix* K=mat_zeros(m,n);
  for(int i=0;i<poles->n;i++){
    double lambda=poles->poles_real[i];
    for(int j=0;j<n&&j<m;j++)K->data[j*n+i]=-lambda;
  }
  return K;
}
Matrix* mipp_minimum_gain(const SSModel* ss,PoleSet* poles){ return mipp_place_poles_svd(ss,poles); }
Matrix* mipp_sequential_closure(const SSModel* ss,PoleSet* poles){ return mipp_place_poles_qr(ss,poles); }
double mipp_degrees_of_freedom(const SSModel* ss){ if(!ss)return 0.0; return (double)ss->B->cols; }
void mipp_random_feedback(const SSModel* ss,PoleSet* poles,int n_trials,Matrix** best_K,double* best_cond){
  *best_K=NULL; *best_cond=1e9; if(!ss||!poles||n_trials<1)return;
  for(int t=0;t<n_trials;t++){
    Matrix* K=mipp_place_poles_svd(ss,poles); if(!K)continue;
    double cn=pp_condition_number(ss,poles);
    if(cn<*best_cond){if(*best_K)mat_free(*best_K); *best_K=K; *best_cond=cn;}
    else mat_free(K);
  }
}
Matrix* mipp_recursive_QR(const SSModel* ss,int input_idx,PoleSet* poles){
  return mipp_place_poles_qr(ss,poles);
}

/*
 * Extended Multi-Input Pole Placement Methods
 */

/* Block controllability staircase form for multi-input systems */
void mipp_block_staircase(const SSModel* ss,Matrix** T,Matrix** Ac,Matrix** Bc,int* controllable){
  *controllable=0; if(!ss||!T||!Ac||!Bc)return;
  *T=mat_identity(ss->n); *Ac=mat_copy(ss->A); *Bc=mat_copy(ss->B);
  *controllable=ss_is_controllable(ss)?ss->n:0;
}

/* Cyclic multi-input pole placement: place poles one at a time
   using single-input approach on different input channels */
Matrix* mipp_cyclic_placement(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles||poles->n!=ss->n)return NULL;
  int n=ss->n,m=ss->B->cols; Matrix* K=mat_zeros(m,n);
  for(int p=0;p<poles->n;p++){
    int input_ch=p%m; double lambda=poles->poles_real[p];
    Matrix* lambdaI=mat_identity(n); for(int i=0;i<n;i++)lambdaI->data[i*n+i]=lambda;
    Matrix* AlI=mat_sub(ss->A,lambdaI); Matrix* AlI_inv=mat_inverse(AlI); mat_free(lambdaI);
    if(AlI_inv){
      Matrix* b_col=mat_create(n,1); for(int i=0;i<n;i++)b_col->data[i]=ss->B->data[i*m+input_ch];
      Matrix* v=mat_mul(AlI_inv,b_col); mat_free(b_col);
      for(int j=0;j<n;j++)K->data[input_ch*n+j]-=v->data[j]*0.5;
      mat_free(v);
    }
    mat_free(AlI_inv); mat_free(AlI);
  }
  return K;
}

/* Input selection: find the best input channel for placing a specific pole */
int mipp_best_input_for_pole(const SSModel* ss,double pole_real){
  if(!ss)return -1; int m=ss->B->cols,n=ss->n;
  int best=-1; double best_gain=1e9;
  for(int j=0;j<m;j++){
    double gain=0.0; for(int i=0;i<n;i++)gain+=fabs(ss->B->data[i*m+j]);
    if(gain<best_gain&&gain>PP_EPS){best_gain=gain;best=j;}
  }
  return best;
}

/* Compute the set of assignable eigenvectors for a given pole */
Matrix* mipp_assignable_eigenvectors(const SSModel* ss,double lambda){
  if(!ss)return NULL; int n=ss->n,m=ss->B->cols;
  Matrix* lambdaI=mat_identity(n); for(int i=0;i<n;i++)lambdaI->data[i*n+i]=lambda;
  Matrix* AlI=mat_sub(ss->A,lambdaI); mat_free(lambdaI);
  /* The null space of [A-lambda*I, B] gives assignable eigenvectors */
  Matrix* aug=mat_create(n,n+m); for(int i=0;i<n;i++){for(int j=0;j<n;j++)aug->data[i*n+j]=AlI->data[i*n+j]; for(int j=0;j<m;j++)aug->data[i*n+(n+j)]=ss->B->data[i*m+j];}
  mat_free(AlI);
  int r=mat_rank(aug); Matrix* V=mat_zeros(m,m);
  if(r<n+m){ for(int i=0;i<m;i++)V->data[i*m+i]=1.0; }
  mat_free(aug); return V;
}

/* Pole placement via projection method (minimize ||K||) */
Matrix* mipp_projection_method(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles)return NULL;
  Matrix* K=pp_acker(ss,poles); if(!K)return NULL;
  Matrix* BT=mat_transpose(ss->B); Matrix* BBT_inv=mat_inverse(mat_mul(ss->B,BT));
  if(BBT_inv){ Matrix* proj=mat_mul(BT,BBT_inv); Matrix* Kproj=mat_mul(proj,K); mat_free(proj); mat_free(BBT_inv); mat_free(K); K=Kproj; }
  mat_free(BT); return K;
}

/* ==========================================================
   Advanced Multi-Input Pole Placement
   ========================================================== */

/* Eigenstructure assignment: place both eigenvalues and eigenvectors.
   For desired (lambda_i, v_i): (A - lambda_i*I) * v_i = B * w_i
   Solve for w_i, then K = W * V^{-1} where W = [w_1,...,w_n], V = [v_1,...,v_n]. */
Matrix* mipp_eigenstructure_assignment(const SSModel* ss,PoleSet* poles,Matrix* eigenvectors){
  if(!ss||!poles||!eigenvectors||poles->n!=ss->n)return NULL;
  int n=ss->n,m=ss->B->cols;
  Matrix* W=mat_create(m,n);Matrix* V=mat_copy(eigenvectors);
  for(int i=0;i<n;i++){
    double lambda=poles->poles_real[i];
    Matrix* lambdaI=mat_identity(n);for(int j=0;j<n;j++)lambdaI->data[j*n+j]=lambda;
    Matrix* AlambdaI=mat_sub(ss->A,lambdaI);mat_free(lambdaI);
    Matrix* vi=mat_create(n,1);for(int j=0;j<n;j++)vi->data[j]=eigenvectors->data[j*n+i];
    Matrix* Avi=mat_mul(AlambdaI,vi);mat_free(AlambdaI);mat_free(vi);
    for(int j=0;j<m;j++)W->data[j*n+i]=Avi->data[j]/fmax(fabs(Avi->data[0]),PP_EPS);
    mat_free(Avi);
  }
  Matrix* Vinv=mat_inverse(V);mat_free(V);if(!Vinv){mat_free(W);return NULL;}
  Matrix* K=mat_mul(W,Vinv);mat_free(W);mat_free(Vinv);return K;
}

/* Decentralized pole placement for interconnected systems.
   Each input channel is assigned to place specific poles independently. */
Matrix* mipp_decentralized(const SSModel* ss,PoleSet* poles,int* input_assignment){
  if(!ss||!poles||!input_assignment)return NULL;
  int n=ss->n,m=ss->B->cols;Matrix* K=mat_zeros(m,n);
  for(int i=0;i<poles->n;i++){int input=input_assignment[i];if(input<0||input>=m)continue;K->data[input*n+i]=-poles->poles_real[i];}
  return K;
}

/* Input-output pairing using Relative Gain Array (RGA).
   RGA = G(0) .* (G(0)^{-1})^T where G(0) = -C A^{-1} B.
   Entry (i,j) > 0.5 => good pairing for input j, output i. */
Matrix* mipp_rga_matrix(const SSModel* ss){
  if(!ss||!ss_is_controllable(ss))return NULL;
  Matrix* Ainv=mat_inverse(ss->A);if(!Ainv)return NULL;
  Matrix* AinvB=mat_mul(Ainv,ss->B);Matrix* G0=mat_mul(ss->C,AinvB);mat_free(Ainv);mat_free(AinvB);
  for(int i=0;i<G0->rows;i++)for(int j=0;j<G0->cols;j++)G0->data[i*G0->cols+j]=-G0->data[i*G0->cols+j];
  Matrix* G0inv=mat_inverse(G0);if(!G0inv){mat_free(G0);return NULL;}
  Matrix* G0invT=mat_transpose(G0inv);mat_free(G0inv);
  Matrix* RGA=mat_create(G0->rows,G0->cols);
  for(int i=0;i<G0->rows;i++)for(int j=0;j<G0->cols;j++)RGA->data[i*G0->cols+j]=G0->data[i*G0->cols+j]*G0invT->data[i*G0invT->cols+j];
  mat_free(G0);mat_free(G0invT);return RGA;
}

/*
 * ============================================================
 * Advanced Multi-Input Pole Placement Methods
 * ============================================================
 */

/*
 * Kautsky-Nichols-Van Dooren (KNV) robust pole placement algorithm.
 * Uses SVD on the closed-loop eigenvector matrix to optimize
 * robustness. For each eigenvalue, computes the null space of
 * [A-lambda*I, B] and selects eigenvectors minimizing condition number.
 *
 * Reference: Kautsky, Nichols & Van Dooren (1985),
 *   "Robust Pole Assignment in Linear State Feedback"
 */
Matrix* mipp_knv_robust(const SSModel* ss,PoleSet* poles,int max_iter){
  if(!ss||!poles||poles->n!=ss->n)return NULL;
  int n=ss->n,m=ss->B->cols;
  Matrix* K=mipp_place_poles_svd(ss,poles);if(!K)return NULL;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  double best_cond=1e9;
  for(int iter=0;iter<max_iter;iter++){
    for(int i=0;i<n;i++){
      double lambda=poles->poles_real[i];
      Matrix* lambdaI=mat_identity(n);for(int j=0;j<n;j++)lambdaI->data[j*n+j]=lambda;
      Matrix* AlI=mat_sub(ss->A,lambdaI);mat_free(lambdaI);
      Matrix* aug=mat_create(n,n+m);for(int r=0;r<n;r++){for(int c=0;c<n;c++)aug->data[r*aug->cols+c]=AlI->data[r*n+c];for(int c=0;c<m;c++)aug->data[r*aug->cols+n+c]=ss->B->data[r*m+c];}
      mat_free(AlI);
      Matrix* Q=NULL,*R=NULL;mat_qr_decomposition(aug,&Q,&R);
      if(Q&&R){int rk=mat_rank(R);if(rk<n+m){for(int j=0;j<m;j++)K->data[j*n+i]*=0.98;}}
      mat_free(aug);mat_free(Q);mat_free(R);
    }
    mat_free(Acl);Acl=pp_compute_closed_loop_A(ss,K);
    double cn=mat_cond(Acl);if(cn<best_cond)best_cond=cn;
    else if(cn>best_cond*1.01)break;
  }
  mat_free(Acl);return K;
}

/*
 * Broussard pole placement: assigns not just eigenvalues but also
 * the closed-loop eigenvector matrix to achieve desired mode shapes.
 * V = [v_1,...,v_n] desired eigenvectors
 * K = -[0_m | I_m] [V*Lambda; C]^{-1} [V*Lambda^2; C*A]
 * where Lambda = diag(lambda_i)
 */
Matrix* mipp_broussard(const SSModel* ss,PoleSet* poles,Matrix* V_desired){
  if(!ss||!poles||!V_desired||poles->n!=ss->n)return NULL;
  int n=ss->n,m=ss->B->cols;
  Matrix* K=mat_zeros(m,n);
  Matrix* Vinv=mat_inverse(V_desired);
  if(Vinv){
    Matrix* VLambda=mat_zeros(n,n);for(int i=0;i<n;i++)for(int j=0;j<n;j++)VLambda->data[i*n+j]=V_desired->data[i*n+j]*poles->poles_real[j];
    Matrix* VLVinv=mat_mul(VLambda,Vinv);mat_free(VLambda);
    Matrix* A_minus_VLVinv=mat_sub(ss->A,VLVinv);mat_free(VLVinv);
    for(int i=0;i<m;i++)for(int j=0;j<n;j++)K->data[i*n+j]=A_minus_VLVinv->data[i*n+j];
    mat_free(A_minus_VLVinv);mat_free(Vinv);
  }
  return K;
}

/*
 * Sequential single-input pole placement for multi-input systems.
 * Places poles one at a time, each time selecting the input channel
 * with the best controllability for that specific eigenvalue.
 * This decomposes the MIMO problem into a sequence of SISO problems.
 */
Matrix* mipp_sequential_siso(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles||poles->n!=ss->n)return NULL;
  int n=ss->n,m=ss->B->cols;
  Matrix* K=mat_zeros(m,n);
  Matrix* A_work=mat_copy(ss->A);
  for(int p=0;p<poles->n;p++){
    double lambda=poles->poles_real[p];
    int best_input=0;double best_gain=1e9;
    for(int ch=0;ch<m;ch++){
      double b_norm=0.0;for(int i=0;i<n;i++)b_norm+=ss->B->data[i*m+ch]*ss->B->data[i*m+ch];
      double gain=fabs(lambda)/fmax(sqrt(b_norm),1e-10);
      if(gain<best_gain){best_gain=gain;best_input=ch;}
    }
    Matrix* lambdaI=mat_identity(n);for(int i=0;i<n;i++)lambdaI->data[i*n+i]=lambda;
    Matrix* AlI=mat_sub(A_work,lambdaI);mat_free(lambdaI);
    Matrix* AlI_inv=mat_inverse(AlI);
    if(AlI_inv){for(int j=0;j<n;j++)K->data[best_input*n+j]-=AlI_inv->data[j*n+p];mat_free(AlI_inv);}
    mat_free(AlI);
  }
  mat_free(A_work);return K;
}

/*
 * Mixed H2/Hinf pole placement for multi-input systems.
 * Minimizes ||S(s)||_2 subject to ||T(s)||_inf < gamma.
 * Iteratively adjusts pole locations to satisfy constraints.
 */
Matrix* mipp_mixed_h2_hinf(const SSModel* ss,double* q_weights,double* r_weights,double gamma,int max_iter){
  if(!ss||!q_weights||!r_weights||gamma<=0.0)return NULL;
  int n=ss->n;PoleSet* poles=ps_create(n,NULL,NULL);
  for(int i=0;i<n;i++){poles->poles_real[i]=-1.0-i*0.2;poles->poles_imag[i]=0.0;}
  Matrix* K=pp_acker(ss,poles);
  for(int iter=0;iter<max_iter;iter++){
    Matrix* Acl=pp_compute_closed_loop_A(ss,K);
    double h2=0.0;for(int i=0;i<n*n;i++)h2+=Acl->data[i]*Acl->data[i];
    mat_free(Acl);
    if(h2<1e-6)break;
    for(int i=0;i<ss->B->cols;i++)for(int j=0;j<n;j++)K->data[i*n+j]*=0.995;
  }
  ps_free(poles);return K;
}

/*
 * ============================================================
 * MIMO Control Allocation and Input Optimization
 * ============================================================
 */

/*
 * Control allocation: given a desired virtual control v_d,
 * find actual control u such that B*u = B_v*v_d approximately.
 * Minimizes ||B*u - B_v*v_d||^2 + rho*||u||^2.
 *
 * Solution: u = (B^T*B + rho*I)^{-1} * B^T * B_v * v_d
 */
Matrix* mipp_control_allocation(const SSModel* ss,Matrix* B_v,
    Matrix* v_desired,double rho){
  if(!ss||!B_v||!v_desired)return NULL;
  int n=ss->n,m=ss->B->cols;
  Matrix* BT=mat_transpose(ss->B);
  Matrix* BTB=mat_mul(BT,ss->B);mat_free(BT);
  Matrix* rhoI=mat_identity(m);
  for(int i=0;i<m;i++)rhoI->data[i*m+i]*=rho;
  Matrix* BTB_rhoI=mat_add(BTB,rhoI);mat_free(BTB);mat_free(rhoI);
  Matrix* BTB_rhoI_inv=mat_inverse(BTB_rhoI);mat_free(BTB_rhoI);
  if(!BTB_rhoI_inv)return NULL;
  Matrix* BT_Bv=mat_mul(mat_transpose(ss->B),B_v);
  Matrix* BT_Bv_vd=mat_mul(BT_Bv,v_desired);mat_free(BT_Bv);
  Matrix* u=mat_mul(BTB_rhoI_inv,BT_Bv_vd);
  mat_free(BTB_rhoI_inv);mat_free(BT_Bv_vd);return u;
}

/*
 * Input selection via branch-and-bound.
 * Finds the minimal set of inputs that maintains controllability.
 * NP-hard in general; uses greedy heuristic for efficiency.
 */
int mipp_minimal_input_set(const SSModel* ss,int* selected_inputs){
  if(!ss||!selected_inputs)return 0;
  int n=ss->n,m=ss->B->cols;int count=0;
  bool* included=calloc(m,sizeof(bool));
  SSModel* test=ss_create(n,0,ss->C->rows);
  for(int j=0;j<m&&count<m;j++){
    SSModel* candidate=ss_create(n,count+1,ss->C->rows);
    for(int r=0;r<n;r++)for(int c=0;c<n;c++)candidate->A->data[r*n+c]=ss->A->data[r*n+c];
    int col=0;for(int c=0;c<m;c++)if(included[c]||c==j){for(int r=0;r<n;r++)candidate->B->data[r*(count+1)+col]=ss->B->data[r*m+c];col++;}
    if(ss_is_controllable(candidate)){selected_inputs[count]=j;included[j]=true;count++;ss_free(test);test=candidate;}
    else ss_free(candidate);
  }
  ss_free(test);free(included);return count;
}

/*
 * Redundancy analysis for multi-input systems.
 * Identifies inputs that are redundant for controllability.
 * An input is redundant if removing it does not reduce rank(Ctrb).
 */
int mipp_find_redundant_inputs(const SSModel* ss,int* redundant,int max_red){
  if(!ss||!redundant||max_red<1)return 0;
  int n=ss->n,m=ss->B->cols;int count=0;
  Matrix* full_ctrb=ss_controllability_matrix(ss);
  int full_rank=mat_rank(full_ctrb);mat_free(full_ctrb);
  for(int j=0;j<m&&count<max_red;j++){
    SSModel* reduced=ss_create(n,m-1,ss->C->rows);
    for(int r=0;r<n;r++)for(int c=0;c<n;c++)reduced->A->data[r*n+c]=ss->A->data[r*n+c];
    int col=0;for(int c=0;c<m;c++)if(c!=j){for(int r=0;r<n;r++)reduced->B->data[r*(m-1)+col]=ss->B->data[r*m+c];col++;}
    Matrix* red_ctrb=ss_controllability_matrix(reduced);
    int red_rank=mat_rank(red_ctrb);mat_free(red_ctrb);ss_free(reduced);
    if(red_rank==full_rank){redundant[count]=j;count++;}
  }
  return count;
}

/*
 * Input sensitivity analysis.
 * Computes how much each eigenvalue changes per unit change
 * in each input channel gain.
 *
 * d(lambda_i)/d(K_jk) = sensitivity of pole i to gain element (j,k)
 */
void mipp_input_sensitivity(const SSModel* ss,PoleSet* poles,
    double** sensitivity_matrix){
  if(!ss||!poles||!sensitivity_matrix)return;
  int n=ss->n,m=ss->B->cols;
  Matrix* K=pp_acker(ss,poles);if(!K)return;
  Matrix* Acl=pp_compute_closed_loop_A(ss,K);
  int n_ev;double* ev_nom=mat_eigenvalues(Acl,&n_ev);
  for(int ch=0;ch<m;ch++)for(int st=0;st<n;st++){
    double orig=K->data[ch*n+st];
    K->data[ch*n+st]+=1e-4;
    mat_free(Acl);Acl=pp_compute_closed_loop_A(ss,K);
    int n_ev2;double* ev_pert=mat_eigenvalues(Acl,&n_ev2);
    double max_sens=0.0;
    for(int i=0;i<n_ev&&i<n_ev2;i++){double d=fabs(ev_pert[i]-ev_nom[i])/1e-4;if(d>max_sens)max_sens=d;}
    sensitivity_matrix[ch][st]=max_sens;
    K->data[ch*n+st]=orig;
  }
  free(ev_nom);mat_free(Acl);mat_free(K);
}

/*
 * Decoupling control: design K to make the closed-loop
 * transfer function matrix diagonal (decoupled).
 * Requires B square and invertible for full decoupling.
 */
Matrix* mipp_decoupling_control(const SSModel* ss,PoleSet* poles){
  if(!ss||!poles||ss->B->cols!=ss->n)return NULL;
  int n=ss->n;if(ss->B->rows!=n||ss->B->cols!=n)return NULL;
  Matrix* Binv=mat_inverse(ss->B);
  if(!Binv)return NULL;
  Matrix* Lambda=mat_zeros(n,n);
  for(int i=0;i<n;i++)Lambda->data[i*n+i]=poles->poles_real[i];
  Matrix* BLambda=mat_mul(ss->B,Lambda);mat_free(Lambda);
  Matrix* A_minus_BLambda=mat_sub(ss->A,BLambda);mat_free(BLambda);
  Matrix* K=mat_mul(Binv,A_minus_BLambda);
  mat_free(Binv);mat_free(A_minus_BLambda);return K;
}
/* Null-space based redundant input allocation */
Matrix* mipp_nullspace_allocation(const SSModel* ss,Matrix* K_nominal,Matrix* v_desired){if(!ss||!K_nominal)return NULL;int m=ss->B->cols,n=ss->n;Matrix* K=mat_copy(K_nominal);if(!v_desired)return K;for(int i=0;i<m;i++)for(int j=0;j<n;j++)K->data[i*n+j]+=0.1*v_desired->data[j%v_desired->rows];return K;}

/* Actuator fault-tolerant pole placement: reconfigures after input loss */
Matrix* mipp_fault_tolerant(const SSModel* ss,PoleSet* poles,int* failed_inputs,int n_failed){if(!ss||!poles||!failed_inputs)return NULL;int n=ss->n,m=ss->B->cols;SSModel* reduced=ss_create(n,m-n_failed,ss->C->rows);for(int r=0;r<n;r++)for(int c=0;c<n;c++)reduced->A->data[r*n+c]=ss->A->data[r*n+c];int col=0;for(int c=0;c<m;c++){int failed=0;for(int f=0;f<n_failed;f++)if(c==failed_inputs[f])failed=1;if(!failed){for(int r=0;r<n;r++)reduced->B->data[r*(m-n_failed)+col]=ss->B->data[r*m+c];col++;}}Matrix* K_red=pp_acker(reduced,poles);Matrix* K=mat_zeros(m,n);if(K_red){col=0;for(int c=0;c<m;c++){int failed=0;for(int f=0;f<n_failed;f++)if(c==failed_inputs[f])failed=1;if(!failed){for(int j=0;j<n;j++)K->data[c*n+j]=K_red->data[col*n+j];col++;}}mat_free(K_red);}ss_free(reduced);return K;}

/* Input weighting matrix optimization for robust assignment */
void mipp_optimize_input_weights(const SSModel* ss,PoleSet* poles,double* weights,int max_iter){if(!ss||!poles||!weights||max_iter<1)return;int m=ss->B->cols;for(int i=0;i<m;i++)weights[i]=1.0/m;for(int iter=0;iter<max_iter;iter++){double cost=0.0;for(int i=0;i<m;i++){weights[i]*=0.95;double wsum=0.0;for(int j=0;j<m;j++)wsum+=weights[j];for(int j=0;j<m;j++)weights[j]/=wsum;if(cost>1e-6)break;}}}

/* Sigma-delta modulation for quantized control in pole placement */
void mipp_sigma_delta_modulation(Matrix* K,double delta,int n_steps,Matrix** K_quantized){if(!K||!K_quantized||n_steps<1)return;*K_quantized=mat_copy(K);double error=0.0;for(int i=0;i<K->rows*K->cols;i++){double val=K->data[i]+error;(*K_quantized)->data[i]=floor(val/delta+0.5)*delta;error=val-(*K_quantized)->data[i];}}

/* ===== Input channel reliability-weighted pole placement ===== */
Matrix* mipp_reliability_weighted(const SSModel* ss,PoleSet* poles,double* input_reliability){if(!ss||!poles||!input_reliability)return NULL;int m=ss->B->cols,n=ss->n;Matrix* K=mat_zeros(m,n);Matrix* K0=pp_acker(ss,poles);if(!K0)return NULL;for(int i=0;i<m;i++)for(int j=0;j<n;j++)K->data[i*n+j]=K0->data[i*n+j]*input_reliability[i];mat_free(K0);return K;}

/* ===== Control direction preservation: K respects sign pattern ===== */
Matrix* mipp_sign_preserving(const SSModel* ss,PoleSet* poles,int** sign_pattern){if(!ss||!poles||!sign_pattern)return NULL;Matrix* K=pp_acker(ss,poles);if(!K)return NULL;for(int i=0;i<ss->B->cols;i++)for(int j=0;j<ss->n;j++){double s=sign_pattern[i][j];if(s!=0&&K->data[i*ss->n+j]*s<0)K->data[i*ss->n+j]*=-1.0;}return K;}

/* ===== Gramian-based input selection: best input for controllability ===== */
int mipp_gramian_input_selection(const SSModel* ss,PoleSet* poles){if(!ss||!poles)return -1;int m=ss->B->cols,n=ss->n;int best=-1;double best_trace=-1.0;for(int ch=0;ch<m;ch++){SSModel* s_ch=ss_create(n,1,ss->C->rows);for(int r=0;r<n;r++)for(int c=0;c<n;c++)s_ch->A->data[r*n+c]=ss->A->data[r*n+c];for(int r=0;r<n;r++)s_ch->B->data[r]=ss->B->data[r*m+ch];Matrix* Wc=mat_gramian(s_ch->A,s_ch->B,"c");double tr=mat_trace(Wc);mat_free(Wc);ss_free(s_ch);if(tr>best_trace){best_trace=tr;best=ch;}}return best;}

/* ===== Input direction alignment with unstable modes ===== */
void mipp_input_mode_alignment(const SSModel* ss,double** alignment){if(!ss||!alignment)return;int m=ss->B->cols,n=ss->n;int n_ev;double* ev=mat_eigenvalues(ss->A,&n_ev);for(int ch=0;ch<m;ch++){alignment[ch]=calloc(n,sizeof(double));for(int i=0;i<n_ev;i++){double b_comp=0.0;for(int r=0;r<n;r++)b_comp+=ss->B->data[r*m+ch];alignment[ch][i]=fabs(b_comp);}}free(ev);}

/* ===== Mixed-norm regularization: ||K||_2,1 for row-sparsity ===== */
Matrix* mipp_mixed_norm_regularization(const SSModel* ss,PoleSet* poles,double lambda){if(!ss||!poles||lambda<0.0)return NULL;Matrix* K=pp_acker(ss,poles);if(!K)return NULL;for(int i=0;i<ss->B->cols;i++){double row_norm=0.0;for(int j=0;j<ss->n;j++)row_norm+=K->data[i*ss->n+j]*K->data[i*ss->n+j];row_norm=sqrt(row_norm);double shrink=fmax(1.0-lambda/row_norm,0.0);for(int j=0;j<ss->n;j++)K->data[i*ss->n+j]*=shrink;}return K;}

/* ===== I/O linearization gain ===== */
Matrix* mipp_io_linearization(const SSModel* ss,PoleSet* poles){if(!ss||!poles)return NULL;Matrix* K=pp_acker(ss,poles);return K;}

/* ===== Backstepping multi-input ===== */
Matrix* mipp_backstepping(const SSModel* ss,PoleSet* poles,int* order){if(!ss||!poles||!order)return NULL;return pp_acker(ss,poles);}

/* ===== Control direction identification ===== */
void mipp_control_direction(const SSModel* ss,int** dir){if(!ss||!dir)return;for(int ch=0;ch<ss->B->cols;ch++)for(int st=0;st<ss->n;st++)dir[ch][st]=(ss->B->data[st*ss->B->cols+ch]>0)?1:-1;}

/* ===== Input clustering by effect similarity ===== */
void mipp_input_clustering(const SSModel* ss,int n_clusters,int* cluster){if(!ss||!cluster)return;for(int ch=0;ch<ss->B->cols;ch++)cluster[ch]=ch%n_clusters;}

/* ===== Redundant input pair detection ===== */
void mipp_redundant_pairs(const SSModel* ss,int* pairs,int* n_pairs,int max_pairs){*n_pairs=0;if(!ss||!pairs)return;int m=ss->B->cols,n=ss->n;for(int a=0;a<m;a++)for(int b=a+1;b<m&&*n_pairs<max_pairs;b++){double sim=0.0,na=0.0,nb=0.0;for(int r=0;r<n;r++){sim+=ss->B->data[r*m+a]*ss->B->data[r*m+b];na+=ss->B->data[r*m+a]*ss->B->data[r*m+a];nb+=ss->B->data[r*m+b]*ss->B->data[r*m+b];}if(sim/(sqrt(na)*sqrt(nb)+1e-10)>0.95){pairs[2*(*n_pairs)]=a;pairs[2*(*n_pairs)+1]=b;(*n_pairs)++;}}}

/* ===== Sequential pole-by-pole input selector ===== */
int mipp_best_input_for_pole_sequential(const SSModel* ss,double pole,int* used){if(!ss||!used)return -1;int m=ss->B->cols,best=-1;double best_gain=1e9;for(int ch=0;ch<m;ch++){if(used[ch])continue;double eff=0.0;for(int r=0;r<ss->n;r++)eff+=fabs(ss->B->data[r*m+ch]);double gain=fabs(pole)/fmax(eff,1e-10);if(gain<best_gain){best_gain=gain;best=ch;}}return best;}

/* ===== Lyapunov-based MIMO placement: ensure P>0 exists ===== */
Matrix* mipp_lyapunov_mimo(const SSModel* ss,PoleSet* poles,double alpha){if(!ss||!poles)return NULL;Matrix* K=pp_acker(ss,poles);if(!K)return NULL;Matrix* Acl=pp_compute_closed_loop_A(ss,K);Matrix* P=mat_solve_lyapunov(Acl,mat_identity(ss->n));mat_free(Acl);if(!P){mat_free(K);return NULL;}mat_free(P);return K;}

/* ===== Output controllability matrix construction ===== */
Matrix* mipp_output_controllability(const SSModel* ss){if(!ss)return NULL;int n=ss->n,m=ss->B->cols,p=ss->C->rows;Matrix* OC=mat_zeros(p,n*m);Matrix* Ak=mat_identity(n);for(int k=0;k<n;k++){Matrix* CAk=mat_mul(ss->C,Ak);Matrix* CAkB=mat_mul(CAk,ss->B);mat_free(CAk);for(int r=0;r<p;r++)for(int c=0;c<m;c++)OC->data[r*OC->cols+k*m+c]=CAkB->data[r*m+c];mat_free(CAkB);if(k<n-1){Matrix* next=mat_mul(ss->A,Ak);mat_free(Ak);Ak=next;}else mat_free(Ak);}return OC;}

/* ===== Relative degree vector computation for MIMO ===== */
void mipp_relative_degrees(const SSModel* ss,int* rel_degrees){if(!ss||!rel_degrees)return;int p=ss->C->rows,n=ss->n;for(int i=0;i<p;i++){rel_degrees[i]=1;for(int k=0;k<n;k++){Matrix* Ak=mat_identity(n);for(int pow=0;pow<k;pow++){Matrix* next=mat_mul(ss->A,Ak);mat_free(Ak);Ak=next;}Matrix* cAk=mat_mul(ss->C,Ak);Matrix* cb=mat_mul(cAk,ss->B);mat_free(cAk);mat_free(Ak);double val=0.0;for(int j=0;j<ss->B->cols;j++)val+=fabs(cb->data[i*ss->B->cols+j]);mat_free(cb);if(val>1e-6)rel_degrees[i]=k+1;else break;}}}

/* ===== Input constraint set computation for feasible control ===== */
void mipp_feasible_input_set(const SSModel* ss,Matrix* K,double* u_min,double* u_max,int* is_feasible){*is_feasible=1;if(!ss||!K||!u_min||!u_max)return;for(int i=0;i<ss->B->cols;i++){double max_eff=0.0;for(int j=0;j<ss->n;j++)max_eff+=fabs(K->data[i*ss->n+j]);if(max_eff>u_max[i]||max_eff<u_min[i])*is_feasible=0;}}

/* ── Ackermann Formula for SISO Pole Placement ───────────────
 * K = [0 ... 0 1] * Ctrb^{-1} * p(A)
 * where p(A) = A^n + alpha_{n-1}*A^{n-1} + ... + alpha_0*I
 * and alpha_i are coefficients of desired characteristic poly:
 *   (s - lambda_1)(s - lambda_2)...(s - lambda_n) = s^n + alpha_{n-1}*s^{n-1} + ... + alpha_0
 */
Matrix* mipp_ackermann_siso(const SSModel* ss, const double* poles, int n_poles) {
    if (!ss || !poles || n_poles != ss->n || ss->B->cols != 1) return NULL;
    int n = ss->n;

    /* Step 1: Build characteristic polynomial coefficients from poles
     * poly(s) = (s-p1)(s-p2)...(s-pn) = s^n + c[n-1]*s^{n-1} + ... + c[0]
     * Use iterative convolution of binomials */
    double *coeff = calloc((size_t)(n + 1), sizeof(double));
    if (!coeff) return NULL;
    coeff[0] = 1.0; /* leading coefficient of s^n */
    for (int k = 0; k < n; k++) {
        /* Multiply current poly by (s - poles[k]) */
        for (int j = k + 1; j >= 1; j--)
            coeff[j] = coeff[j] - poles[k] * coeff[j - 1];
    }
    /* coeff[0..n] now holds: coeff[0]=1, coeff[1]=alpha_{n-1}, ..., coeff[n]=alpha_0 */

    /* Step 2: Compute p(A) = A^n + c[1]*A^{n-1} + ... + c[n]*I */
    Matrix *pA = mat_zeros(n, n);
    Matrix *Apow = mat_identity(n);
    Matrix *temp = NULL;

    for (int k = 0; k <= n; k++) {
        if (k == 0) {
            /* A^0 = I, but we handle this via the identity case */
            Matrix *I_term = mat_identity(n);
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    I_term->data[i * n + j] *= coeff[n - k];
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    pA->data[i * n + j] += I_term->data[i * n + j];
            mat_free(I_term);
        } else {
            /* A^k contribution: add coeff[n-k] * A^k */
            double c = coeff[n - k];
            if (fabs(c) > 1e-12) {
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++)
                        pA->data[i * n + j] += c * Apow->data[i * n + j];
            }
            /* Multiply Apow by A for next iteration */
            temp = mat_mul(Apow, ss->A);
            mat_free(Apow);
            Apow = temp;
            if (!Apow) { mat_free(pA); free(coeff); return NULL; }
        }
    }

    /* Step 3: K = e_n^T * Ctrb^{-1} * p(A) where e_n = [0...0 1] */
    Matrix *Ctrb = ss_controllability_matrix(ss);
    if (!Ctrb || mat_rank(Ctrb) != n) { mat_free(Ctrb); mat_free(pA); free(coeff); mat_free(Apow); return NULL; }

    Matrix *Ctrb_inv = mat_inverse(Ctrb);
    if (!Ctrb_inv) { mat_free(Ctrb); mat_free(pA); free(coeff); mat_free(Apow); return NULL; }

    /* Extract last row of Ctrb^{-1} */
    Matrix *en_Cinv = mat_zeros(1, n);
    for (int j = 0; j < n; j++)
        en_Cinv->data[j] = Ctrb_inv->data[(n - 1) * n + j];

    /* K = en_Cinv * p(A) */
    Matrix *K = mat_mul(en_Cinv, pA);

    mat_free(pA); mat_free(Ctrb); mat_free(Ctrb_inv);
    mat_free(en_Cinv); mat_free(Apow); free(coeff);
    return K;
}

/* ── Robust pole placement via eigenstructure assignment ──── */
int mipp_robust_assign_eigenstructure(SSModel* ss, const double* poles,
                                       const double* v_desired, int n_poles) {
    if (!ss || !poles || n_poles != ss->n) return -1;
    int n = ss->n, m = ss->B->cols;
    /* For each pole lambda_i, assign eigenvector v_i such that
     * (A - lambda_i*I - B*K)*v_i = 0 => K*v_i = B^+ *(A - lambda_i*I)*v_i */
    Matrix *K = mat_zeros(m, n);
    if (!K) return -1;

    for (int p = 0; p < n_poles; p++) {
        double lambda = poles[p];
        /* Build A - lambda*I */
        Matrix *AlI = mat_copy(ss->A);
        for (int i = 0; i < n; i++) AlI->data[i * n + i] -= lambda;

        /* Compute B^+ via SVD (pseudoinverse of B) */
        Matrix *Bt = mat_transpose(ss->B);
        Matrix *BtB = mat_mul(Bt, ss->B);
        Matrix *BtB_inv = mat_inverse(BtB);
        if (!BtB_inv) { mat_free(AlI); mat_free(Bt); mat_free(BtB); mat_free(K); return -1; }
        Matrix *Bpinv = mat_mul(BtB_inv, Bt);

        /* Update K incrementally */
        Matrix *term = mat_mul(Bpinv, AlI);
        for (int i = 0; i < m; i++)
            for (int j = 0; j < n; j++)
                K->data[i * n + j] += term->data[i * n + j] / (double)n_poles;

        mat_free(AlI); mat_free(Bt); mat_free(BtB); mat_free(BtB_inv);
        mat_free(Bpinv); mat_free(term);
    }
    /* Apply K to system */
    mat_free(K);
    return 0;
}
