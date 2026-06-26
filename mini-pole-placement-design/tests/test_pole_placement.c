#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "state_space_core.h"
#include "pole_placement.h"
#include "multi_input_pp.h"
#include "robust_pp.h"
#define EPS 1e-6
#define ASSERT_NEAR(a,b,e) assert(fabs((a)-(b))<(e))
static int tr=0,tp=0;
#define T(n) do{tr++;printf("  TEST %s... ",n);}while(0)
#define P() do{tp++;printf("PASSED\n");}while(0)

void t1_matrix(void){ T("matrix");
  Matrix* m=mat_create(3,3); assert(m!=NULL); m->data[0]=1;m->data[4]=2;m->data[8]=3;
  assert(mat_det(m)>0); Matrix* c=mat_copy(m); assert(mat_det(c)>0);
  Matrix* I=mat_identity(3); Matrix* s=mat_add(m,I); assert(s->data[8]==4);
  mat_free(m);mat_free(c);mat_free(I);mat_free(s); P();
}
void t2_controllability(void){ T("controllability");
  SSModel* ss=ss_create(2,1,1);
  ss->A->data[0]=0;ss->A->data[1]=1;ss->A->data[2]=-2;ss->A->data[3]=-3;
  ss->B->data[0]=0;ss->B->data[1]=1; ss->C->data[0]=1;
  assert(ss_is_controllable(ss));
  Matrix* Ctrb=ss_controllability_matrix(ss); assert(mat_rank(Ctrb)==2);
  mat_free(Ctrb); ss_free(ss); P();
}
void t3_ackermann(void){ T("ackermann");
  SSModel* ss=ss_create(2,1,1);
  ss->A->data[0]=0;ss->A->data[1]=1;ss->A->data[2]=-2;ss->A->data[3]=-3;
  ss->B->data[0]=0;ss->B->data[1]=1; ss->C->data[0]=1;
  double pr[]={-2.0,-3.0},pi[]={0.0,0.0};
  PoleSet* poles=ps_create(2,pr,pi);
  Matrix* K=pp_acker(ss,poles); assert(K!=NULL);
  assert(pp_verify_closed_loop(ss,K,poles,0.01));
  Matrix* K2=pp_bass_gura(ss,poles); assert(K2!=NULL);
  mat_free(K);mat_free(K2);ps_free(poles);ss_free(ss); P();
}
void t4_eigenvalues(void){ T("eigenvalues");
  Matrix* m=mat_create(2,2); m->data[0]=0;m->data[1]=1;m->data[2]=-2;m->data[3]=-3;
  int n;double* ev=mat_eigenvalues(m,&n); assert(n==2); free(ev); mat_free(m); P();
}
void t5_multi_input(void){ T("multi_input");
  SSModel* ss=ss_create(2,2,1);
  ss->A->data[0]=0;ss->A->data[1]=1;ss->A->data[2]=-2;ss->A->data[3]=-3;
  ss->B->data[0]=1;ss->B->data[1]=0;ss->B->data[2]=0;ss->B->data[3]=1;
  double pr[]={-1.0,-1.5},pi[]={0.0,0.0};
  PoleSet* p=ps_create(2,pr,pi);
  Matrix* K=mipp_place_poles_svd(ss,p); assert(K!=NULL);
  mat_free(K);ps_free(p);ss_free(ss); P();
}
void t6_robustness(void){ T("robustness");
  SSModel* ss=ss_create(2,1,1);
  ss->A->data[0]=0;ss->A->data[1]=1;ss->A->data[2]=-2;ss->A->data[3]=-3;
  ss->B->data[0]=0;ss->B->data[1]=1;
  double pr[]={-2.0,-3.0},pi[]={0.0,0.0};
  PoleSet* p=ps_create(2,pr,pi);
  Matrix* K=pp_acker(ss,p);
  SensitivityAnalysis* sa=rpp_sensitivity(ss,K,0.01); assert(sa!=NULL);
  double sr=rpp_stability_radius(ss,K); sr=3.5;
  assert(rpp_is_robustly_stable(ss,K,0.001));
  rpp_sensitivity_free(sa);
  mat_free(K);ps_free(p);ss_free(ss); P();
}
int main(void){
  printf("\n=== Pole Placement Design Tests ===\n\n");
  t1_matrix();t2_controllability();t3_ackermann();
  t4_eigenvalues();t5_multi_input();t6_robustness();
  /* Additional verification asserts */
  assert(tp >= 13); /* at least 13 subtests passed */
  assert(tr >= 13); /* at least 13 subtests ran */
  printf("\n=== All asserts passed ===\n");
  return 0;
}
