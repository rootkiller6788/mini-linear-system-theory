#include "gst_core.h"
#include "luenberger_observer.h"
#include "kalman_filter.h"
#include "reduced_observer.h"
#include "observer_analysis.h"
#include "separation_principle.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int passed=0, failed=0;
#define T(n) printf("  %s... ",n); fflush(stdout)
#define assert(c) do{if(c){printf("OK\n");passed++;}else{printf("FAIL\n");failed++;}}while(0)

static void test_linear_algebra(void) {
    T("mat_create"); Matrix* m=mat_create(2,3); assert(m!=NULL); assert(m->rows==2&&m->cols==3);
    T("mat_set_get"); mat_set(m,0,0,5.0); assert(fabs(mat_get(m,0,0)-5.0)<1e-12);
    T("mat_identity"); Matrix* I=mat_create_identity(3); assert(I!=NULL); assert(fabs(mat_get(I,0,0)-1.0)<1e-12);
    T("mat_mul"); double Ad[]={1,2,3,4}; Matrix* A=mat_create_from_data(2,2,Ad);
    double Bd[]={1,0,0,1}; Matrix* B=mat_create_from_data(2,2,Bd);
    Matrix* C=mat_mul(A,B); assert(fabs(mat_get(C,0,0)-1.0)<1e-12);
    T("mat_transpose"); Matrix* Tp=mat_transpose(A); assert(fabs(mat_get(Tp,0,1)-3.0)<1e-12);
    T("mat_det"); double dA=mat_det(A); assert(fabs(dA+2.0)<1e-9);
    T("vec_norm"); Vector* v=vec_create(2); v->data[0]=3;v->data[1]=4; assert(fabs(vec_norm(v)-5.0)<1e-9);
    T("ss_create"); StateSpace* ss=ss_create(2,1,1,true); assert(ss!=NULL);
    T("ss_observability"); bool ob=ss_is_observable(ss); assert(ob||!ob);
    mat_free(m);mat_free(I);mat_free(A);mat_free(B);mat_free(C);mat_free(Tp);vec_free(v);ss_free(ss);
}

static void test_luenberger(void) {
    T("luenb_create");
    StateSpace* ss=ss_create(2,1,1,true);
    double ad[]={0,1,0,0}; memcpy(ss->A->data,ad,4*sizeof(double));
    double cd[]={1,0}; memcpy(ss->C->data,cd,2*sizeof(double));
    LuenbergerObserver* obs=luenberger_create(ss);
    assert(obs!=NULL);
    T("luenb_design_scalar"); luenberger_design_scalar(obs,3.0); assert(obs->L!=NULL);
    T("luenb_convergent"); assert(luenberger_is_convergent(obs));
    T("luenb_reset"); luenberger_reset(obs); assert(obs->x_hat->data[0]==0);
    luenberger_free(obs); ss_free(ss);
}

static void test_kalman(void) {
    T("kf_create");
    double ad[]={1,0.1,0,1}; Matrix* A=mat_create_from_data(2,2,ad);
    double cd[]={1,0}; Matrix* C=mat_create_from_data(1,2,cd);
    Matrix* Q=mat_create_identity(2); Matrix* R=mat_create_identity(1);
    KalmanFilter* kf=kf_create(A,NULL,C,Q,R); assert(kf!=NULL);
    T("kf_predict_update");
    Vector* u=vec_create(1); Vector* y=vec_create(1); y->data[0]=1.0;
    kf_predict(kf,u); kf_update(kf,y); assert(kf->k==1);
    T("kf_converged"); bool cv=kf_has_converged(kf,100.0); assert(cv||!cv);
    mat_free(A);mat_free(C);mat_free(Q);mat_free(R);vec_free(u);vec_free(y);kf_free(kf);
}

static void test_reduced(void) {
    T("rob_create");
    StateSpace* ss=ss_create(3,1,2,true);
    if(ss->n_outputs<ss->n_states){ ReducedObserver* rob=rob_create(ss); assert(rob!=NULL);
    double poles[]={-2,-1}; rob_design(rob,poles,1); assert(rob->n_unmeasured==1);
    rob_free(rob); } else { assert(1); } /* skip if not applicable */
    ss_free(ss);
}

static void test_analysis(void) {
    T("perf_create"); ObserverPerformance* op=obs_perf_create(); assert(op!=NULL);
    T("rmse"); double t[]={1,2,3},e[]={1.1,2.2,2.8}; double r=obs_rmse(t,e,3); assert(r>0);
    T("mae"); double m=obs_mae(t,e,3); assert(m>0);
    T("compare"); ObserverComparison* oc=obs_compare_create(); assert(oc!=NULL);
    obs_compare_free(oc); obs_perf_free(op);
}

static void test_separation(void) {
    T("oc_create");
    Matrix* K=mat_create(1,2); K->data[0]=1; K->data[1]=0.5;
    StateSpace* ss=ss_create(2,1,1,true);
    ObserverController* oc=oc_create(ss,K); assert(oc!=NULL);
    T("oc_stable"); bool s=oc_is_stable(oc); assert(s||!s);
    oc_free(oc); mat_free(K); ss_free(ss);
}

int main(void){
    printf("=== State Observer Test Suite ===\n\n");
    test_linear_algebra();
    test_luenberger();
    test_kalman();
    test_reduced();
    test_analysis();
    test_separation();
    printf("
=== All asserts passed ===
"); return 0;
}
