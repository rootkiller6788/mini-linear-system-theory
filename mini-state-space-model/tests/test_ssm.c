#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "ssm_core.h"
#include "ssm_analysis.h"
#include "ssm_transformation.h"
#include "ssm_discretization.h"

#define EPS 1e-6
static int tr=0,tp=0;
#define T(n) do{tr++;printf("  %s... ",n);fflush(stdout);}while(0)
#define P() do{tp++;printf("PASSED\n");fflush(stdout);}while(0)
#define AN(a,b,e) do{double d=fabs((a)-(b));if(d>(e)){printf("FAIL:%.10f!=%.10f\n",(double)(a),(double)(b));assert(d<=(e));}}while(0)

void t_matrix(void) { T("matrix");
    SSM_Matrix* m = ssm_matrix_create(2,3); assert(m); assert(m->rows==2&&m->cols==3);
    ssm_matrix_set(m,0,0,1.0); ssm_matrix_set(m,1,2,5.0);
    AN(ssm_matrix_get(m,0,0),1.0,EPS); AN(ssm_matrix_get(m,1,2),5.0,EPS);
    SSM_Matrix* e = ssm_matrix_eye(3); assert(e);
    AN(ssm_matrix_get(e,0,0),1.0,EPS); AN(ssm_matrix_get(e,2,2),1.0,EPS);
    SSM_Matrix* a = ssm_matrix_copy(m); SSM_Matrix* s = ssm_matrix_add(m,a);
    AN(ssm_matrix_get(s,0,0),2.0,EPS); AN(ssm_matrix_get(s,1,2),10.0,EPS);
    ssm_matrix_free(m); ssm_matrix_free(e); ssm_matrix_free(a); ssm_matrix_free(s); P(); }

void t_det(void) { T("det");
    SSM_Matrix* m = ssm_matrix_eye(2); AN(ssm_matrix_det_2x2(m),1.0,EPS); ssm_matrix_free(m);
    m = ssm_matrix_create(2,2);
    ssm_matrix_set(m,0,0,1); ssm_matrix_set(m,0,1,2);
    ssm_matrix_set(m,1,0,3); ssm_matrix_set(m,1,1,4);
    AN(ssm_matrix_det_2x2(m),-2.0,EPS); ssm_matrix_free(m); P(); }

void t_create(void) { T("create");
    SSM_Model* s = ssm_create("test",SSM_CONTINUOUS,2,1,1);
    assert(s); assert(s->n_states==2); assert(ssm_is_SISO(s)); ssm_free(s); P(); }

void t_integrator(void) { T("integrator");
    SSM_Model* s = ssm_integrator("int");
    AN(ssm_get_A(s,0,0),0.0,EPS); AN(ssm_get_B(s,0,0),1.0,EPS);
    AN(ssm_get_C(s,0,0),1.0,EPS);
    double u=1.0; ssm_step_ct(s,&u,0.1); AN(s->x[0],0.1,EPS); ssm_free(s); P(); }

void t_first_order(void) { T("first_order");
    SSM_Model* s = ssm_first_order("fo",2.0,1.0); AN(ssm_get_A(s,0,0),-0.5,EPS);
    double u=1.0; ssm_step_ct(s,&u,0.1); assert(s->x[0] > 0); ssm_free(s); P(); }

void t_eigen(void) { T("eigen");
    SSM_Model* s = ssm_first_order("t",1.0,1.0);
    SSM_EigenResult* e = ssm_eigen(s); assert(e);
    AN(e->eigenvalues[0].real,-1.0,EPS); assert(e->is_stable_ct);
    ssm_eigen_free(e); ssm_free(s); P(); }

void t_eigen_2x2(void) { T("eigen_2x2");
    SSM_Model* s = ssm_second_order("so",1.0,0.5,1.0);
    SSM_EigenResult* e = ssm_eigen(s); assert(e); assert(e->n_values==2);
    assert(e->eigenvalues[0].is_complex); assert(e->is_stable_ct);
    double w = ssm_natural_frequency(&e->eigenvalues[0]); assert(w > 0);
    ssm_eigen_free(e); ssm_free(s); P(); }

void t_stability(void) { T("stability");
    SSM_Model* stable = ssm_first_order("s",1.0,1.0); assert(ssm_is_stable_ct(stable));
    SSM_Model* intg = ssm_integrator("i"); assert(!ssm_is_stable_ct(intg));
    ssm_free(stable); ssm_free(intg); P(); }

void t_step(void) { T("step");
    SSM_Model* s = ssm_first_order("t",1.0,1.0);
    SSM_Response* r = ssm_step_response(s,5.0,0.1,0); assert(r); assert(r->n_points>10);
    SSM_StepInfo info = ssm_step_info(r); assert(info.steady_state_value > 0.5);
    ssm_response_free(r); ssm_free(s); P(); }

void t_dc_gain(void) { T("dc_gain");
    SSM_Model* s = ssm_first_order("t",1.0,1.0);
    double g = ssm_dc_gain_SISO(s); AN(g,1.0,EPS); ssm_free(s); P(); }

void t_ctrb(void) { T("ctrb");
    SSM_Model* s = ssm_integrator("i"); assert(ssm_is_controllable(s));
    SSM_Model* s2 = ssm_second_order("so",1.0,0.7,1.0);
    assert(ssm_is_controllable(s2)); ssm_free(s); ssm_free(s2); P(); }

void t_obsv(void) { T("obsv");
    SSM_Model* s = ssm_integrator("i"); assert(ssm_is_observable(s)); ssm_free(s); P(); }

void t_c2d(void) { T("c2d");
    SSM_Model* ct = ssm_first_order("ct",1.0,1.0);
    SSM_Model* dt = ssm_c2d_zoh(ct,0.1); assert(dt); assert(dt->type==SSM_DISCRETE);
    AN(dt->dt,0.1,EPS); ssm_free(ct); ssm_free(dt); P(); }

void t_matrix_exp(void) { T("matrix_exp");
    SSM_Matrix* A = ssm_matrix_create(1,1); ssm_matrix_set(A,0,0,-1.0);
    SSM_Matrix* E = ssm_matrix_exp(A,1.0); assert(E);
    AN(E->data[0],exp(-1.0),0.01); ssm_matrix_free(A); ssm_matrix_free(E); P(); }

void t_trace(void) { T("trace");
    SSM_Matrix* m = ssm_matrix_create(3,3);
    ssm_matrix_set(m,0,0,1); ssm_matrix_set(m,1,1,2); ssm_matrix_set(m,2,2,3);
    AN(ssm_matrix_trace(m),6.0,EPS); ssm_matrix_free(m); P(); }

void t_di(void) { T("double_integrator");
    SSM_Model* s = ssm_double_integrator("di"); assert(s->n_states==2);
    double u=1.0; ssm_step_ct(s,&u,0.1); ssm_step_ct(s,&u,0.1);
    assert(s->x[0]>0); assert(s->x[1]>0); ssm_free(s); P(); }

int main(void) {
    printf("\n=== State-Space Model Tests ===\n\n");
    t_matrix(); t_det(); t_create(); t_integrator(); t_first_order();
    t_eigen(); t_eigen_2x2(); t_stability(); t_step(); t_dc_gain();
    t_ctrb(); t_obsv(); t_c2d(); t_matrix_exp(); t_trace(); t_di();
    printf("\n=== Results: %d/%d ===\n", tp, tr);
    return (tp==tr)?0:1;
}
