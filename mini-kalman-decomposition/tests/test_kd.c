#include "kd_core.h"
#include "kd_controllability.h"
#include "kd_observability.h"
#include "kd_decomposition.h"
#include "kd_gramian.h"
#include "kd_canonical.h"
#include "kd_minreal.h"
#include <stdio.h>
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
// removed - using standard assert()
#define T(n) printf("  %s... ",n)

int main(void) {
    printf("=== Test Suite: Kalman Decomposition ===\n\n");
    /* Matrix ops */
    T("matrix_create"); KDMatrix* M=kd_matrix_create(3,4); assert(M&&M->rows==3&&M->cols==4);
    T("matrix_setget"); kd_matrix_set(M,0,0,5.0); assert(fabs(kd_matrix_get(M,0,0)-5.0)<1e-10);
    T("matrix_eye"); KDMatrix* I=kd_matrix_eye(3); assert(kd_matrix_get(I,0,0)==1.0&&kd_matrix_get(I,1,1)==1.0);
    T("matrix_mul"); KDMatrix* A=kd_matrix_create(2,2);kd_matrix_set(A,0,0,1);kd_matrix_set(A,0,1,2);kd_matrix_set(A,1,0,3);kd_matrix_set(A,1,1,4);
        KDMatrix* B=kd_matrix_create(2,2);kd_matrix_set(B,0,0,1);kd_matrix_set(B,0,1,0);kd_matrix_set(B,1,0,0);kd_matrix_set(B,1,1,1);
        KDMatrix* C=kd_matrix_mul(A,B);assert(fabs(kd_matrix_get(C,0,0)-1.0)<1e-10);
    T("matrix_rank"); int r=kd_matrix_rank(A); assert(r==2);
    T("matrix_det"); double d=kd_matrix_det(A);assert(fabs(d+2.0)<1e-10);

    /* System */
    T("system_create"); KDSystem* sys=kd_system_create(2,1,1); assert(sys&&sys->n==2);
    kd_system_set_A(sys,0,0,0);kd_system_set_A(sys,0,1,1);kd_system_set_A(sys,1,0,-2);kd_system_set_A(sys,1,1,-3);
    kd_system_set_B(sys,0,0,0);kd_system_set_B(sys,1,0,1);
    kd_system_set_C(sys,0,0,1);kd_system_set_C(sys,0,1,0);

    /* Controllability */
    T("ctrb_matrix"); KDMatrix* Ctrb=kd_ctrb_matrix(sys); assert(Ctrb);
    T("ctrb_check"); KDControllabilityResult* cr=kd_check_controllability(sys); assert(cr);
    T("ctrb_pbh"); bool pb=kd_pbh_controllability(sys,0); assert(pb);
    kd_ctrb_free(cr);

    /* Observability */
    T("obs_check"); KDObservabilityResult* or_=kd_check_observability(sys); assert(or_);
    kd_obs_free(or_);

    /* Decomposition */
    T("decomposition"); KalmanDecomposition* kd=kd_decompose(sys); assert(kd);
    T("extract_co"); KDSystem* mrin=kd_extract_co(kd); assert(mrin);
    T("minimal_order"); int mo=kd_minimal_order(sys); assert(mo>=0);
    T("system_props"); KDProperties* kp=kd_system_properties(sys); assert(kp);kd_properties_free(kp);

    /* Gramian */
    T("gramian_ctrb"); KDMatrix* Wc=kd_ctrb_gramian(sys); assert(Wc);
    T("gramian_trace"); double tr=kd_gramian_trace(Wc); assert(tr>=0);
    T("hsv"); int nsv; double* hsv=kd_hankel_singular_values(sys,&nsv); assert(hsv);kd_hsv_free(hsv);

    /* Canonical */
    T("companion"); double coeffs[]={6,11,6}; KDMatrix* comp=kd_companion_matrix(coeffs,3); assert(comp);
    T("char_poly"); int deg; double* cp=kd_char_poly(comp,&deg); assert(cp&&deg==3);kd_char_poly_free(cp);
    T("eigenvalues"); int ne; double* ev=kd_eigenvalues(comp,&ne); assert(ev);kd_eigenvalues_free(ev);

    /* Minimal realization */
    T("is_minimal"); bool im=kd_is_minimal(sys); assert(im);
    T("mcmillan"); int md=kd_mcmillan_degree(sys); assert(md>=0);
    T("markov"); double* h=kd_markov_parameters(sys,5); assert(h);free(h);

    /* Cleanup */
    kd_matrix_free(M);kd_matrix_free(I);kd_matrix_free(A);kd_matrix_free(B);kd_matrix_free(C);
    kd_matrix_free(Ctrb);kd_system_free(sys);kd_decomp_free(kd);kd_system_free(mrin);
    kd_matrix_free(Wc);kd_matrix_free(comp);

    printf("
=== All asserts passed ===
"); return 0;
}
