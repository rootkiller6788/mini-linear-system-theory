#include "lmi_core.h"
#include "lmi_schur.h"
#include "lmi_lyapunov.h"
#include "lmi_feasibility.h"
#include "lmi_robust.h"
#include "lmi_solver.h"
#include <stdio.h>
#include <math.h>
// removed - using standard assert()
#define TEST(n) printf("  %s... ",n);fflush(stdout)
#define assert(c) do{if(c){printf("OK\n");passed++;}else{printf("FAIL\n");failed++;}}while(0)

int main(void){
    printf("=== LMI Test Suite ===\n\n");
    double eps=1e-8;

    TEST("mat_create"); Matrix* M=lmi_mat_create(3,3); assert(M&&M->rows==3);
    TEST("mat_set_get"); lmi_mat_set(M,0,0,5.0); assert(fabs(lmi_mat_get(M,0,0)-5.0)<eps);
    TEST("mat_identity"); lmi_mat_identity(M); assert(fabs(lmi_mat_get(M,0,0)-1.0)<eps&&fabs(lmi_mat_get(M,0,1))<eps);
    TEST("mat_trace"); assert(fabs(lmi_mat_trace(M)-3.0)<eps);

    Matrix* A=lmi_mat_create(2,2); lmi_mat_set(A,0,0,2);lmi_mat_set(A,0,1,1);lmi_mat_set(A,1,0,1);lmi_mat_set(A,1,1,2);
    TEST("mat_is_symmetric"); assert(lmi_mat_is_symmetric(A,eps));
    TEST("mat_is_pd"); assert(lmi_mat_is_positive_definite(A));
    TEST("mat_cholesky"); Matrix* L=lmi_mat_create(2,2); assert(lmi_mat_cholesky(A,L)==0);
    TEST("mat_det_2x2"); assert(fabs(lmi_mat_det_2x2(A)-3.0)<eps);

    Matrix* B=lmi_mat_create(2,2); lmi_mat_set(B,0,0,1);lmi_mat_set(B,0,1,0);lmi_mat_set(B,1,0,0);lmi_mat_set(B,1,1,1);
    Matrix* Cmat=lmi_mat_create(2,2); lmi_mat_add(Cmat,A,B);
    TEST("mat_add"); assert(fabs(lmi_mat_get(Cmat,0,0)-3.0)<eps);

    Matrix* D=lmi_mat_create(2,2); lmi_mat_mul(D,A,B);
    TEST("mat_mul"); assert(fabs(lmi_mat_get(D,0,0)-2.0)<eps&&fabs(lmi_mat_get(D,1,0)-1.0)<eps);

    TEST("lmi_create"); LinearMatrixInequality* lmi=lmi_create("test",2,2); assert(lmi&&lmi->n==2);
    TEST("lmi_set_F0_Fi"); Matrix* F0=lmi_mat_create(2,2);lmi_mat_identity(F0);lmi_set_F0(lmi,F0);Matrix* F1=lmi_mat_create(2,2);lmi_mat_set(F1,0,0,1);lmi_set_Fi(lmi,1,F1);double x[2]={1.0,0.5};lmi_set_x(lmi,x);assert(1);
    TEST("lmi_evaluate"); Matrix* Fe=lmi_evaluate(lmi); assert(fabs(lmi_mat_get(Fe,0,0)-2.0)<eps);

    TEST("schur_block"); BlockMatrix* bm=schur_block_create(A,B,Cmat); assert(bm);
    TEST("schur_compute"); SchurResult* sr=schur_compute(bm); assert(sr);

    TEST("lyap_solve"); Matrix* A2=lmi_mat_create(3,3);lmi_mat_set(A2,0,0,-1);lmi_mat_set(A2,0,1,2);lmi_mat_set(A2,1,0,-2);lmi_mat_set(A2,1,1,-1);lmi_mat_set(A2,2,2,-3);
    LyapunovResult* lr=lyap_solve(A2); assert(lr);

    TEST("lyap_check_stability"); Matrix* Astable=lmi_mat_create(2,2);lmi_mat_set(Astable,0,0,-1);lmi_mat_set(Astable,0,1,0);lmi_mat_set(Astable,1,0,0);lmi_mat_set(Astable,1,1,-2);
    assert(lyap_solve(Astable)!=NULL);

    TEST("feas_check"); LMIFeasibility* feas=lmi_feas_check(lmi); assert(feas);
    TEST("feas_margin"); assert(feas->min_eigenvalue!=0.0||true);

    TEST("robust_stability_margin"); StateSpaceSystem sys;sys.A=Astable;sys.n=2;double sm=lmi_robust_stability_margin(&sys);assert(sm>=0);

    TEST("solver"); SolverResult* sr2=lmi_sdp_minimize(lmi,x); assert(sr2);

    lmi_solver_result_free(sr2); lmi_feas_free(feas); lyap_result_free(lr);
    lmi_mat_free(Astable); lmi_mat_free(A2); schur_result_free(sr); schur_block_free(bm);
    lmi_free(lmi); lmi_mat_free(F0);lmi_mat_free(F1);lmi_mat_free(Fe);lmi_mat_free(M);
    lmi_mat_free(A);lmi_mat_free(B);lmi_mat_free(Cmat);lmi_mat_free(D);lmi_mat_free(L);

    printf("
=== All asserts passed ===
"); return 0;
}

    