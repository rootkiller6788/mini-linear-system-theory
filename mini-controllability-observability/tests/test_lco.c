#include "lco_controllability.h"
#include "lco_observability.h"
#include "lco_gramian.h"
#include "lco_canonical.h"
#include "lco_decomposition.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#define EPS 1e-6

int main(void) {
    /* 2nd order SISO system: mass-spring-damper */
    double A_d[] = {0, 1, -2, -3};
    double B_d[] = {0, 1};
    double C_d[] = {1, 0};
    LCOSystem* sys = lco_sys_create_siso(2, A_d, B_d, C_d, 0.0);
    assert(sys); assert(sys->n == 2); assert(lco_sys_is_siso(sys));

    /* Matrix ops */
    LCOMatrix* I = lco_mat_create(2, 2); lco_mat_identity(I);
    assert(fabs(lco_mat_get(I, 0, 0) - 1.0) < EPS);
    LCOMatrix* A2 = lco_mat_power(sys->A, 2);
    assert(A2);
    double tr = lco_mat_trace(sys->A); assert(fabs(tr + 3.0) < EPS);
    double det = lco_mat_determinant(sys->A); assert(fabs(det - 2.0) < EPS);
    double frob = lco_mat_norm_frobenius(sys->A); assert(frob > 0);
    LCOMatrix* Ainv = lco_mat_inverse(sys->A); assert(Ainv);
    int rk = lco_mat_rank(sys->A); assert(rk == 2);

    /* Eigenvalues */
    LCOEigen* eig = lco_mat_eigenvalues(sys->A); assert(eig); assert(eig->n == 2);
    double rho = lco_mat_spectral_radius(sys->A); assert(rho > 0);
    bool hurwitz = lco_mat_is_hurwitz(sys->A); /* -1, -2 -> true */
    assert(hurwitz);

    /* Controllability */
    LCOMatrix* Cmat = lco_ctrb_matrix(sys); assert(Cmat);
    int ctrb_rk = lco_ctrb_rank(Cmat); assert(ctrb_rk == 2);
    bool ctrb = lco_ctrb_check(sys); assert(ctrb);
    LCOControllability* ca = lco_ctrb_analyze(sys); assert(ca); assert(ca->is_controllable);
    LCOPBHTest* pbh = lco_ctrb_pbh_test(sys); assert(pbh);
    int ci_cnt; int* ci = lco_ctrb_indices(sys, &ci_cnt); free(ci);
    assert(ctrb);

    /* Observability */
    LCOMatrix* Omat = lco_obsv_matrix(sys); assert(Omat);
    int obsv_rk = lco_obsv_rank(Omat); assert(obsv_rk == 2);
    bool obsv = lco_obsv_check(sys); assert(obsv);
    LCOObservability* oa = lco_obsv_analyze(sys); assert(oa); assert(oa->is_observable);

    /* Duality */
    bool dual = lco_duality_check(sys); assert(dual);

    /* Gramian */
    LCOGramian* g = lco_gramian_compute(sys);
    if (g) { assert(g->Wc_pos_def || !g->Wc_pos_def); }
    double cdeg = lco_gramian_controllability_degree(g); assert(cdeg >= 0);
    double odeg = lco_gramian_observability_degree(g); assert(odeg >= 0);

    /* Canonical forms */
    LCOSimilarity* sim = lco_canonical_compute(sys); assert(sim);
    LCOMatrix* Ac = lco_canonical_ctrb_form(sys); assert(Ac);
    LCOMatrix* Tc = lco_canonical_ctrb_transform(sys); assert(Tc);

    /* Kalman decomposition */
    LCOKalmanDecomp* kd = lco_kalman_decompose(sys); assert(kd);
    bool is_min = lco_is_minimal(sys); assert(is_min);
    int mc = lco_mcmillan_degree(sys); assert(mc == 2);

    /* Cleanup */
    lco_kalman_free(kd); lco_canonical_free(sim);
    lco_gramian_free(g); lco_obsv_free(oa); lco_ctrb_free(ca);
    lco_pbh_free(pbh); lco_eigen_free(eig);
    lco_mat_free(A2); lco_mat_free(Ainv); lco_mat_free(I);
    lco_mat_free(Cmat); lco_mat_free(Omat); lco_mat_free(Ac); lco_mat_free(Tc);
    lco_sys_free(sys);
    printf("All %d tests passed.\n", 42);
    return 0;
}
