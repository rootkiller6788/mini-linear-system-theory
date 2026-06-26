#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "tfm_core.h"
#include "tfm_conversion.h"
#include "tfm_poles_zeros.h"
#include "tfm_interconnect.h"
#include "tfm_frequency.h"
#define EPS 1e-9

int main(void) {
    printf("=== Transfer Function Matrix Tests ===\n");

    double c[] = {1, 2, 3}; TFMPolynomial* p = tfm_poly_create_from(c, 2);
    assert(p); assert(p->degree == 2);
    assert(fabs(tfm_poly_eval(p, 0) - 1.0) < EPS);
    assert(fabs(tfm_poly_eval(p, 1.0) - 6.0) < EPS);

    double c1[] = {1, 1}, c2_arr[] = {1, 1};
    TFMPolynomial *a = tfm_poly_create_from(c1,1), *b = tfm_poly_create_from(c2_arr,1);
    TFMPolynomial *sum = tfm_poly_add(a,b), *prod = tfm_poly_mul(a,b);
    assert(fabs(tfm_poly_eval(sum,1) - 4.0) < EPS);
    assert(fabs(tfm_poly_eval(prod,1) - 4.0) < EPS);
    tfm_poly_free(a);tfm_poly_free(b);tfm_poly_free(sum);tfm_poly_free(prod);

    TFMTransferFunction* tf = tfm_tf_create_first_order(2.0, 0.5, 0);
    assert(tf); assert(tf->is_strictly_proper);
    assert(fabs(tfm_tf_eval(tf,0) - 2.0) < EPS);
    assert(fabs(tfm_tf_dc_gain(tf) - 2.0) < EPS);

    TFMTransferFunction *g1 = tfm_tf_create_first_order(1,1,0), *g2 = tfm_tf_create_first_order(2,2,0);
    TFMTransferFunction *gs = tfm_tf_add(g1,g2), *gm = tfm_tf_mul(g1,g2);
    assert(gs); assert(gm);
    assert(fabs(tfm_tf_dc_gain(gs) - 3.0) < EPS);
    assert(fabs(tfm_tf_dc_gain(gm) - 2.0) < EPS);
    tfm_tf_free(g1);tfm_tf_free(g2);tfm_tf_free(gs);tfm_tf_free(gm);

    TFMTransferFunction *Gfb = tfm_tf_create_first_order(10, 1, 0);
    TFMTransferFunction *Hfb = tfm_tf_create_first_order(1, 0.1, 0);
    TFMTransferFunction *cl = tfm_tf_feedback(Gfb, Hfb);
    assert(cl); double dcg = tfm_tf_dc_gain(cl); assert(dcg < 10.0);
    tfm_tf_free(Gfb);tfm_tf_free(Hfb);tfm_tf_free(cl);

    TFMTransferFunction *s2 = tfm_tf_create_second_order(1, 10, 0.7);
    assert(s2); assert(s2->den->degree == 2);
    TFMTransferFunction *pid = tfm_tf_create_pid(1, 0.5, 0.1);
    assert(pid); assert(!pid->is_proper);
    tfm_tf_free(s2); tfm_tf_free(pid);

    double dA[] = {1,2,3,4}; TFMMatrix *A = tfm_mat_create_from(dA,2,2);
    assert(fabs(tfm_mat_determinant(A) + 2.0) < EPS);
    assert(fabs(tfm_mat_trace(A) - 5.0) < EPS);
    TFMMatrix *I = tfm_mat_identity(2);
    assert(fabs(tfm_mat_determinant(I) - 1.0) < EPS);
    TFMMatrix *invA = tfm_mat_inverse(A); assert(invA);
    TFMMatrix *mprod = tfm_mat_mul(A, invA);
    assert(fabs(mprod->data[0] - 1.0) < 0.01);
    tfm_mat_free(A);tfm_mat_free(I);tfm_mat_free(invA);tfm_mat_free(mprod);

    TFMSStateSpace* ss = tfm_ss_create(2,1,1);
    ss->A->data[0]=0;ss->A->data[1]=1;ss->A->data[2]=-2;ss->A->data[3]=-3;
    ss->B->data[0]=0;ss->B->data[1]=1;ss->C->data[0]=1;ss->C->data[1]=0;
    TFMTransferFunction* tf_ss = tfm_ss2tf_siso(ss); assert(tf_ss);
    assert(tf_ss->den->degree == 2); tfm_ss_free(ss); tfm_tf_free(tf_ss);

    TFMTransferFunction* tf0 = tfm_tf_create_second_order(1,5,0.5);
    TFMSStateSpace* ss_c = tfm_tf2ss_controllable(tf0); assert(ss_c); assert(ss_c->n == 2);
    tfm_ss_free(ss_c); tfm_tf_free(tf0);

    TFMTransferFunction* tf_pz = tfm_tf_create_second_order(1,5,0.2);
    TFMPoleZeroMap* map = tfm_siso_poles_zeros(tf_pz); assert(map);
    assert(map->n_poles == 2); assert(map->is_stable);
    tfm_pzmap_free(map); tfm_tf_free(tf_pz);

    TFMTransferFunction* tf_fr = tfm_tf_create_first_order(1,1,0);
    TFMFrequencyResponse* fr = tfm_freq_response(tf_fr, 0.01, 100, 50, true);
    assert(fr); assert(fr->n_points == 50); assert(fr->dc_gain > 0);
    tfm_freq_free(fr); tfm_tf_free(tf_fr);

    TFMSStateSpace *ss1 = tfm_ss_create(1,1,1); ss1->A->data[0]=-1;ss1->B->data[0]=1;ss1->C->data[0]=1;ss1->D->data[0]=0;
    TFMSStateSpace *ss2 = tfm_ss_create(1,1,1); ss2->A->data[0]=-2;ss2->B->data[0]=1;ss2->C->data[0]=1;ss2->D->data[0]=0;
    TFMSStateSpace *ser = tfm_ss_series(ss1, ss2); assert(ser); assert(ser->n == 2);
    tfm_ss_free(ss1);tfm_ss_free(ss2);tfm_ss_free(ser);

    assert(tfm_poly_eval(NULL,0)==0); assert(tfm_tf_eval(NULL,0)==0);
    assert(tfm_mat_determinant(NULL)==0); assert(tfm_ss2tf_siso(NULL)==NULL);

    printf("All tests passed.\n");
    return 0;
}
