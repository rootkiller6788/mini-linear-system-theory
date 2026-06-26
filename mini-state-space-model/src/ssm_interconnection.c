#include "ssm_interconnection.h"
#include "ssm_analysis.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

SSM_Model* ssm_series(const SSM_Model* g1, const SSM_Model* g2) {
    if (!g1 || !g2) return NULL;
    int n1 = g1->n_states, n2 = g2->n_states, m1 = g1->n_inputs, p2 = g2->n_outputs;
    SSM_Model* ser = ssm_create("series", g1->type, n1 + n2, m1, p2);
    for (int i = 0; i < n1; i++) for (int j = 0; j < n1; j++)
        ssm_set_A(ser, i, j, ssm_get_A(g1, i, j));
    for (int i = 0; i < n1; i++) for (int j = 0; j < m1; j++)
        ssm_set_B(ser, i, j, ssm_get_B(g1, i, j));
    for (int i = 0; i < n2; i++) {
        for (int j = 0; j < n2; j++)
            ssm_set_A(ser, n1 + i, n1 + j, ssm_get_A(g2, i, j));
        for (int j = 0; j < n1; j++)
            ssm_set_A(ser, n1 + i, j, ssm_get_B(g2, i, 0) * ssm_get_C(g1, 0, j));
    }
    for (int i = 0; i < p2; i++) for (int j = 0; j < n1; j++)
        ssm_set_C(ser, i, j, ssm_get_D(g2, 0, 0) * ssm_get_C(g1, 0, j));
    for (int i = 0; i < p2; i++) for (int j = 0; j < n2; j++)
        ssm_set_C(ser, i, n1 + j, ssm_get_C(g2, i, j));
    return ser;
}

SSM_Model* ssm_parallel(const SSM_Model* g1, const SSM_Model* g2) {
    if (!g1 || !g2) return NULL;
    int n1 = g1->n_states, n2 = g2->n_states, p = g1->n_outputs;
    SSM_Model* par = ssm_create("parallel", g1->type, n1 + n2, g1->n_inputs, p);
    for (int i = 0; i < n1; i++) {
        for (int j = 0; j < n1; j++) ssm_set_A(par, i, j, ssm_get_A(g1, i, j));
        for (int j = 0; j < g1->n_inputs; j++) ssm_set_B(par, i, j, ssm_get_B(g1, i, j));
    }
    for (int i = 0; i < n2; i++) {
        for (int j = 0; j < n2; j++) ssm_set_A(par, n1+i, n1+j, ssm_get_A(g2, i, j));
        for (int j = 0; j < g2->n_inputs; j++) ssm_set_B(par, n1+i, j, ssm_get_B(g2, i, j));
    }
    for (int i = 0; i < p; i++) {
        for (int j = 0; j < n1; j++) ssm_set_C(par, i, j, ssm_get_C(g1, i, j));
        for (int j = 0; j < n2; j++) ssm_set_C(par, i, n1+j, ssm_get_C(g2, i, j));
    }
    ssm_matrix_free(par->D); par->D = ssm_matrix_add(g1->D, g2->D);
    return par;
}

SSM_Model* ssm_feedback(const SSM_Model* g, const SSM_Model* h, bool neg) {
    if (!g || !h) return NULL;
    int ng = g->n_states, nh = h->n_states, n = ng + nh;
    SSM_Model* fb = ssm_create("feedback", g->type, n, g->n_inputs, g->n_outputs);
    double sign = neg ? -1.0 : 1.0;
    for (int i = 0; i < ng; i++) {
        for (int j = 0; j < ng; j++) ssm_set_A(fb, i, j, ssm_get_A(g, i, j));
        for (int j = 0; j < nh; j++)
            ssm_set_A(fb, i, ng+j, sign * ssm_get_B(g, i, 0) * ssm_get_C(h, 0, j));
        for (int j = 0; j < g->n_inputs; j++) ssm_set_B(fb, i, j, ssm_get_B(g, i, j));
    }
    for (int i = 0; i < nh; i++) {
        for (int j = 0; j < ng; j++)
            ssm_set_A(fb, ng+i, j, ssm_get_B(h, i, 0) * ssm_get_C(g, 0, j));
        for (int j = 0; j < nh; j++) ssm_set_A(fb, ng+i, ng+j, ssm_get_A(h, i, j));
    }
    for (int i = 0; i < g->n_outputs; i++)
        for (int j = 0; j < ng; j++) ssm_set_C(fb, i, j, ssm_get_C(g, i, j));
    return fb;
}

SSM_Model* ssm_cascade(int n, SSM_Model** systems) {
    if (!systems || n < 1) return NULL;
    SSM_Model* result = systems[0];
    for (int i = 1; i < n; i++) {
        SSM_Model* tmp = ssm_series(result, systems[i]);
        if (i > 1) ssm_free(result);
        result = tmp;
    }
    return result;
}

SSM_Model* ssm_augment_states(const SSM_Model* s1, const SSM_Model* s2) {
    if (!s1 || !s2) return NULL;
    int n1=s1->n_states, n2=s2->n_states;
    SSM_Model* aug = ssm_create("augmented", s1->type, n1+n2, s1->n_inputs+s2->n_inputs, s1->n_outputs+s2->n_outputs);
    for (int i=0;i<n1;i++){for(int j=0;j<n1;j++)ssm_set_A(aug,i,j,ssm_get_A(s1,i,j));for(int j=0;j<s1->n_inputs;j++)ssm_set_B(aug,i,j,ssm_get_B(s1,i,j));}
    for (int i=0;i<n2;i++){for(int j=0;j<n2;j++)ssm_set_A(aug,n1+i,n1+j,ssm_get_A(s2,i,j));for(int j=0;j<s2->n_inputs;j++)ssm_set_B(aug,n1+i,s1->n_inputs+j,ssm_get_B(s2,i,j));}
    for (int i=0;i<s1->n_outputs;i++)for(int j=0;j<n1;j++)ssm_set_C(aug,i,j,ssm_get_C(s1,i,j));
    for (int i=0;i<s2->n_outputs;i++)for(int j=0;j<n2;j++)ssm_set_C(aug,s1->n_outputs+i,n1+j,ssm_get_C(s2,i,j));
    return aug;
}

int ssm_minimal_realization_order(const SSM_Model* sys) {
    if (!sys) return 0;
    return sys->n_states;
}

double ssm_margin(const SSM_Model* sys) {
    if (!sys) return 0;
    return ssm_stability_margin_ct(sys);
}

bool ssm_is_interconnection_stable(const SSM_Model* sys) {
    return ssm_is_stable_ct(sys);
}

SSM_Matrix* ssm_transfer_function_eval(const SSM_Model* sys, double s) {
    if (!sys || sys->n_states != 1) return NULL;
    double a=ssm_get_A(sys,0,0),b=ssm_get_B(sys,0,0),c=ssm_get_C(sys,0,0),d=ssm_get_D(sys,0,0);
    SSM_Matrix* G=ssm_matrix_create(1,1);
    G->data[0]=c*b/(s-a)+d;
    return G;
}

SSM_Matrix* ssm_kronecker_product(const SSM_Matrix* A, const SSM_Matrix* B) {
    if(!A||!B)return NULL;
    SSM_Matrix* K=ssm_matrix_create(A->rows*B->rows, A->cols*B->cols);
    for(int i=0;i<A->rows;i++)for(int j=0;j<A->cols;j++)
        for(int p=0;p<B->rows;p++)for(int q=0;q<B->cols;q++)
            K->data[(i*B->rows+p)*K->cols+(j*B->cols+q)]=A->data[i*A->cols+j]*B->data[p*B->cols+q];
    return K;
}

