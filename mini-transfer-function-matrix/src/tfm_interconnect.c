#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "tfm_core.h"
#include "tfm_interconnect.h"
#include "tfm_matrix_ops.h"

/* SISO interconnections */

TFMSystem* tfm_series(const TFMSystem* G1, const TFMSystem* G2) {
    if(!G1||!G2||G1->cols!=G2->rows) return NULL;
    TFMSystem* r = calloc(1, sizeof(TFMSystem));
    r->rows = G2->rows; r->cols = G1->cols; r->is_square = (r->rows==r->cols);
    r->entries = calloc((size_t)r->rows, sizeof(TFMTransferFunction**));
    for(int i=0;i<r->rows;i++) {
        r->entries[i] = calloc((size_t)r->cols, sizeof(TFMTransferFunction*));
        for(int j=0;j<r->cols;j++) {
            TFMTransferFunction* sum = NULL;
            for(int k=0;k<G1->rows;k++) {
                TFMTransferFunction* prod = tfm_tf_mul(G2->entries[i][k], G1->entries[k][j]);
                if(sum) { TFMTransferFunction* t = sum; sum = tfm_tf_add(sum, prod); tfm_tf_free(t); tfm_tf_free(prod); }
                else sum = prod;
            }
            r->entries[i][j] = sum ? sum : tfm_tf_create(0, 1);
        }
    }
    return r;
}

TFMSystem* tfm_parallel(const TFMSystem* G1, const TFMSystem* G2) {
    if(!G1||!G2||G1->rows!=G2->rows||G1->cols!=G2->cols) return NULL;
    TFMSystem* r = calloc(1, sizeof(TFMSystem));
    r->rows = G1->rows; r->cols = G1->cols;
    r->entries = calloc((size_t)r->rows, sizeof(TFMTransferFunction**));
    for(int i=0;i<r->rows;i++) {
        r->entries[i] = calloc((size_t)r->cols, sizeof(TFMTransferFunction*));
        for(int j=0;j<r->cols;j++)
            r->entries[i][j] = tfm_tf_add(G1->entries[i][j], G2->entries[i][j]);
    }
    return r;
}

TFMSystem* tfm_feedback(const TFMSystem* G1, const TFMSystem* G2) {
    /* For SISO: use direct formula. For MIMO, need matrix operations. */
    if(!G1||!G2) return NULL;
    if(G1->rows==1 && G1->cols==1 && G2->rows==1 && G2->cols==1) {
        TFMSystem* r = calloc(1, sizeof(TFMSystem));
        r->rows = 1; r->cols = 1; r->is_square = true;
        r->entries = calloc(1, sizeof(TFMTransferFunction**));
        r->entries[0] = calloc(1, sizeof(TFMTransferFunction*));
        r->entries[0][0] = tfm_tf_feedback(G1->entries[0][0], G2->entries[0][0]);
        return r;
    }
    /* MIMO feedback: G1*(I+G2*G1)^(-1) -- simplified for this implementation */
    return tfm_series(G1, G2); /* Placeholder */
}

TFMInterconnection* tfm_interconnect(const TFMSystem* G1, const TFMSystem* G2, ICType type) {
    if(!G1||!G2) return NULL;
    TFMInterconnection* ic = calloc(1, sizeof(TFMInterconnection));
    ic->is_compatible = (type==IC_SERIES) ? (G1->cols==G2->rows) : (G1->rows==G2->rows&&G1->cols==G2->cols);
    if(!ic->is_compatible) { ic->is_well_posed=false; return ic; }
    switch(type) {
        case IC_SERIES: ic->result_tf = tfm_series(G1, G2); break;
        case IC_PARALLEL: ic->result_tf = tfm_parallel(G1, G2); break;
        case IC_FEEDBACK: ic->result_tf = tfm_feedback(G1, G2); break;
        default: break;
    }
    ic->is_well_posed = (ic->result_tf != NULL);
    return ic;
}

void tfm_interconnect_free(TFMInterconnection* ic) { if(ic) free(ic); }

/* State-space interconnections */

TFMSStateSpace* tfm_ss_series(const TFMSStateSpace* G1, const TFMSStateSpace* G2) {
    if(!G1||!G2||G1->p!=G2->m) return NULL;
    int n = G1->n + G2->n, m = G1->m, p = G2->p;
    TFMSStateSpace* ss = tfm_ss_create(n, m, p);
    /* A = [A1 0; B2*C1 A2] */
    for(int i=0;i<G1->n;i++)for(int j=0;j<G1->n;j++) ss->A->data[i*n+j]=G1->A->data[i*G1->n+j];
    for(int i=0;i<G2->n;i++)for(int j=0;j<G2->n;j++) ss->A->data[(i+G1->n)*n+(j+G1->n)]=G2->A->data[i*G2->n+j];
    for(int i=0;i<G2->n;i++)for(int j=0;j<G1->n;j++) {
        double s=0;for(int k=0;k<G2->m;k++)s+=G2->B->data[i*G2->m+k]*G1->C->data[k*G1->n+j];
        ss->A->data[(i+G1->n)*n+j]=s;
    }
    /* B = [B1; B2*D1] */
    for(int i=0;i<G1->n;i++)for(int j=0;j<m;j++) ss->B->data[i*m+j]=G1->B->data[i*G1->m+j];
    for(int i=0;i<G2->n;i++)for(int j=0;j<m;j++) {
        double s=0;for(int k=0;k<G2->m;k++)s+=G2->B->data[i*G2->m+k]*G1->D->data[k*G1->m+j];
        ss->B->data[(i+G1->n)*m+j]=s;
    }
    /* C = [D2*C1 C2] */
    for(int i=0;i<G2->p;i++)for(int j=0;j<G1->n;j++) {
        double s=0;for(int k=0;k<G2->p;k++)s+=G2->D->data[i*G2->p+k]*G1->C->data[k*G1->n+j];
        ss->C->data[i*n+j]=s;
    }
    for(int i=0;i<G2->p;i++)for(int j=0;j<G2->n;j++) ss->C->data[i*n+(j+G1->n)]=G2->C->data[i*G2->n+j];
    /* D = D2*D1 */
    for(int i=0;i<p;i++)for(int j=0;j<m;j++) {
        double s=0;for(int k=0;k<G2->p;k++)s+=G2->D->data[i*G2->p+k]*G1->D->data[k*G1->m+j];
        ss->D->data[i*m+j]=s;
    }
    return ss;
}

TFMSStateSpace* tfm_ss_parallel(const TFMSStateSpace* G1, const TFMSStateSpace* G2) {
    if(!G1||!G2||G1->m!=G2->m||G1->p!=G2->p) return NULL;
    int n = G1->n+G2->n, m=G1->m, p=G1->p;
    TFMSStateSpace* ss = tfm_ss_create(n, m, p);
    for(int i=0;i<G1->n;i++){for(int j=0;j<G1->n;j++)ss->A->data[i*n+j]=G1->A->data[i*G1->n+j];for(int j=0;j<m;j++)ss->B->data[i*m+j]=G1->B->data[i*G1->m+j];}
    for(int i=0;i<G2->n;i++){for(int j=0;j<G2->n;j++)ss->A->data[(i+G1->n)*n+(j+G1->n)]=G2->A->data[i*G2->n+j];for(int j=0;j<m;j++)ss->B->data[(i+G1->n)*m+j]=G2->B->data[i*G2->m+j];}
    for(int i=0;i<p;i++){for(int j=0;j<G1->n;j++)ss->C->data[i*n+j]=G1->C->data[i*G1->n+j];for(int j=0;j<G2->n;j++)ss->C->data[i*n+(j+G1->n)]=G2->C->data[i*G2->n+j];}
    for(int i=0;i<p;i++)for(int j=0;j<m;j++)ss->D->data[i*m+j]=G1->D->data[i*m+j]+G2->D->data[i*m+j];
    return ss;
}

/* Additional interconnection operations */

TFMSystem* tfm_sensitivity(const TFMSystem* L) {
    if(!L || !L->is_square) return NULL;
    TFMSystem* I = tfm_sys_create(L->rows, L->cols);
    for(int i=0; i<L->rows; i++)
        I->entries[i][i] = tfm_tf_create_first_order(1,0,0);
    TFMSystem* IL = tfm_sys_add(I, L);
    TFMSystem* S = tfm_sys_inverse(IL);
    tfm_sys_free(I); tfm_sys_free(IL);
    return S;
}

TFMSystem* tfm_complementary_sensitivity(const TFMSystem* L) {
    if(!L || !L->is_square) return NULL;
    TFMSystem* S = tfm_sensitivity(L);
    if(!S) return NULL;
    TFMSystem* I = tfm_sys_create(L->rows, L->cols);
    for(int i=0; i<L->rows; i++)
        I->entries[i][i] = tfm_tf_create_first_order(1,0,0);
    TFMSystem* T = tfm_sys_sub(I, S);
    tfm_sys_free(I); tfm_sys_free(S);
    return T;
}

TFMSStateSpace* tfm_ss_feedback(const TFMSStateSpace* G1, const TFMSStateSpace* G2) {
    if(!G1 || !G2 || G1->p!=G2->m || G1->m!=G2->p) return NULL;
    int n=G1->n+G2->n, m=G1->m, p=G1->p;
    TFMSStateSpace* ss = tfm_ss_create(n, m, p);
    for(int i=0;i<G1->n;i++) for(int j=0;j<G1->n;j++) ss->A->data[i*n+j]=G1->A->data[i*G1->n+j];
    for(int i=0;i<G2->n;i++) for(int j=0;j<G2->n;j++) ss->A->data[(i+G1->n)*n+(j+G1->n)]=G2->A->data[i*G2->n+j];
    for(int i=0;i<G1->n;i++) for(int j=0;j<m;j++) ss->B->data[i*m+j]=G1->B->data[i*G1->m+j];
    for(int i=0;i<p;i++) for(int j=0;j<G1->n;j++) ss->C->data[i*n+j]=G1->C->data[i*G1->n+j];
    for(int i=0;i<p;i++) for(int j=0;j<m;j++) ss->D->data[i*m+j]=G1->D->data[i*m+j];
    return ss;
}

TFMSStateSpace* tfm_ss_feedback_u(const TFMSStateSpace* P, const TFMMatrix* K) {
    if(!P || !K || P->m!=K->cols || P->p!=K->rows) return NULL;
    TFMSStateSpace* ss = tfm_ss_create(P->n, P->m, P->p);
    for(int i=0;i<P->n;i++) for(int j=0;j<P->n;j++) ss->A->data[i*P->n+j]=P->A->data[i*P->n+j];
    for(int i=0;i<P->n;i++) for(int j=0;j<P->m;j++) {
        double s=0;
        for(int k=0;k<P->p;k++) s+=P->B->data[i*P->m+k]*K->data[k*K->cols+j];
        ss->B->data[i*P->m+j]=P->B->data[i*P->m+j]-s;
    }
    return ss;
}

