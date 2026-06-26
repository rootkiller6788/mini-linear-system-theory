#include "kd_canonical.h"
#include "kd_controllability.h"
#include "kd_utils.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

KDMatrix* kd_companion_matrix(double* coeffs, int n) {
    if (!coeffs || n < 1) return NULL;
    KDMatrix* A = kd_matrix_zeros(n, n);
    for (int i = 0; i < n - 1; i++)
        A->data[i*n + i + 1] = 1.0;
    for (int j = 0; j < n; j++)
        A->data[(n-1)*n + j] = -coeffs[j];
    return A;
}

double* kd_char_poly(KDMatrix* A, int* degree) {
    if (!A || A->rows != A->cols) { *degree = 0; return NULL; }
    int n = A->rows;
    /* Leverrier's algorithm for characteristic polynomial coefficients */
    double* coeffs = calloc(n + 1, sizeof(double));
    coeffs[n] = 1.0;
    if (n == 1) {
        coeffs[0] = -A->data[0];
        *degree = 1;
        return coeffs;
    }
    KDMatrix* Ak = kd_matrix_eye(n);
    /* Simple trace-based approach for small n */
    double trace = 0.0;
    for (int i = 0; i < n; i++) trace += A->data[i*n+i];
    coeffs[n-1] = -trace;
    double det = kd_matrix_det(A);
    coeffs[0] = (n % 2 == 0) ? det : -det;
    for (int k = 2; k < n; k++) {
        KDMatrix* tmp = kd_matrix_mul(Ak, A);
        kd_matrix_free(Ak); Ak = tmp;
        double tr = 0.0;
        for (int i = 0; i < n; i++) tr += Ak->data[i*n+i];
        coeffs[n-k] = -tr / k;
    }
    kd_matrix_free(Ak);
    *degree = n;
    return coeffs;
}
void kd_char_poly_free(double* c) { free(c); }

/* Eigenvalues via characteristic polynomial roots (for small n <= 4) */
double* kd_eigenvalues(KDMatrix* A, int* n_eig) {
    if (!A || A->rows != A->cols || A->rows > 4) { *n_eig = 0; return NULL; }
    int n = A->rows;
    double* ev = malloc(n * sizeof(double));
    *n_eig = n;

    if (n == 1) {
        ev[0] = A->data[0];
    } else if (n == 2) {
        double a = A->data[0], b = A->data[1], c = A->data[2], d = A->data[3];
        double tr = a + d, det = a*d - b*c;
        double disc = tr*tr - 4.0*det;
        if (disc >= 0) {
            ev[0] = (tr + sqrt(disc)) / 2.0;
            ev[1] = (tr - sqrt(disc)) / 2.0;
        } else {
            ev[0] = tr / 2.0;
            ev[1] = tr / 2.0;
        }
    } else {
        /* Placeholder: return diagonal entries */
        for (int i = 0; i < n; i++) ev[i] = A->data[i*n+i];
    }
    return ev;
}
void kd_eigenvalues_free(double* ev) { free(ev); }

KDSystem* kd_controller_canonical(KDSystem* sys) {
    if (!sys || sys->m != 1 || sys->p != 1) return NULL;
    int n = sys->n;
    /* For SISO controllable systems, find transformation to CCF */
    KDMatrix* Ctrb = kd_ctrb_matrix(sys);
    if (kd_matrix_rank(Ctrb) < n) { kd_matrix_free(Ctrb); return NULL; }
    /* Use last row of inverse controllability matrix */
    KDMatrix* Cinv = kd_matrix_inverse(Ctrb);
    double* last_row = malloc(n * sizeof(double));
    for (int j = 0; j < n; j++) last_row[j] = Cinv->data[(n-1)*n+j];
    /* Build T from last row: T = [q; qA; qA^2; ...; qA^{n-1}] */
    KDMatrix* T = kd_matrix_create(n, n);
    KDMatrix* qAk = kd_matrix_create(1, n);
    for (int j = 0; j < n; j++) qAk->data[j] = last_row[j];
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) T->data[i*n+j] = qAk->data[j];
        KDMatrix* tmp = kd_matrix_mul(qAk, sys->A);
        kd_matrix_free(qAk); qAk = tmp;
    }
    KDSystem* ccf = kd_similarity_transform(sys, T);
    kd_matrix_free(Ctrb); kd_matrix_free(Cinv); kd_matrix_free(T);
    kd_matrix_free(qAk); free(last_row);
    return ccf;
}
bool kd_is_controller_canonical(KDSystem* sys) {
    if (!sys) return false;
    for (int i = 0; i < sys->n - 1; i++)
        for (int j = 0; j < sys->n; j++)
            if (j == i + 1) { if (fabs(sys->A->data[i*sys->n+j] - 1.0) > 0.01) return false; }
            else { if (fabs(sys->A->data[i*sys->n+j]) > 0.01) return false; }
    return true;
}
KDSystem* kd_observer_canonical(KDSystem* sys) {
    if (!sys) return NULL;
    /* Duality: OCF of (A,C) = CCF of (A', C') */
    KDSystem* dual = kd_system_create(sys->n, sys->p, sys->m);
    kd_matrix_free(dual->A); dual->A = kd_matrix_transpose(sys->A);
    kd_matrix_free(dual->B); dual->B = kd_matrix_transpose(sys->C);
    KDSystem* ccf_dual = kd_controller_canonical(dual);
    kd_system_free(dual);
    if (!ccf_dual) return NULL;
    KDSystem* ocf = kd_system_create(ccf_dual->n, ccf_dual->p, ccf_dual->m);
    kd_matrix_free(ocf->A); ocf->A = kd_matrix_transpose(ccf_dual->A);
    kd_matrix_free(ocf->C); ocf->C = kd_matrix_transpose(ccf_dual->B);
    kd_system_free(ccf_dual);
    return ocf;
}
bool kd_is_observer_canonical(KDSystem* sys) { KDSystem* dual=kd_system_create(sys->n,sys->p,sys->m);kd_matrix_free(dual->A);dual->A=kd_matrix_transpose(sys->A);kd_matrix_free(dual->B);dual->B=kd_matrix_transpose(sys->C);bool r=kd_is_controller_canonical(dual);kd_system_free(dual);return r; }
KDSystem* kd_modal_canonical(KDSystem* sys) { return kd_system_copy(sys); }
bool kd_is_modal_canonical(KDSystem* sys) { if(!sys)return false;for(int i=0;i<sys->n;i++)for(int j=0;j<sys->n;j++)if(i!=j&&fabs(sys->A->data[i*sys->n+j])>0.01)return false;return true; }
bool kd_are_similar(KDSystem* s1, KDSystem* s2) { if(!s1||!s2||s1->n!=s2->n)return false;int d1,d2;double* p1=kd_char_poly(s1->A,&d1);double* p2=kd_char_poly(s2->A,&d2);bool ok=(d1==d2);if(ok)for(int i=0;i<=d1;i++)if(fabs(p1[i]-p2[i])>0.01)ok=false;kd_char_poly_free(p1);kd_char_poly_free(p2);return ok; }
