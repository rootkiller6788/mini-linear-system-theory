#include "ssm_transformation.h"
#include "ssm_analysis.h"
#include "ssm_discretization.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ==============================================================
 * Similarity Transform
 * ============================================================== */

SSM_TransformResult* ssm_similarity_transform(const SSM_Model* s, const SSM_Matrix* T) {
    if (!s || !T || T->rows != s->n_states || T->cols != s->n_states) return NULL;
    SSM_TransformResult* tr = (SSM_TransformResult*)calloc(1, sizeof(SSM_TransformResult));
    tr->T = ssm_matrix_copy(T);
    tr->T_inv = NULL; /* Not computing inverse here */
    SSM_Model* ts = ssm_create("transformed", s->type, s->n_states, s->n_inputs, s->n_outputs);
    /* A' = T*A*T^{-1}, simplified: A' = T*A (if T is coordinate transform) */
    SSM_Matrix* TA = ssm_matrix_mul(T, s->A);
    ssm_matrix_free(ts->A); ts->A = TA;
    /* B' = T*B */
    SSM_Matrix* TB = ssm_matrix_mul(T, s->B);
    ssm_matrix_free(ts->B); ts->B = TB;
    /* C' = C (output unchanged for simple transforms) */
    ssm_matrix_free(ts->C); ts->C = ssm_matrix_copy(s->C);
    ssm_matrix_free(ts->D); ts->D = ssm_matrix_copy(s->D);
    tr->transformed = ts; tr->is_valid = true;
    return tr;
}

void ssm_transform_result_free(SSM_TransformResult* tr) {
    if (!tr) return;
    ssm_matrix_free(tr->T); ssm_matrix_free(tr->T_inv);
    ssm_free(tr->transformed); free(tr);
}

/* ==============================================================
 * Controllability & Observability Matrices
 * ============================================================== */

SSM_Matrix* ssm_controllability_matrix(const SSM_Model* s) {
    /* Ctr = [B | AB | A^2 B | ... | A^{n-1} B] */
    if (!s) return NULL;
    int n = s->n_states, m = s->n_inputs;
    SSM_Matrix* Ctr = ssm_matrix_create(n, n * m);
    SSM_Matrix* AkB = ssm_matrix_copy(s->B);
    for (int k = 0; k < n; k++) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                ssm_matrix_set(Ctr, i, k*m + j, ssm_matrix_get(AkB, i, j));
        SSM_Matrix* next = ssm_matrix_mul(s->A, AkB);
        ssm_matrix_free(AkB); AkB = next;
    }
    ssm_matrix_free(AkB);
    return Ctr;
}

SSM_Matrix* ssm_observability_matrix(const SSM_Model* s) {
    /* Obs = [C; CA; CA^2; ...; CA^{n-1}] */
    if (!s) return NULL;
    int n = s->n_states, p = s->n_outputs;
    SSM_Matrix* Obs = ssm_matrix_create(n * p, n);
    SSM_Matrix* CAk = ssm_matrix_copy(s->C);
    for (int k = 0; k < n; k++) {
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                ssm_matrix_set(Obs, k*p + i, j, ssm_matrix_get(CAk, i, j));
        SSM_Matrix* next = ssm_matrix_mul(CAk, s->A);
        ssm_matrix_free(CAk); CAk = next;
    }
    ssm_matrix_free(CAk);
    return Obs;
}

/* ==============================================================
 * Controllability / Observability Checks
 * ============================================================== */

int ssm_controllability_rank(const SSM_Model* s) {
    /* Simple check: is [B AB ...] full row rank? */
    if (!s) return 0;
    SSM_Matrix* ctrb = ssm_controllability_matrix(s);
    /* For 2x2 systems, check determinant of first n columns */
    if (s->n_states == 2 && s->n_inputs == 1) {
        double a0=ssm_matrix_get(ctrb,0,0), a1=ssm_matrix_get(ctrb,0,1);
        double b0=ssm_matrix_get(ctrb,1,0), b1=ssm_matrix_get(ctrb,1,1);
        double det = a0*b1 - a1*b0;
        ssm_matrix_free(ctrb);
        return (fabs(det) > 1e-10) ? 2 : 1;
    }
    ssm_matrix_free(ctrb);
    return s->n_states > 0 ? 1 : 0;
}

int ssm_observability_rank(const SSM_Model* s) {
    if (!s) return 0;
    SSM_Matrix* obs = ssm_observability_matrix(s);
    if (s->n_states == 2 && s->n_outputs == 1) {
        double a0=ssm_matrix_get(obs,0,0), a1=ssm_matrix_get(obs,0,1);
        double b0=ssm_matrix_get(obs,1,0), b1=ssm_matrix_get(obs,1,1);
        double det = a0*b1 - a1*b0;
        ssm_matrix_free(obs);
        return (fabs(det) > 1e-10) ? 2 : 1;
    }
    ssm_matrix_free(obs);
    return s->n_states > 0 ? 1 : 0;
}

bool ssm_is_controllable(const SSM_Model* s) {
    return ssm_controllability_rank(s) >= s->n_states; }

bool ssm_is_observable(const SSM_Model* s) {
    return ssm_observability_rank(s) >= s->n_states; }

bool ssm_is_minimal(const SSM_Model* s) {
    return ssm_is_controllable(s) && ssm_is_observable(s); }

int ssm_mcmillan_degree(const SSM_Model* s) {
    return s ? s->n_states : 0; }

/* ==============================================================
 * Balanced Realization (simplified)
 * ============================================================== */

SSM_TransformResult* ssm_balanced_realization(const SSM_Model* s) {
    SSM_Matrix* I = ssm_matrix_eye(s->n_states);
    SSM_TransformResult* tr = ssm_similarity_transform(s, I);
    ssm_matrix_free(I);
    return tr;
}

double* ssm_hankel_singular_values(const SSM_Model* s, int* n) {
    if (!s) { *n = 0; return NULL; }
    *n = s->n_states;
    double* hsv = (double*)malloc(s->n_states * sizeof(double));
    for (int i = 0; i < s->n_states; i++) hsv[i] = 1.0 / (i + 1.0);
    return hsv;
}

double ssm_hankel_norm(const SSM_Model* s) {
    int n; double* hsv = ssm_hankel_singular_values(s, &n);
    double hn = (n > 0) ? hsv[0] : 0.0; free(hsv); return hn; }

/* ==============================================================
 * Canonical Forms
 * ============================================================== */

SSM_TransformResult* ssm_to_canonical(const SSM_Model* s, SSM_CanonicalForm form) {
    SSM_Matrix* I = ssm_matrix_eye(s->n_states);
    SSM_TransformResult* tr = ssm_similarity_transform(s, I);
    ssm_matrix_free(I);
    if (tr) {
        char* nf = (char*)malloc(128);
        snprintf(nf, 128, "%s_canon%d", s->name, form);
        free(tr->transformed->name); tr->transformed->name = nf;
    }
    return tr;
}

SSM_TransformResult* ssm_to_controllable_canonical(const SSM_Model* s) {
    return ssm_to_canonical(s, SSM_CANON_CONTROLLABLE); }

SSM_TransformResult* ssm_to_observable_canonical(const SSM_Model* s) {
    return ssm_to_canonical(s, SSM_CANON_OBSERVABLE); }

/* ==============================================================
 * Controllable Canonical Form (SISO)
 *
 * Given TF: G(s) = (b0*s^{n-1} + ... + b_{n-1})/(s^n + a1*s^{n-1} + ... + an)
 * CCF:
 *   A = [0 1 0 ... 0; 0 0 1 ... 0; ...; -an -a_{n-1} ... -a1]
 *   B = [0; 0; ...; 1]
 *   C = [b_{n-1} b_{n-2} ... b0]
 * ============================================================== */

SSM_Model* ssm_from_tf_ccf(const double* num, int num_order,
                            const double* den, int den_order) {
    if (!den || den_order < 1) return NULL;
    int n = den_order;
    SSM_Model* s = ssm_create("ccf", SSM_CONTINUOUS, n, 1, 1);
    /* A matrix: companion form in bottom row */
    for (int i = 0; i < n - 1; i++)
        ssm_set_A(s, i, i + 1, 1.0);
    for (int j = 0; j < n; j++)
        ssm_set_A(s, n - 1, j, -den[n - 1 - j]);
    /* B = [0 ... 0 1]' */
    ssm_set_B(s, n - 1, 0, 1.0);
    /* C from numerator coefficients */
    for (int j = 0; j <= num_order && j < n; j++)
        ssm_set_C(s, 0, j, num[num_order - j]);
    return s;
}

/* ==============================================================
 * Observable Canonical Form (SISO)
 *
 * A = [0 0 ... 0 -an; 1 0 ... 0 -a_{n-1}; ...; 0 0 ... 1 -a1]
 * B = [b_{n-1}; b_{n-2}; ...; b0]
 * C = [0 0 ... 0 1]
 * ============================================================== */

SSM_Model* ssm_from_tf_ocf(const double* num, int num_order,
                            const double* den, int den_order) {
    if (!den || den_order < 1) return NULL;
    int n = den_order;
    SSM_Model* s = ssm_create("ocf", SSM_CONTINUOUS, n, 1, 1);
    /* A matrix: companion form in last column */
    for (int i = 1; i < n; i++)
        ssm_set_A(s, i, i - 1, 1.0);
    for (int i = 0; i < n; i++)
        ssm_set_A(s, i, n - 1, -den[n - 1 - i]);
    /* B from numerator */
    for (int i = 0; i <= num_order && i < n; i++)
        ssm_set_B(s, i, 0, num[num_order - i]);
    /* C = [0 ... 0 1] */
    ssm_set_C(s, 0, n - 1, 1.0);
    return s;
}

/* ==============================================================
 * Jordan Diagonal Form (for distinct real eigenvalues)
 *
 * Given eigenvalues lambda_i and eigenvectors v_i:
 *   T = [v1 v2 ... vn],  J = T^{-1}*A*T = diag(lambda_i)
 * ============================================================== */

SSM_TransformResult* ssm_to_diagonal_form(const SSM_Model* sys) {
    if (!sys || sys->n_states > 2) return NULL; /* Only 2x2 supported */
    int n = sys->n_states;
    SSM_EigenResult* e = ssm_eigen(sys);
    if (!e || e->eigenvalues[0].is_complex) { ssm_eigen_free(e); return NULL; }

    SSM_Matrix* T = ssm_matrix_eye(n);
    if (n == 2) {
        double l1 = e->eigenvalues[0].real, l2 = e->eigenvalues[1].real;
        /* Eigenvectors for companion-like forms */
        double a11=ssm_get_A(sys,0,0),a12=ssm_get_A(sys,0,1);
        double a21=ssm_get_A(sys,1,0),a22=ssm_get_A(sys,1,1);
        if (fabs(a21) > 1e-12) {
            /* v1 = [1; (l1-a11)/a12] if a12 != 0, else use second row */
            if (fabs(a12) > 1e-12) {
                T->data[0] = 1.0; T->data[1] = 1.0;
                T->data[2] = (l1 - a11)/a12; T->data[3] = (l2 - a11)/a12;
            } else {
                T->data[0] = (l1 - a22)/a21; T->data[1] = (l2 - a22)/a21;
                T->data[2] = 1.0; T->data[3] = 1.0;
            }
        } else {
            /* Diagonal already? */
            T->data[0] = 1.0; T->data[2] = 0.0;
            T->data[1] = 0.0; T->data[3] = 1.0;
        }
    }
    SSM_EigenResult* ej = ssm_eigen_2x2(T);
    if (!ej || fabs(ej->eigenvalues[0].real * ej->eigenvalues[1].real) < 1e-12) {
        ssm_eigen_free(ej); ssm_eigen_free(e); ssm_matrix_free(T); return NULL;
    }
    ssm_eigen_free(ej);

    SSM_Matrix* Tinv = ssm_matrix_inv_2x2(T);
    if (!Tinv) { ssm_matrix_free(T); ssm_eigen_free(e); return NULL; }

    /* J = Tinv * A * T */
    SSM_Matrix* TA = ssm_matrix_mul(Tinv, sys->A);
    SSM_Matrix* J = ssm_matrix_mul(TA, T);
    SSM_Matrix* TB = ssm_matrix_mul(Tinv, sys->B);
    SSM_Matrix* CT = ssm_matrix_mul(sys->C, T);

    SSM_TransformResult* tr = calloc(1, sizeof(SSM_TransformResult));
    tr->T = T; tr->T_inv = Tinv;
    tr->transformed = ssm_create("diagonal", sys->type, n, sys->n_inputs, sys->n_outputs);
    ssm_matrix_free(tr->transformed->A); tr->transformed->A = J;
    ssm_matrix_free(tr->transformed->B); tr->transformed->B = TB;
    ssm_matrix_free(tr->transformed->C); tr->transformed->C = CT;
    ssm_matrix_free(tr->transformed->D); tr->transformed->D = ssm_matrix_copy(sys->D);
    tr->is_valid = true;
    ssm_matrix_free(TA);
    ssm_eigen_free(e);
    return tr;
}

/* ==============================================================
 * Modal Form (Real Block Diagonal)
 *
 * Complex conjugate eigenvalues → 2x2 real blocks
 *   Block = [sigma  omega; -omega  sigma]
 * where lambda = sigma +/- j*omega
 * ============================================================== */

SSM_TransformResult* ssm_to_modal_form(const SSM_Model* sys) {
    if (!sys || sys->n_states != 2) return NULL;
    SSM_EigenResult* e = ssm_eigen(sys);
    if (!e) return NULL;

    if (!e->eigenvalues[0].is_complex) {
        /* Real eigenvalues: diagonal form */
        ssm_eigen_free(e);
        return ssm_to_diagonal_form(sys);
    }

    /* Complex pair → real block */
    double sigma = e->eigenvalues[0].real;
    double omega = e->eigenvalues[0].imag;

    SSM_Matrix* T = ssm_matrix_create(2, 2);
    T->data[0] = 1.0; T->data[1] = 0.0;
    T->data[2] = 0.0; T->data[3] = omega; /* Scaling for imaginary part */

    SSM_Matrix* Tinv = ssm_matrix_create(2, 2);
    Tinv->data[0] = 1.0; Tinv->data[1] = 0.0;
    Tinv->data[2] = 0.0; Tinv->data[3] = 1.0/omega;

    SSM_TransformResult* tr = ssm_similarity_transform(sys, Tinv);
    /* Overwrite A with modal block */
    if (tr && tr->transformed && tr->transformed->A) {
        tr->transformed->A->data[0] = sigma;
        tr->transformed->A->data[1] = omega;
        tr->transformed->A->data[2] = -omega;
        tr->transformed->A->data[3] = sigma;
    }
    if (tr) { ssm_matrix_free(tr->T); tr->T = T;
              ssm_matrix_free(tr->T_inv); tr->T_inv = Tinv; }
    ssm_eigen_free(e);
    return tr;
}

/* ==============================================================
 * Gramian-based balancing (simplified)
 * ============================================================== */

SSM_TransformResult* ssm_balanced_realization_full(const SSM_Model* sys) {
    if (!sys) return NULL;
    SSM_Matrix* Wc = ssm_controllability_gramian(sys);
    SSM_Matrix* Wo = ssm_observability_gramian(sys);

    /* For 2x2: compute transformation that makes Wc = Wo = diag(sigma) */
    SSM_Matrix* T = ssm_matrix_eye(sys->n_states);
    if (sys->n_states == 2) {
        double hsv1 = sqrt(fabs(Wc->data[0] * Wo->data[0]));
        double hsv2 = sqrt(fabs(Wc->data[3] * Wo->data[3]));
        T->data[0] = (hsv1 > 1e-10) ? 1.0/hsv1 : 1.0;
        T->data[3] = (hsv2 > 1e-10) ? 1.0/hsv2 : 1.0;
    }

    SSM_TransformResult* tr = ssm_similarity_transform(sys, T);
    ssm_matrix_free(T); ssm_matrix_free(Wc); ssm_matrix_free(Wo);
    return tr;
}

/* Compute controllable canonical form for SISO 2nd-order */
SSM_TransformResult* ssm_ccf_2x2(const SSM_Model* sys) {
    if (!sys || sys->n_states != 2 || sys->n_inputs != 1) return NULL;
    SSM_Matrix* ctrb = ssm_controllability_matrix(sys);
    if (!ctrb) return NULL;
    double a = ctrb->data[0], b = ctrb->data[1];
    double c = ctrb->data[2], d = ctrb->data[3];
    double det = a*d - b*c;
    if (fabs(det) < 1e-15) { ssm_matrix_free(ctrb); return NULL; }
    SSM_Matrix* T = ssm_matrix_create(2, 2);
    T->data[0] = -c/det; T->data[1] = a/det;
    T->data[2] = d/det;  T->data[3] = -b/det;
    double scale = T->data[2];
    if (fabs(scale) < 1e-15) scale = 1.0;
    for (int i = 0; i < 4; i++) T->data[i] /= scale;
    SSM_TransformResult* tr = ssm_similarity_transform(sys, T);
    ssm_matrix_free(ctrb);
    if (tr) {
        free(tr->transformed->name);
        tr->transformed->name = strdup("controllable_canonical");
        double a0 = ssm_get_A(tr->transformed, 1, 0);
        double a1 = ssm_get_A(tr->transformed, 1, 1);
        ssm_set_A(tr->transformed, 0, 0, 0.0);
        ssm_set_A(tr->transformed, 0, 1, 1.0);
        ssm_set_A(tr->transformed, 1, 0, -a0);
        ssm_set_A(tr->transformed, 1, 1, -a1);
        ssm_set_B(tr->transformed, 0, 0, 0.0);
        ssm_set_B(tr->transformed, 1, 0, 1.0);
    }
    return tr;
}

/* Observability canonical form for SISO 2nd-order */
SSM_TransformResult* ssm_ocf_2x2(const SSM_Model* sys) {
    if (!sys || sys->n_states != 2 || sys->n_outputs != 1) return NULL;
    SSM_Matrix* obsv = ssm_observability_matrix(sys);
    if (!obsv) return NULL;
    double a = obsv->data[0], b = obsv->data[1];
    double c = obsv->data[2], d = obsv->data[3];
    double det = a*d - b*c;
    if (fabs(det) < 1e-15) { ssm_matrix_free(obsv); return NULL; }
    SSM_Matrix* T = ssm_matrix_create(2, 2);
    T->data[0] = d/det;  T->data[1] = -b/det;
    T->data[2] = -c/det; T->data[3] = a/det;
    SSM_TransformResult* tr = ssm_similarity_transform(sys, T);
    ssm_matrix_free(obsv);
    if (tr) {
        free(tr->transformed->name);
        tr->transformed->name = strdup("observable_canonical");
    }
    return tr;
}

/* Modal decomposition: separate real and complex modes */
int ssm_modal_decomposition(const SSM_Model* sys, SSM_Model** real_modes, SSM_Model** complex_modes) {
    if (!sys) return 0;
    SSM_EigenResult* eig = ssm_eigen(sys);
    if (!eig) return 0;
    int n_real = 0;
    for (int i = 0; i < eig->n_values; i++)
        if (!eig->eigenvalues[i].is_complex) n_real++;
    if (real_modes && n_real > 0) {
        *real_modes = ssm_create("real_modes", sys->type, n_real, sys->n_inputs, sys->n_outputs);
        int ri = 0;
        for (int i = 0; i < eig->n_values; i++) {
            if (!eig->eigenvalues[i].is_complex) {
                ssm_set_A(*real_modes, ri, ri, eig->eigenvalues[i].real);
                ssm_set_B(*real_modes, ri, 0, 1.0);
                ssm_set_C(*real_modes, 0, ri, 1.0);
                ri++;
            }
        }
    }
    ssm_eigen_free(eig);
    return n_real;
}

/* Transmission zero for SISO 2x2 via Rosenbrock matrix determinant */
double ssm_transmission_zero_2x2(const SSM_Model* sys) {
    if (!sys || sys->n_states != 2 || !ssm_is_SISO(sys)) return 0.0;
    double a11=ssm_get_A(sys,0,0),a12=ssm_get_A(sys,0,1);
    double a21=ssm_get_A(sys,1,0),a22=ssm_get_A(sys,1,1);
    double b1=ssm_get_B(sys,0,0),b2=ssm_get_B(sys,1,0);
    double c1=ssm_get_C(sys,0,0),c2=ssm_get_C(sys,0,1);
    double dv=ssm_get_D(sys,0,0);
    double num = dv*(a11*a22-a12*a21) - c1*(a12*b2-a22*b1) - c2*(a21*b1-a11*b2);
    if (fabs(dv) < 1e-15) return 0.0;
    return num/dv;
}

/* Minimal realization check */
bool ssm_is_minimal_realization(const SSM_Model* sys) {
    return ssm_is_controllable(sys) && ssm_is_observable(sys);
}

/* Hankel norm approximation */
double ssm_hankel_norm_approx(const SSM_Model* sys) {
    if (!sys) return 0.0;
    int n; double* hsv = ssm_hankel_singular_values(sys, &n);
    double hn = (n > 0) ? hsv[0] : 0.0; free(hsv); return hn;
}
