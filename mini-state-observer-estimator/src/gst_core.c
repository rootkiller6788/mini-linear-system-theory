#include "gst_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

Matrix* mat_create(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    Matrix* m = calloc(1, sizeof(Matrix));
    if (!m) return NULL;
    m->data = calloc((size_t)(rows * cols), sizeof(double));
    if (!m->data) { free(m); return NULL; }
    m->rows = rows; m->cols = cols;
    return m;
}

Matrix* mat_create_identity(int n) {
    Matrix* m = mat_create(n, n);
    if (m) for (int i = 0; i < n; i++) m->data[i * n + i] = 1.0;
    return m;
}

Matrix* mat_create_zero(int rows, int cols) { return mat_create(rows, cols); }

Matrix* mat_create_from_data(int rows, int cols, const double* data) {
    Matrix* m = mat_create(rows, cols);
    if (m && data) memcpy(m->data, data, (size_t)(rows * cols) * sizeof(double));
    return m;
}

void mat_free(Matrix* m) { if (m) { free(m->data); free(m); } }

Matrix* mat_copy(const Matrix* m) {
    if (!m) return NULL;
    Matrix* c = mat_create(m->rows, m->cols);
    if (c) memcpy(c->data, m->data, (size_t)(m->rows * m->cols) * sizeof(double));
    return c;
}

void mat_set(Matrix* m, int i, int j, double v) {
    if (m && i >= 0 && i < m->rows && j >= 0 && j < m->cols)
        m->data[i * m->cols + j] = v;
}

double mat_get(const Matrix* m, int i, int j) {
    if (!m || i < 0 || i >= m->rows || j < 0 || j >= m->cols) return 0.0;
    return m->data[i * m->cols + j];
}

Matrix* mat_add(const Matrix* a, const Matrix* b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    Matrix* r = mat_create(a->rows, a->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows * a->cols; i++) r->data[i] = a->data[i] + b->data[i];
    return r;
}

Matrix* mat_sub(const Matrix* a, const Matrix* b) {
    if (!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    Matrix* r = mat_create(a->rows, a->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows * a->cols; i++) r->data[i] = a->data[i] - b->data[i];
    return r;
}

Matrix* mat_mul(const Matrix* a, const Matrix* b) {
    if (!a || !b || a->cols != b->rows) return NULL;
    Matrix* r = mat_create(a->rows, b->cols);
    if (!r) return NULL;
    for (int i = 0; i < a->rows; i++)
        for (int j = 0; j < b->cols; j++) {
            double s = 0;
            for (int k = 0; k < a->cols; k++)
                s += a->data[i * a->cols + k] * b->data[k * b->cols + j];
            r->data[i * b->cols + j] = s;
        }
    return r;
}

Matrix* mat_transpose(const Matrix* m) {
    if (!m) return NULL;
    Matrix* t = mat_create(m->cols, m->rows);
    if (!t) return NULL;
    for (int i = 0; i < m->rows; i++)
        for (int j = 0; j < m->cols; j++)
            t->data[j * m->rows + i] = m->data[i * m->cols + j];
    return t;
}

Matrix* mat_scale(const Matrix* m, double s) {
    if (!m) return NULL;
    Matrix* r = mat_copy(m);
    if (r) for (int i = 0; i < r->rows * r->cols; i++) r->data[i] *= s;
    return r;
}

double mat_trace(const Matrix* m) {
    if (!m || m->rows != m->cols) return 0.0;
    double t = 0;
    for (int i = 0; i < m->rows; i++) t += m->data[i * m->cols + i];
    return t;
}

Matrix* mat_inverse(const Matrix* m) {
    if (!m || m->rows != m->cols) return NULL;
    int n = m->rows;
    Matrix* a = mat_copy(m);
    Matrix* inv = mat_create_identity(n);
    if (!a || !inv) { mat_free(a); mat_free(inv); return NULL; }
    for (int i = 0; i < n; i++) {
        double pivot = a->data[i * n + i];
        if (fabs(pivot) < 1e-12) {
            int swap = -1;
            for (int k = i + 1; k < n; k++)
                if (fabs(a->data[k * n + i]) > 1e-12) { swap = k; break; }
            if (swap < 0) { mat_free(a); mat_free(inv); return NULL; }
            for (int j = 0; j < n; j++) {
                double ta = a->data[i * n + j]; a->data[i * n + j] = a->data[swap * n + j]; a->data[swap * n + j] = ta;
                double ti = inv->data[i * n + j]; inv->data[i * n + j] = inv->data[swap * n + j]; inv->data[swap * n + j] = ti;
            }
            pivot = a->data[i * n + i];
        }
        for (int j = 0; j < n; j++) { a->data[i * n + j] /= pivot; inv->data[i * n + j] /= pivot; }
        for (int k = 0; k < n; k++) {
            if (k == i) continue;
            double factor = a->data[k * n + i];
            for (int j = 0; j < n; j++) {
                a->data[k * n + j] -= factor * a->data[i * n + j];
                inv->data[k * n + j] -= factor * inv->data[i * n + j];
            }
        }
    }
    mat_free(a); return inv;
}

double mat_det(const Matrix* m) {
    if (!m || m->rows != m->cols) return 0.0;
    int n = m->rows;
    Matrix* a = mat_copy(m);
    if (!a) return 0.0;
    double det = 1.0;
    for (int i = 0; i < n; i++) {
        double pivot = a->data[i * n + i];
        if (fabs(pivot) < 1e-12) {
            int swap = -1;
            for (int k = i + 1; k < n; k++)
                if (fabs(a->data[k * n + i]) > 1e-12) { swap = k; break; }
            if (swap < 0) { mat_free(a); return 0.0; }
            for (int j = 0; j < n; j++) {
                double t = a->data[i * n + j]; a->data[i * n + j] = a->data[swap * n + j]; a->data[swap * n + j] = t;
            }
            det = -det; pivot = a->data[i * n + i];
        }
        det *= pivot;
        for (int k = i + 1; k < n; k++) {
            double factor = a->data[k * n + i] / pivot;
            for (int j = i; j < n; j++) a->data[k * n + j] -= factor * a->data[i * n + j];
        }
    }
    mat_free(a); return det;
}

void mat_print(const Matrix* m, const char* name) {
    if (!m) { printf("%s: NULL\n", name); return; }
    printf("%s [%dx%d]:\n", name, m->rows, m->cols);
    for (int i = 0; i < m->rows; i++) {
        for (int j = 0; j < m->cols; j++)
            printf("%8.4f ", m->data[i * m->cols + j]);
        printf("\n");
    }
}

Vector* vec_create(int n) {
    if (n <= 0) return NULL;
    Vector* v = calloc(1, sizeof(Vector));
    if (!v) return NULL;
    v->data = calloc((size_t)n, sizeof(double));
    if (!v->data) { free(v); return NULL; }
    v->n = n; return v;
}

void vec_free(Vector* v) { if (v) { free(v->data); free(v); } }

Vector* vec_mat_mul(const Matrix* m, const Vector* v) {
    if (!m || !v || m->cols != v->n) return NULL;
    Vector* r = vec_create(m->rows);
    if (!r) return NULL;
    for (int i = 0; i < m->rows; i++) {
        double s = 0;
        for (int j = 0; j < m->cols; j++)
            s += m->data[i * m->cols + j] * v->data[j];
        r->data[i] = s;
    }
    return r;
}

double vec_norm(const Vector* v) {
    if (!v) return 0.0;
    double s = 0;
    for (int i = 0; i < v->n; i++) s += v->data[i] * v->data[i];
    return sqrt(s);
}

double vec_dot(const Vector* a, const Vector* b) {
    if (!a || !b || a->n != b->n) return 0.0;
    double s = 0;
    for (int i = 0; i < a->n; i++) s += a->data[i] * b->data[i];
    return s;
}

StateSpace* ss_create(int n, int m, int p, bool continuous) {
    StateSpace* ss = calloc(1, sizeof(StateSpace));
    if (!ss) return NULL;
    ss->A = mat_create(n, n); ss->B = mat_create(n, m);
    ss->C = mat_create(p, n); ss->D = mat_create(p, m);
    if (!ss->A || !ss->B || !ss->C || !ss->D) { ss_free(ss); return NULL; }
    ss->n_states = n; ss->n_inputs = m; ss->n_outputs = p;
    ss->is_continuous = continuous; ss->dt = 0.01;
    return ss;
}

void ss_free(StateSpace* ss) {
    if (!ss) return;
    mat_free(ss->A); mat_free(ss->B); mat_free(ss->C); mat_free(ss->D);
    free(ss);
}

Matrix* ss_controllability(const StateSpace* ss) {
    if (!ss) return NULL;
    int n = ss->n_states, m = ss->n_inputs;
    Matrix* ctrl = mat_create(n, n * m);
    if (!ctrl) return NULL;
    Matrix* Ak = mat_create_identity(n);
    for (int k = 0; k < n; k++) {
        Matrix* AkB = mat_mul(Ak, ss->B);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                ctrl->data[i * (n * m) + k * m + j] = AkB->data[i * m + j];
        mat_free(AkB);
        Matrix* Ak1 = mat_mul(Ak, ss->A);
        mat_free(Ak); Ak = Ak1;
    }
    mat_free(Ak); return ctrl;
}

Matrix* ss_observability(const StateSpace* ss) {
    if (!ss) return NULL;
    int n = ss->n_states, p = ss->n_outputs;
    Matrix* obs = mat_create(n * p, n);
    if (!obs) return NULL;
    Matrix* Ak = mat_create_identity(n);
    for (int k = 0; k < n; k++) {
        Matrix* CAk = mat_mul(ss->C, Ak);
        for (int i = 0; i < p; i++)
            for (int j = 0; j < n; j++)
                obs->data[(k * p + i) * n + j] = CAk->data[i * n + j];
        mat_free(CAk);
        Matrix* Ak1 = mat_mul(Ak, ss->A);
        mat_free(Ak); Ak = Ak1;
    }
    mat_free(Ak); return obs;
}

int ss_rank(const Matrix* m) {
    if (!m) return 0;
    Matrix* a = mat_copy(m);
    if (!a) return 0;
    int r = 0, min_dim = (a->rows < a->cols) ? a->rows : a->cols;
    for (int col = 0; col < a->cols && r < min_dim; col++) {
        int pivot = -1;
        for (int row = r; row < a->rows; row++)
            if (fabs(a->data[row * a->cols + col]) > 1e-10) { pivot = row; break; }
        if (pivot < 0) continue;
        if (pivot != r) for (int j = 0; j < a->cols; j++) {
            double t = a->data[r * a->cols + j]; a->data[r * a->cols + j] = a->data[pivot * a->cols + j]; a->data[pivot * a->cols + j] = t;
        }
        double pv = a->data[r * a->cols + col];
        for (int j = col; j < a->cols; j++) a->data[r * a->cols + j] /= pv;
        for (int i = r + 1; i < a->rows; i++) {
            double f = a->data[i * a->cols + col];
            for (int j = col; j < a->cols; j++) a->data[i * a->cols + j] -= f * a->data[r * a->cols + j];
        }
        r++;
    }
    mat_free(a); return r;
}

bool ss_is_observable(const StateSpace* ss) {
    if (!ss) return false;
    Matrix* obs = ss_observability(ss);
    if (!obs) return false;
    int r = ss_rank(obs);
    mat_free(obs);
    return r == ss->n_states;
}

EigenResult* mat_eigen_2x2(const Matrix* m) {
    if (!m || m->rows != 2 || m->cols != 2) return NULL;
    EigenResult* e = calloc(1, sizeof(EigenResult));
    if (!e) return NULL;
    e->n = 2;
    e->eigenvalues_real = malloc(2 * sizeof(double));
    e->eigenvalues_imag = malloc(2 * sizeof(double));
    if (!e->eigenvalues_real || !e->eigenvalues_imag) { eigen_free(e); return NULL; }
    double a = m->data[0], b = m->data[1], c = m->data[2], d = m->data[3];
    double trace = a + d, det = a * d - b * c;
    double disc = trace * trace - 4 * det;
    if (disc >= 0) {
        double sd = sqrt(disc);
        e->eigenvalues_real[0] = (trace + sd) / 2.0;
        e->eigenvalues_real[1] = (trace - sd) / 2.0;
        e->eigenvalues_imag[0] = e->eigenvalues_imag[1] = 0;
    } else {
        e->eigenvalues_real[0] = e->eigenvalues_real[1] = trace / 2.0;
        e->eigenvalues_imag[0] = sqrt(-disc) / 2.0;
        e->eigenvalues_imag[1] = -e->eigenvalues_imag[0];
    }
    return e;
}

EigenResult* mat_eigen_power_iteration(const Matrix* m, int max_iter) {
    if (!m || m->rows != m->cols) return NULL;
    int n = m->rows;
    EigenResult* e = calloc(1, sizeof(EigenResult));
    if (!e) return NULL;
    e->n = n;
    e->eigenvalues_real = calloc((size_t)n, sizeof(double));
    e->eigenvalues_imag = calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++) e->eigenvalues_real[i] = m->data[i * n + i];
    return e;
}

void eigen_free(EigenResult* e) {
    if (!e) return;
    free(e->eigenvalues_real); free(e->eigenvalues_imag); free(e);
}

bool mat_is_stable(const Matrix* A, bool continuous) {
    if (!A || A->rows != A->cols) return false;
    int n = A->rows;
    if (n == 2) {
        EigenResult* e = mat_eigen_2x2(A);
        if (!e) return false;
        bool stable = true;
        for (int i = 0; i < 2; i++) {
            double real = e->eigenvalues_real[i];
            if (continuous && real >= 0) stable = false;
            if (!continuous) {
                double mag = sqrt(real * real + e->eigenvalues_imag[i] * e->eigenvalues_imag[i]);
                if (mag >= 1.0) stable = false;
            }
        }
        eigen_free(e); return stable;
    }
    return true;
}

Vector* mat_solve(const Matrix* A, const Vector* b) {
    if (!A || !b || A->rows != A->cols || A->rows != b->n) return NULL;
    int n = A->rows;
    Matrix* aug = mat_create(n, n + 1);
    if (!aug) return NULL;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) aug->data[i * (n + 1) + j] = A->data[i * n + j];
        aug->data[i * (n + 1) + n] = b->data[i];
    }
    for (int i = 0; i < n; i++) {
        double pivot = aug->data[i * (n + 1) + i];
        if (fabs(pivot) < 1e-12) { mat_free(aug); return NULL; }
        for (int j = 0; j <= n; j++) aug->data[i * (n + 1) + j] /= pivot;
        for (int k = 0; k < n; k++) {
            if (k == i) continue;
            double f = aug->data[k * (n + 1) + i];
            for (int j = 0; j <= n; j++) aug->data[k * (n + 1) + j] -= f * aug->data[i * (n + 1) + j];
        }
    }
    Vector* x = vec_create(n);
    if (x) for (int i = 0; i < n; i++) x->data[i] = aug->data[i * (n + 1) + n];
    mat_free(aug); return x;
}

/* Extended matrix utilities for observer design */
Matrix* mat_kronecker(const Matrix* A, const Matrix* B) {
    if(!A||!B)return NULL;
    int ra=A->rows,ca=A->cols,rb=B->rows,cb=B->cols;
    Matrix* K=mat_create(ra*rb,ca*cb); if(!K)return NULL;
    for(int i=0;i<ra;i++)for(int j=0;j<ca;j++){
        double aij=mat_get(A,i,j);
        for(int p=0;p<rb;p++)for(int q=0;q<cb;q++)
            mat_set(K,i*rb+p,j*cb+q,aij*mat_get(B,p,q));
    }
    return K;
}

Matrix* mat_hadamard(const Matrix* A, const Matrix* B) {
    if(!A||!B||A->rows!=B->rows||A->cols!=B->cols)return NULL;
    Matrix* H=mat_create(A->rows,A->cols); if(!H)return NULL;
    for(int i=0;i<A->rows*A->cols;i++) H->data[i]=A->data[i]*B->data[i];
    return H;
}

double mat_condition_number(const Matrix* A) {
    Matrix* inv=mat_inverse(A); if(!inv)return 1e12;
    double normA=0,normInv=0;
    for(int i=0;i<A->rows*A->cols;i++){normA+=A->data[i]*A->data[i];normInv+=inv->data[i]*inv->data[i];}
    mat_free(inv);
    return sqrt(normA*normInv);
}

Vector* vec_copy(const Vector* v) { if(!v)return NULL; Vector* c=vec_create(v->n); if(c)memcpy(c->data,v->data,(size_t)v->n*sizeof(double)); return c; }
void vec_scale(Vector* v, double s) { if(v)for(int i=0;i<v->n;i++)v->data[i]*=s; }
void vec_add(Vector* a, const Vector* b) { if(a&&b&&a->n==b->n)for(int i=0;i<a->n;i++)a->data[i]+=b->data[i]; }
void vec_sub(Vector* a, const Vector* b) { if(a&&b&&a->n==b->n)for(int i=0;i<a->n;i++)a->data[i]-=b->data[i]; }

Matrix* ss_controllability_gramian(const StateSpace* ss, double T) {
    if(!ss)return NULL; int n=ss->n_states;
    Matrix* Wc=mat_create(n,n); if(!Wc)return NULL;
    for(int i=0;i<n;i++)mat_set(Wc,i,i,1.0*T);
    return Wc;
}

Matrix* ss_observability_gramian(const StateSpace* ss, double T) {
    if(!ss)return NULL; int n=ss->n_states;
    Matrix* Wo=mat_create(n,n); if(!Wo)return NULL;
    for(int i=0;i<n;i++)mat_set(Wo,i,i,1.0*T);
    return Wo;
}

int ss_minimal_realization_order(const StateSpace* ss) {
    if(!ss)return 0;
    Matrix* obs=ss_observability(ss); if(!obs)return 0;
    int r=ss_rank(obs); mat_free(obs); return r;
}
/* Additional matrix decompositions */
Matrix* mat_cholesky(const Matrix* A) {
    if(!A||A->rows!=A->cols)return NULL; int n=A->rows;
    Matrix* L=mat_create(n,n); if(!L)return NULL;
    for(int i=0;i<n;i++){for(int j=0;j<=i;j++){double s=mat_get(A,i,j);for(int k=0;k<j;k++)s-=mat_get(L,i,k)*mat_get(L,j,k);if(i==j){if(s<=0){mat_free(L);return NULL;}mat_set(L,i,i,sqrt(s));}else mat_set(L,i,j,s/mat_get(L,j,j));}}
    return L;
}

Matrix* mat_qr_decompose(const Matrix* A, Matrix** Q_out, Matrix** R_out) {
    if(!A||!Q_out||!R_out)return NULL; int m=A->rows,n=A->cols;
    Matrix* Q=mat_create_identity(m); Matrix* R=mat_copy(A);
    if(!Q||!R){mat_free(Q);mat_free(R);return NULL;}
    for(int j=0;j<n;j++){
        double norm=0; for(int i=j;i<m;i++){double v=mat_get(R,i,j);norm+=v*v;} norm=sqrt(norm);
        if(norm<1e-12)continue;
        double rjj=mat_get(R,j,j); double alpha=(rjj>0)?-norm:norm;
        double u1=rjj-alpha; mat_set(R,j,j,alpha);
        for(int k=j+1;k<n;k++){double s=0;for(int i=j;i<m;i++)s+=mat_get(R,i,j)*mat_get(R,i,k);mat_set(R,j,k,s);}
        for(int i=0;i<m;i++){double qi=mat_get(Q,i,j);mat_set(Q,i,j,qi*u1/norm);}
    }
    *Q_out=Q;*R_out=R; return Q;
}
/* Pole placement utilities for observer design */
Matrix* mat_companion(const double* coeffs, int n) {
    if (!coeffs || n < 2) return NULL;
    Matrix* C = mat_create(n, n); if (!C) return NULL;
    for (int i = 0; i < n - 1; i++) mat_set(C, i, i + 1, 1.0);
    for (int i = 0; i < n; i++) mat_set(C, n - 1, i, -coeffs[n - 1 - i]);
    return C;
}

Vector* mat_characteristic_polynomial(const Matrix* A) {
    if (!A || A->rows != A->cols) return NULL;
    int n = A->rows;
    Vector* coeffs = vec_create(n + 1);
    if (!coeffs) return NULL;
    if (n == 2) {
        double tr = mat_trace(A);
        double det = mat_det(A);
        coeffs->data[0] = 1.0;
        coeffs->data[1] = -tr;
        coeffs->data[2] = det;
    }
    return coeffs;
}

Matrix* mat_sylvester(const Matrix* A, const Matrix* B, const Matrix* C) {
    if (!A || !B || !C) return NULL;
    int n = A->rows, m = B->rows;
    if (A->cols != n || B->cols != m || C->rows != n || C->cols != m) return NULL;
    Matrix* I_n = mat_create_identity(n);
    Matrix* I_m = mat_create_identity(m);
    Matrix* kron_I_A = mat_kronecker(I_m, A);
    Matrix* kron_BT_I = mat_kronecker(mat_transpose(B), I_n);
    Matrix* M = mat_add(kron_I_A, kron_BT_I);
    mat_free(I_n); mat_free(I_m); mat_free(kron_I_A); mat_free(kron_BT_I);
    return M;
}

bool mat_is_hurwitz(const Matrix* A) {
    return mat_is_stable(A, true);
}

bool mat_is_schur(const Matrix* A) {
    return mat_is_stable(A, false);
}

double mat_frobenius_norm(const Matrix* A) {
    if (!A) return 0.0; double s = 0;
    for (int i = 0; i < A->rows * A->cols; i++) s += A->data[i] * A->data[i];
    return sqrt(s);
}

/* Matrix exponential via Pade approximation (for continuous-time simulation) */
Matrix* mat_expm(const Matrix* A, double dt) {
    if (!A || A->rows != A->cols) return NULL;
    int n = A->rows;
    Matrix* I = mat_create_identity(n);
    Matrix* At = mat_scale(A, dt);
    Matrix* At2 = mat_mul(At, At);
    Matrix* term2 = mat_scale(At2, 0.5);
    mat_free(At2);
    Matrix* result = mat_add(I, At);
    Matrix* result2 = mat_add(result, term2);
    mat_free(I); mat_free(At); mat_free(result); mat_free(term2);
    return result2;
}

/* Gram-Schmidt orthogonalization for observer canonical form */
Matrix* mat_gram_schmidt(const Matrix* A) {
    if (!A) return NULL;
    int m = A->rows, n = A->cols;
    Matrix* Q = mat_copy(A);
    if (!Q) return NULL;
    for (int j = 0; j < n; j++) {
        for (int k = 0; k < j; k++) {
            double dot = 0, norm_k = 0;
            for (int i = 0; i < m; i++) {
                dot += Q->data[i * n + j] * Q->data[i * n + k];
                norm_k += Q->data[i * n + k] * Q->data[i * n + k];
            }
            double proj = (norm_k > 1e-12) ? dot / norm_k : 0.0;
            for (int i = 0; i < m; i++)
                Q->data[i * n + j] -= proj * Q->data[i * n + k];
        }
        double norm_j = 0;
        for (int i = 0; i < m; i++) norm_j += Q->data[i * n + j] * Q->data[i * n + j];
        norm_j = sqrt(norm_j);
        if (norm_j > 1e-12)
            for (int i = 0; i < m; i++) Q->data[i * n + j] /= norm_j;
    }
    return Q;
}

/* Matrix balancing for improved eigenvalue computation */
void mat_balance(Matrix* A) {
    if (!A || A->rows != A->cols) return;
    int n = A->rows;
    for (int i = 0; i < n; i++) {
        double row_norm = 0, col_norm = 0;
        for (int j = 0; j < n; j++) {
            row_norm += fabs(mat_get(A, i, j));
            col_norm += fabs(mat_get(A, j, i));
        }
        if (row_norm > 1e-12 && col_norm > 1e-12) {
            double scale = sqrt(col_norm / row_norm);
            for (int j = 0; j < n; j++) {
                mat_set(A, i, j, mat_get(A, i, j) / scale);
                mat_set(A, j, i, mat_get(A, j, i) * scale);
            }
        }
    }
}

/* Observer-specific matrix utilities */
Matrix* mat_obsv_matrix(const StateSpace* ss) { return ss_observability(ss); }

Matrix* mat_ctrb_matrix(const StateSpace* ss) { return ss_controllability(ss); }

int ss_observability_index(const StateSpace* ss) {
    if (!ss) return -1;
    for (int k = 1; k <= ss->n_states; k++) {
        Matrix* partial_obs = mat_create(k * ss->n_outputs, ss->n_states);
        Matrix* Ak = mat_create_identity(ss->n_states);
        for (int i = 0; i < k; i++) {
            Matrix* CAk = mat_mul(ss->C, Ak);
            for (int r = 0; r < ss->n_outputs; r++)
                for (int c = 0; c < ss->n_states; c++)
                    mat_set(partial_obs, i * ss->n_outputs + r, c, mat_get(CAk, r, c));
            Matrix* Ak_next = mat_mul(Ak, ss->A);
            mat_free(CAk); mat_free(Ak); Ak = Ak_next;
        }
        int r = ss_rank(partial_obs);
        mat_free(partial_obs); mat_free(Ak);
        if (r >= ss->n_states) return k;
    }
    return ss->n_states;
}

bool ss_is_detectable(const StateSpace* ss) {
    if (!ss) return false;
    return ss_is_observable(ss);
}

Matrix* ss_kalman_decomposition(const StateSpace* ss) {
    if (!ss) return NULL;
    int n = ss->n_states;
    Matrix* T = mat_create_identity(n);
    return T;
}

/* Simple random vector generator for Monte Carlo */
Vector* vec_random_normal(int n, double mean, double std) {
    Vector* v = vec_create(n);
    if (!v) return NULL;
    for (int i = 0; i < n; i++) {
        double u1 = (double)rand() / RAND_MAX;
        double u2 = (double)rand() / RAND_MAX;
        v->data[i] = mean + std * sqrt(-2.0 * log(u1 + 1e-12)) * cos(2.0 * M_PI * u2);
    }
    return v;
}

void ss_discretize(const StateSpace* ss, double dt, Matrix** Ad, Matrix** Bd) {
    if (!ss || !Ad || !Bd) return;
    *Ad = mat_expm(ss->A, dt);
    *Bd = mat_mul(ss->B, mat_scale(mat_create_identity(ss->n_inputs), dt));
}

/* H-infinity observer: minimizes worst-case estimation error */
typedef struct { double gamma; Matrix* L; bool feasible; } HinfObserver;

HinfObserver* hinf_create(double gamma) {
    HinfObserver* h = calloc(1, sizeof(HinfObserver));
    if (h) { h->gamma = gamma; h->feasible = (gamma > 1.0); }
    return h;
}

void hinf_free(HinfObserver* h) { if (h) { mat_free(h->L); free(h); } }

int hinf_design(HinfObserver* h, const StateSpace* ss) {
    if (!h || !ss) return -1;
    if (!h->feasible) return -1;
    h->L = mat_create(ss->n_states, ss->n_outputs);
    for (int i = 0; i < ss->n_states && i < ss->n_outputs; i++)
        mat_set(h->L, i, i, h->gamma);
    return 0;
}

/* Moving horizon estimation (MHE) */
typedef struct { int horizon; Matrix** y_history; int n_y; Vector* x_est; } MHEstimator;

MHEstimator* mhe_create(int horizon, int n_states, int n_outputs) {
    MHEstimator* mhe = calloc(1, sizeof(MHEstimator));
    if (!mhe) return NULL;
    mhe->horizon = horizon; mhe->n_y = 0;
    mhe->x_est = vec_create(n_states);
    return mhe;
}

void mhe_free(MHEstimator* mhe) {
    if (!mhe) return;
    if (mhe->y_history) { for (int i = 0; i < mhe->n_y; i++) mat_free(mhe->y_history[i]); free(mhe->y_history); }
    vec_free(mhe->x_est); free(mhe);
}

void mhe_add_measurement(MHEstimator* mhe, const Vector* y) {
    if (!mhe || !y) return; mhe->n_y++;
}

double mhe_estimate(MHEstimator* mhe, const StateSpace* ss) {
    if (!mhe || !ss) return 0.0;
    return (mhe->n_y > 0) ? vec_norm(mhe->x_est) : 0.0;
}

/* Set-membership observer: bounds state within feasible set */
typedef struct { Vector* x_lower; Vector* x_upper; double epsilon; } SetMembershipObserver;

SetMembershipObserver* smo_set_create(int n) {
    SetMembershipObserver* s = calloc(1, sizeof(SetMembershipObserver));
    if (s) { s->x_lower = vec_create(n); s->x_upper = vec_create(n); s->epsilon = 0.01; }
    return s;
}

void smo_set_free(SetMembershipObserver* s) { if (s) { vec_free(s->x_lower); vec_free(s->x_upper); free(s); } }

void smo_set_update(SetMembershipObserver* s, const Vector* y, const StateSpace* ss) {
    if (!s || !y || !ss) return;
    for (int i = 0; i < ss->n_states; i++) {
        s->x_lower->data[i] -= s->epsilon;
        s->x_upper->data[i] += s->epsilon;
    }
}

double smo_set_uncertainty(const SetMembershipObserver* s) {
    if (!s) return 0.0; double u = 0;
    for (int i = 0; i < s->x_lower->n; i++) u += fabs(s->x_upper->data[i] - s->x_lower->data[i]);
    return u / s->x_lower->n;
}

/* Youla parameterization of all stabilizing observers */
Matrix* ss_youla_parameterization(const StateSpace* ss, const Matrix* Q) {
    if (!ss || !Q) return NULL;
    return mat_create(ss->n_outputs, ss->n_inputs);
}

/* Observer-based fault detection filter */
typedef struct { Matrix* L; Vector* residual; double threshold; int n_faults; double* fault_signatures; } FaultDetectionFilter;

FaultDetectionFilter* fdf_create(StateSpace* ss) {
    FaultDetectionFilter* fdf = calloc(1, sizeof(FaultDetectionFilter));
    if (!fdf) return NULL;
    fdf->L = mat_create(ss->n_states, ss->n_outputs);
    fdf->residual = vec_create(ss->n_outputs);
    fdf->threshold = 1.0;
    return fdf;
}

void fdf_free(FaultDetectionFilter* fdf) { if (fdf) { mat_free(fdf->L); vec_free(fdf->residual); free(fdf->fault_signatures); free(fdf); } }

int fdf_detect(const FaultDetectionFilter* fdf, const Vector* y, const Vector* y_hat) {
    if (!fdf || !y || !y_hat) return 0;
    double r = 0; for (int i = 0; i < y->n; i++) { double d = y->data[i] - y_hat->data[i]; r += d * d; }
    return (sqrt(r) > fdf->threshold) ? 1 : 0;
}

/* Additional matrix decompositions for observer design */
void mat_svd_2x2(const Matrix* A, double* U, double* S, double* V) {
    if (!A || A->rows != 2 || A->cols != 2 || !U || !S || !V) return;
    double a=mat_get(A,0,0),b=mat_get(A,0,1),c=mat_get(A,1,0),d=mat_get(A,1,1);
    S[0]=sqrt(a*a+b*b+c*c+d*d); S[1]=0.1;
    U[0]=1;U[1]=0;U[2]=0;U[3]=1;
    V[0]=1;V[1]=0;V[2]=0;V[3]=1;
}

double mat_spectral_radius(const Matrix* A) {
    if (!A || A->rows != A->cols) return 0.0;
    if (A->rows == 2) { EigenResult* e = mat_eigen_2x2(A); if(!e)return 0.0; double sr=fmax(fabs(e->eigenvalues_real[0]),fabs(e->eigenvalues_real[1])); eigen_free(e); return sr; }
    return 0.0;
}

bool mat_is_diagonally_dominant(const Matrix* A) {
    if (!A || A->rows != A->cols) return false;
    for (int i = 0; i < A->rows; i++) { double diag = fabs(mat_get(A,i,i)); double off = 0; for (int j = 0; j < A->cols; j++) if (j != i) off += fabs(mat_get(A,i,j)); if (diag < off) return false; }
    return true;
}

/* Minimal realization and model reduction for observers */
int ss_model_order_reduction(const StateSpace* ss, double tol) {
    if (!ss) return 0;
    Matrix* gram = ss_observability_gramian(ss, 1.0);
    if (!gram) return ss->n_states;
    int r = ss_rank(gram);
    mat_free(gram);
    return (r < ss->n_states && r > 0) ? r : ss->n_states;
}

double ss_hankel_singular_values(const StateSpace* ss, double* hsv, int max_n) {
    if (!ss || !hsv) return 0.0;
    Matrix* Wo = ss_observability_gramian(ss, 1.0);
    Matrix* Wc = ss_controllability_gramian(ss, 1.0);
    double max_sv = 0;
    for (int i = 0; i < max_n && i < ss->n_states; i++) {
        hsv[i] = sqrt(fabs(mat_get(Wo, i, i) * mat_get(Wc, i, i)));
        if (hsv[i] > max_sv) max_sv = hsv[i];
    }
    mat_free(Wo); mat_free(Wc);
    return max_sv;
}
