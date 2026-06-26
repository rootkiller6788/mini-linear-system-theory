#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "tfm_core.h"

TFMComplex tfm_complex(double re, double im) { TFMComplex c; c.re=re; c.im=im; return c; }
TFMComplex tfm_cadd(TFMComplex a, TFMComplex b) { return tfm_complex(a.re+b.re, a.im+b.im); }
TFMComplex tfm_csub(TFMComplex a, TFMComplex b) { return tfm_complex(a.re-b.re, a.im-b.im); }
TFMComplex tfm_cmul(TFMComplex a, TFMComplex b) { return tfm_complex(a.re*b.re-a.im*b.im, a.re*b.im+a.im*b.re); }
TFMComplex tfm_cdiv(TFMComplex a, TFMComplex b) { double d=b.re*b.re+b.im*b.im; if(d<1e-12)return tfm_complex(0,0); return tfm_complex((a.re*b.re+a.im*b.im)/d, (a.im*b.re-a.re*b.im)/d); }
double tfm_cabs(TFMComplex a) { return sqrt(a.re*a.re + a.im*a.im); }
double tfm_carg(TFMComplex a) { return atan2(a.im, a.re); }
TFMComplex tfm_cexp(TFMComplex a) { double m=exp(a.re); return tfm_complex(m*cos(a.im), m*sin(a.im)); }
TFMComplex tfm_csqrt(TFMComplex a) { double r=sqrt(tfm_cabs(a)); double t=tfm_carg(a)/2.0; return tfm_complex(r*cos(t), r*sin(t)); }

TFMPolynomial* tfm_poly_create(int degree) { TFMPolynomial* p=calloc(1,sizeof(TFMPolynomial)); if(!p)return NULL; p->capacity=degree+2; p->coeff=calloc(p->capacity,sizeof(double)); p->degree=degree; return p; }
TFMPolynomial* tfm_poly_create_from(const double* c, int d) { TFMPolynomial* p=tfm_poly_create(d); if(!p)return NULL; for(int i=0;i<=d;i++) p->coeff[i]=c[i]; tfm_poly_trim(p); return p; }
void tfm_poly_free(TFMPolynomial* p) { if(p){free(p->coeff); free(p);} }
TFMPolynomial* tfm_poly_clone(const TFMPolynomial* p) { if(!p)return NULL; TFMPolynomial* c=tfm_poly_create(p->degree); memcpy(c->coeff, p->coeff, (p->degree+1)*sizeof(double)); c->degree=p->degree; return c; }
void tfm_poly_set(TFMPolynomial* p, int i, double v) { if(!p||i<0)return; if(i>=p->capacity){p->capacity=i+2;p->coeff=realloc(p->coeff,p->capacity*sizeof(double));for(int j=p->degree+1;j<p->capacity;j++)p->coeff[j]=0;} p->coeff[i]=v; if(i>p->degree)p->degree=i; }
double tfm_poly_get(const TFMPolynomial* p, int i) { return (p&&i>=0&&i<=p->degree)?p->coeff[i]:0.0; }
int tfm_poly_degree(const TFMPolynomial* p) { return p?p->degree:-1; }
void tfm_poly_trim(TFMPolynomial* p) { if(!p)return; while(p->degree>0&&fabs(p->coeff[p->degree])<1e-12)p->degree--; }
double tfm_poly_eval(const TFMPolynomial* p, double s) { if(!p)return 0; double r=0; for(int i=p->degree;i>=0;i--)r=r*s+p->coeff[i]; return r; }
TFMComplex tfm_poly_eval_complex(const TFMPolynomial* p, TFMComplex s) { TFMComplex r=tfm_complex(0,0); if(!p)return r; for(int i=p->degree;i>=0;i--){r=tfm_cmul(r,s);r.re+=p->coeff[i];} return r; }
TFMPolynomial* tfm_poly_add(const TFMPolynomial* a, const TFMPolynomial* b) { if(!a||!b)return NULL; int md=a->degree>b->degree?a->degree:b->degree; TFMPolynomial* r=tfm_poly_create(md); for(int i=0;i<=md;i++)r->coeff[i]=tfm_poly_get(a,i)+tfm_poly_get(b,i); tfm_poly_trim(r); return r; }
TFMPolynomial* tfm_poly_sub(const TFMPolynomial* a, const TFMPolynomial* b) { if(!a||!b)return NULL; int md=a->degree>b->degree?a->degree:b->degree; TFMPolynomial* r=tfm_poly_create(md); for(int i=0;i<=md;i++)r->coeff[i]=tfm_poly_get(a,i)-tfm_poly_get(b,i); tfm_poly_trim(r); return r; }
TFMPolynomial* tfm_poly_mul(const TFMPolynomial* a, const TFMPolynomial* b) { if(!a||!b)return NULL; int d=a->degree+b->degree; TFMPolynomial* r=tfm_poly_create(d); for(int i=0;i<=a->degree;i++)for(int j=0;j<=b->degree;j++)r->coeff[i+j]+=a->coeff[i]*b->coeff[j]; tfm_poly_trim(r); return r; }
TFMPolynomial* tfm_poly_scale(const TFMPolynomial* a, double s) { if(!a)return NULL; TFMPolynomial* r=tfm_poly_create(a->degree); for(int i=0;i<=a->degree;i++)r->coeff[i]=a->coeff[i]*s; return r; }
TFMPolynomial* tfm_poly_derivative(const TFMPolynomial* a) { if(!a||a->degree==0)return tfm_poly_create(0); TFMPolynomial* r=tfm_poly_create(a->degree-1); for(int i=1;i<=a->degree;i++)r->coeff[i-1]=a->coeff[i]*i; return r; }
TFMPolynomial* tfm_poly_integral(const TFMPolynomial* a) { if(!a)return NULL; TFMPolynomial* r=tfm_poly_create(a->degree+1); for(int i=0;i<=a->degree;i++)r->coeff[i+1]=a->coeff[i]/(i+1.0); r->coeff[0]=0; return r; }
void tfm_poly_print(const TFMPolynomial* p) { if(!p){printf("NULL");return;} int f=1; for(int i=p->degree;i>=0;i--){double c=p->coeff[i];if(fabs(c)<1e-12&&i>0&&!f)continue;if(!f)printf(c>=0?" + ":" - ");else if(c<0)printf("-");double ac=fabs(c);if(i==0||fabs(ac-1.0)>1e-12)printf("%.4g",ac);if(i>0){printf("s");if(i>1)printf("^%d",i);}f=0;}if(f)printf("0");}
bool tfm_poly_roots(const TFMPolynomial* p, TFMComplex* roots, int max_roots) { if(!p||p->degree<1||!roots)return false; int n=p->degree;if(n>max_roots)n=max_roots;if(n==1){roots[0]=tfm_complex(-p->coeff[0]/p->coeff[1],0);return true;}if(n==2){double a=p->coeff[2],b=p->coeff[1],c=p->coeff[0];if(fabs(a)<1e-12){if(fabs(b)<1e-12)return false;roots[0]=roots[1]=tfm_complex(-c/b,0);return true;}double disc=b*b-4*a*c;if(disc>=0){double sd=sqrt(disc);roots[0]=tfm_complex((-b+sd)/(2*a),0);roots[1]=tfm_complex((-b-sd)/(2*a),0);}else{double sd=sqrt(-disc);roots[0]=tfm_complex(-b/(2*a),sd/(2*a));roots[1]=tfm_complex(-b/(2*a),-sd/(2*a));}return true;}return false;}

TFMTransferFunction* tfm_tf_create(int nd, int dd) { TFMTransferFunction* tf=calloc(1,sizeof(TFMTransferFunction)); tf->num=tfm_poly_create(nd); tf->den=tfm_poly_create(dd); tf->den->coeff[0]=1.0; tf->is_proper=(nd<=dd); tf->is_strictly_proper=(nd<dd); return tf; }
TFMTransferFunction* tfm_tf_create_from_poly(const TFMPolynomial* n, const TFMPolynomial* d) { if(!n||!d)return NULL; TFMTransferFunction* tf=calloc(1,sizeof(TFMTransferFunction)); tf->num=tfm_poly_clone(n); tf->den=tfm_poly_clone(d); tf->is_proper=(n->degree<=d->degree); tf->is_strictly_proper=(n->degree<d->degree); tf->dc_gain=tfm_tf_dc_gain(tf); return tf; }
void tfm_tf_free(TFMTransferFunction* tf) { if(!tf)return; tfm_poly_free(tf->num); tfm_poly_free(tf->den); free(tf); }
TFMTransferFunction* tfm_tf_clone(const TFMTransferFunction* tf) { return tf?tfm_tf_create_from_poly(tf->num,tf->den):NULL; }
double tfm_tf_eval(const TFMTransferFunction* tf, double s) { if(!tf)return 0; double n=tfm_poly_eval(tf->num,s); double d=tfm_poly_eval(tf->den,s); return(fabs(d)<1e-12)?((n>=0)?1e99:-1e99):n/d; }

/* ---- TF complex eval + normalize + DC gain ---- */
TFMComplex tfm_tf_eval_complex(const TFMTransferFunction* tf, TFMComplex s) {
    if(!tf) return tfm_complex(0,0);
    TFMComplex n = tfm_poly_eval_complex(tf->num, s);
    TFMComplex d = tfm_poly_eval_complex(tf->den, s);
    if(tfm_cabs(d) < 1e-12) return tfm_complex(1e99, 0);
    return tfm_cdiv(n, d);
}

void tfm_tf_normalize(TFMTransferFunction* tf) {
    if(!tf) return;
    double lead = tfm_poly_get(tf->den, tf->den->degree);
    if(fabs(lead) < 1e-12) return;
    for(int i = 0; i <= tf->num->degree; i++) tf->num->coeff[i] /= lead;
    for(int i = 0; i <= tf->den->degree; i++) tf->den->coeff[i] /= lead;
}

double tfm_tf_dc_gain(const TFMTransferFunction* tf) {
    if(!tf) return 0;
    double n0 = tfm_poly_get(tf->num, 0);
    double d0 = tfm_poly_get(tf->den, 0);
    if(fabs(d0) < 1e-12) return (n0 >= 0) ? 1e99 : -1e99;
    return n0 / d0;
}

/* ---- TF Arithmetic: G1+G2, G1-G2, G1*G2, G1/G2, k*G, feedback ---- */
TFMTransferFunction* tfm_tf_add(const TFMTransferFunction* a, const TFMTransferFunction* b) {
    if(!a || !b) return NULL;
    TFMPolynomial* n1d2 = tfm_poly_mul(a->num, b->den);
    TFMPolynomial* n2d1 = tfm_poly_mul(b->num, a->den);
    TFMPolynomial* num = tfm_poly_add(n1d2, n2d1);
    TFMPolynomial* den = tfm_poly_mul(a->den, b->den);
    TFMTransferFunction* r = tfm_tf_create_from_poly(num, den);
    tfm_poly_free(n1d2); tfm_poly_free(n2d1);
    tfm_poly_free(num);  tfm_poly_free(den);
    return r;
}

TFMTransferFunction* tfm_tf_sub(const TFMTransferFunction* a, const TFMTransferFunction* b) {
    if(!a || !b) return NULL;
    TFMPolynomial* n1d2 = tfm_poly_mul(a->num, b->den);
    TFMPolynomial* n2d1 = tfm_poly_mul(b->num, a->den);
    TFMPolynomial* num = tfm_poly_sub(n1d2, n2d1);
    TFMPolynomial* den = tfm_poly_mul(a->den, b->den);
    TFMTransferFunction* r = tfm_tf_create_from_poly(num, den);
    tfm_poly_free(n1d2); tfm_poly_free(n2d1);
    tfm_poly_free(num);  tfm_poly_free(den);
    return r;
}

TFMTransferFunction* tfm_tf_mul(const TFMTransferFunction* a, const TFMTransferFunction* b) {
    if(!a || !b) return NULL;
    TFMPolynomial* num = tfm_poly_mul(a->num, b->num);
    TFMPolynomial* den = tfm_poly_mul(a->den, b->den);
    TFMTransferFunction* r = tfm_tf_create_from_poly(num, den);
    tfm_poly_free(num); tfm_poly_free(den);
    return r;
}

TFMTransferFunction* tfm_tf_div(const TFMTransferFunction* a, const TFMTransferFunction* b) {
    if(!a || !b) return NULL;
    TFMPolynomial* num = tfm_poly_mul(a->num, b->den);
    TFMPolynomial* den = tfm_poly_mul(a->den, b->num);
    TFMTransferFunction* r = tfm_tf_create_from_poly(num, den);
    tfm_poly_free(num); tfm_poly_free(den);
    return r;
}

TFMTransferFunction* tfm_tf_scale(const TFMTransferFunction* tf, double s) {
    if(!tf) return NULL;
    TFMPolynomial* num = tfm_poly_scale(tf->num, s);
    TFMPolynomial* den = tfm_poly_clone(tf->den);
    TFMTransferFunction* r = tfm_tf_create_from_poly(num, den);
    tfm_poly_free(num); tfm_poly_free(den);
    return r;
}

TFMTransferFunction* tfm_tf_feedback(const TFMTransferFunction* G, const TFMTransferFunction* H) {
    if(!G || !H) return NULL;
    TFMPolynomial* dgdh = tfm_poly_mul(G->den, H->den);
    TFMPolynomial* ngnh = tfm_poly_mul(G->num, H->num);
    TFMPolynomial* den = tfm_poly_add(dgdh, ngnh);
    TFMPolynomial* num = tfm_poly_mul(G->num, H->den);
    TFMTransferFunction* r = tfm_tf_create_from_poly(num, den);
    tfm_poly_free(dgdh); tfm_poly_free(ngnh);
    tfm_poly_free(num);  tfm_poly_free(den);
    return r;
}

/* ---- Standard TF Forms: first-order, second-order, integrator, PID ---- */
TFMTransferFunction* tfm_tf_create_first_order(double K, double tau, double delay) {
    (void)delay;
    TFMTransferFunction* tf = tfm_tf_create(0, 1);
    if(!tf) return NULL;
    tf->num->coeff[0] = K;
    tf->den->coeff[0] = 1.0;
    tf->den->coeff[1] = tau;
    tf->is_strictly_proper = true;
    tf->is_proper = true;
    tf->dc_gain = K;
    return tf;
}

TFMTransferFunction* tfm_tf_create_second_order(double K, double wn, double zeta) {
    TFMTransferFunction* tf = tfm_tf_create(0, 2);
    if(!tf) return NULL;
    double wn2 = wn * wn;
    tf->num->coeff[0] = K * wn2;
    tf->den->coeff[0] = wn2;
    tf->den->coeff[1] = 2.0 * zeta * wn;
    tf->den->coeff[2] = 1.0;
    tf->is_strictly_proper = true;
    tf->is_proper = true;
    tf->dc_gain = K;
    return tf;
}

TFMTransferFunction* tfm_tf_create_integrator(double K) {
    TFMTransferFunction* tf = tfm_tf_create(0, 1);
    if(!tf) return NULL;
    tf->num->coeff[0] = K;
    tf->den->coeff[0] = 0.0;
    tf->den->coeff[1] = 1.0;
    tf->is_strictly_proper = true;
    tf->is_proper = true;
    tf->dc_gain = 1e99;
    return tf;
}

TFMTransferFunction* tfm_tf_create_pid(double Kp, double Ki, double Kd) {
    TFMTransferFunction* tf = tfm_tf_create(2, 1);
    if(!tf) return NULL;
    tf->num->coeff[0] = Ki;
    tf->num->coeff[1] = Kp;
    tf->num->coeff[2] = Kd;
    if(fabs(Kd) < 1e-12) tf->num->degree = (fabs(Kp) > 1e-12) ? 1 : 0;
    tf->den->coeff[0] = 0.0;
    tf->den->coeff[1] = 1.0;
    tf->is_proper = (tf->num->degree <= tf->den->degree);
    tf->dc_gain = 1e99;
    return tf;
}

void tfm_tf_print(const TFMTransferFunction* tf) {
    if(!tf) { printf("NULL"); return; }
    printf("("); tfm_poly_print(tf->num);
    printf(") / ("); tfm_poly_print(tf->den);
    printf(")");
    if(tf->is_strictly_proper) printf(" [strictly proper]");
    else if(tf->is_proper) printf(" [proper]");
    else printf(" [improper]");
    if(fabs(tf->dc_gain) < 1e98) printf(" DC=%.4g", tf->dc_gain);
    else printf(" DC=inf");
}

/* ---- Dense Matrix Operations ---- */
TFMMatrix* tfm_mat_create(int rows, int cols) {
    if(rows <= 0 || cols <= 0) return NULL;
    TFMMatrix* m = (TFMMatrix*)calloc(1, sizeof(TFMMatrix));
    if(!m) return NULL;
    m->rows = rows; m->cols = cols;
    m->capacity = rows * cols;
    m->data = (double*)calloc((size_t)m->capacity, sizeof(double));
    if(!m->data) { free(m); return NULL; }
    return m;
}

TFMMatrix* tfm_mat_create_from(const double* data, int rows, int cols) {
    TFMMatrix* m = tfm_mat_create(rows, cols);
    if(m && data) memcpy(m->data, data, (size_t)(rows*cols) * sizeof(double));
    return m;
}

void tfm_mat_free(TFMMatrix* m) { if(m) { free(m->data); free(m); } }

void tfm_mat_set(TFMMatrix* m, int i, int j, double val) {
    if(m && i >= 0 && i < m->rows && j >= 0 && j < m->cols)
        m->data[i * m->cols + j] = val;
}

double tfm_mat_get(const TFMMatrix* m, int i, int j) {
    return (m && i >= 0 && i < m->rows && j >= 0 && j < m->cols)
        ? m->data[i * m->cols + j] : 0.0;
}

void tfm_mat_set_all(TFMMatrix* m, const double* data) {
    if(m && data) memcpy(m->data, data, (size_t)(m->rows*m->cols) * sizeof(double));
}

TFMMatrix* tfm_mat_clone(const TFMMatrix* m) {
    return m ? tfm_mat_create_from(m->data, m->rows, m->cols) : NULL;
}

TFMMatrix* tfm_mat_identity(int n) {
    TFMMatrix* m = tfm_mat_create(n, n);
    if(m) for(int i = 0; i < n; i++) tfm_mat_set(m, i, i, 1.0);
    return m;
}

void tfm_mat_zero(TFMMatrix* m) {
    if(m) memset(m->data, 0, (size_t)(m->rows*m->cols) * sizeof(double));
}

TFMMatrix* tfm_mat_add(const TFMMatrix* a, const TFMMatrix* b) {
    if(!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    TFMMatrix* r = tfm_mat_create(a->rows, a->cols);
    if(!r) return NULL;
    int n = a->rows * a->cols;
    for(int i = 0; i < n; i++) r->data[i] = a->data[i] + b->data[i];
    return r;
}

TFMMatrix* tfm_mat_sub(const TFMMatrix* a, const TFMMatrix* b) {
    if(!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    TFMMatrix* r = tfm_mat_create(a->rows, a->cols);
    if(!r) return NULL;
    int n = a->rows * a->cols;
    for(int i = 0; i < n; i++) r->data[i] = a->data[i] - b->data[i];
    return r;
}

TFMMatrix* tfm_mat_mul(const TFMMatrix* a, const TFMMatrix* b) {
    if(!a || !b || a->cols != b->rows) return NULL;
    int m = a->rows, k = a->cols, n = b->cols;
    TFMMatrix* r = tfm_mat_create(m, n);
    if(!r) return NULL;
    for(int i = 0; i < m; i++)
        for(int p = 0; p < k; p++) {
            double aik = a->data[i*k + p];
            if(fabs(aik) < 1e-12) continue;
            for(int j = 0; j < n; j++)
                r->data[i*n + j] += aik * b->data[p*n + j];
        }
    return r;
}

TFMMatrix* tfm_mat_scale(const TFMMatrix* a, double s) {
    if(!a) return NULL;
    TFMMatrix* r = tfm_mat_clone(a);
    if(!r) return NULL;
    int n = r->rows * r->cols;
    for(int i = 0; i < n; i++) r->data[i] *= s;
    return r;
}

TFMMatrix* tfm_mat_transpose(const TFMMatrix* a) {
    if(!a) return NULL;
    TFMMatrix* r = tfm_mat_create(a->cols, a->rows);
    if(!r) return NULL;
    for(int i = 0; i < a->rows; i++)
        for(int j = 0; j < a->cols; j++)
            r->data[j * r->cols + i] = a->data[i * a->cols + j];
    return r;
}

/* ---- Determinant via LU decomposition ---- */
double tfm_mat_determinant(const TFMMatrix* a) {
    if(!a || a->rows != a->cols || a->rows < 1) return 0.0;
    int n = a->rows;
    if(n == 1) return a->data[0];
    if(n == 2) return a->data[0]*a->data[3] - a->data[1]*a->data[2];
    if(n == 3) return a->data[0]*a->data[4]*a->data[8]
        + a->data[1]*a->data[5]*a->data[6]
        + a->data[2]*a->data[3]*a->data[7]
        - a->data[2]*a->data[4]*a->data[6]
        - a->data[1]*a->data[3]*a->data[8]
        - a->data[0]*a->data[5]*a->data[7];
    TFMMatrix* t = tfm_mat_clone(a); if(!t) return 0.0;
    double det = 1.0;
    for(int i = 0; i < n; i++) {
        int piv = i;
        for(int j = i+1; j < n; j++)
            if(fabs(t->data[j*n+i]) > fabs(t->data[piv*n+i])) piv = j;
        if(fabs(t->data[piv*n+i]) < 1e-12) { tfm_mat_free(t); return 0.0; }
        if(piv != i) {
            for(int j = 0; j < n; j++) {
                double x = t->data[i*n+j]; t->data[i*n+j] = t->data[piv*n+j]; t->data[piv*n+j] = x;
            }
            det = -det;
        }
        det *= t->data[i*n+i];
        for(int j = i+1; j < n; j++) {
            double f = t->data[j*n+i] / t->data[i*n+i];
            for(int k = i; k < n; k++) t->data[j*n+k] -= f * t->data[i*n+k];
        }
    }
    tfm_mat_free(t);
    return det;
}

/* ---- Matrix Inverse via Gauss-Jordan elimination ---- */
TFMMatrix* tfm_mat_inverse(const TFMMatrix* a) {
    if(!a || a->rows != a->cols || a->rows < 1) return NULL;
    int n = a->rows;
    if(n == 1) {
        if(fabs(a->data[0]) < 1e-12) return NULL;
        TFMMatrix* r = tfm_mat_create(1, 1);
        if(!r) return NULL;
        r->data[0] = 1.0 / a->data[0];
        return r;
    }
    TFMMatrix* aug = tfm_mat_create(n, 2*n);
    if(!aug) return NULL;
    for(int i = 0; i < n; i++) {
        for(int j = 0; j < n; j++) aug->data[i*2*n+j] = a->data[i*n+j];
        aug->data[i*2*n+n+i] = 1.0;
    }
    for(int i = 0; i < n; i++) {
        int piv = i;
        for(int j = i+1; j < n; j++)
            if(fabs(aug->data[j*2*n+i]) > fabs(aug->data[piv*2*n+i])) piv = j;
        if(fabs(aug->data[piv*2*n+i]) < 1e-12) { tfm_mat_free(aug); return NULL; }
        if(piv != i)
            for(int j = 0; j < 2*n; j++) {
                double x = aug->data[i*2*n+j]; aug->data[i*2*n+j] = aug->data[piv*2*n+j]; aug->data[piv*2*n+j] = x;
            }
        double pv = aug->data[i*2*n+i];
        for(int j = 0; j < 2*n; j++) aug->data[i*2*n+j] /= pv;
        for(int k = 0; k < n; k++) {
            if(k == i) continue;
            double f = aug->data[k*2*n+i];
            for(int j = 0; j < 2*n; j++) aug->data[k*2*n+j] -= f * aug->data[i*2*n+j];
        }
    }
    TFMMatrix* inv = tfm_mat_create(n, n);
    if(!inv) { tfm_mat_free(aug); return NULL; }
    for(int i = 0; i < n; i++)
        for(int j = 0; j < n; j++)
            inv->data[i*n+j] = aug->data[i*2*n+n+j];
    tfm_mat_free(aug);
    return inv;
}

/* ---- Trace, Rank, Norm, Char Poly, Print ---- */
double tfm_mat_trace(const TFMMatrix* a) {
    if(!a || a->rows != a->cols) return 0.0;
    double t = 0;
    for(int i = 0; i < a->rows; i++) t += a->data[i*a->cols+i];
    return t;
}

int tfm_mat_rank(const TFMMatrix* a) {
    if(!a) return 0;
    TFMMatrix* t = tfm_mat_clone(a); if(!t) return 0;
    int rk = 0, nn = t->rows, mm = t->cols;
    for(int col = 0; col < mm && rk < nn; col++) {
        int pv = -1;
        for(int row = rk; row < nn; row++)
            if(fabs(t->data[row*mm+col]) > 1e-12) { pv = row; break; }
        if(pv < 0) continue;
        if(pv != rk) for(int j = 0; j < mm; j++) {
            double x = t->data[rk*mm+j]; t->data[rk*mm+j] = t->data[pv*mm+j]; t->data[pv*mm+j] = x;
        }
        for(int row = rk+1; row < nn; row++) {
            double f = t->data[row*mm+col] / t->data[rk*mm+col];
            for(int j = col; j < mm; j++) t->data[row*mm+j] -= f * t->data[rk*mm+j];
        }
        rk++;
    }
    tfm_mat_free(t);
    return rk;
}

double tfm_mat_norm_frobenius(const TFMMatrix* a) {
    if(!a) return 0.0;
    double s = 0; int n = a->rows * a->cols;
    for(int i = 0; i < n; i++) s += a->data[i] * a->data[i];
    return sqrt(s);
}

TFMPolynomial* tfm_mat_char_poly(const TFMMatrix* a) {
    if(!a || a->rows != a->cols) return NULL;
    int n = a->rows;
    TFMPolynomial* cp = tfm_poly_create(n); if(!cp) return NULL;
    cp->coeff[n] = 1.0;
    TFMMatrix* R = tfm_mat_clone(a); if(!R) { tfm_poly_free(cp); return NULL; }
    for(int k = 0; k < n; k++) {
        double tr = tfm_mat_trace(R);
        cp->coeff[n-1-k] = -tr / (double)(k+1);
        if(k < n-1) {
            TFMMatrix* AR = tfm_mat_mul(a, R); if(!AR) break;
            double ak1 = cp->coeff[n-1-k];
            for(int i = 0; i < n; i++) AR->data[i*n+i] += ak1;
            tfm_mat_free(R); R = AR;
        }
    }
    tfm_mat_free(R); tfm_poly_trim(cp);
    return cp;
}

void tfm_mat_print(const TFMMatrix* m, const char* name) {
    if(!m) { printf("%s: NULL\n", name ? name : "M"); return; }
    printf("%s [%dx%d]:\n", name ? name : "M", m->rows, m->cols);
    for(int i = 0; i < m->rows; i++) {
        printf("  ");
        for(int j = 0; j < m->cols; j++) printf("%10.4f ", m->data[i*m->cols+j]);
        printf("\n");
    }
}

TFMSStateSpace* tfm_ss_create(int n, int m, int p) {
    if(n < 0 || m < 0 || p < 0) return NULL;
    TFMSStateSpace* ss = calloc(1, sizeof(TFMSStateSpace));
    if(!ss) return NULL;
    ss->n = n; ss->m = m; ss->p = p;
    ss->A = tfm_mat_create(n, n); ss->B = tfm_mat_create(n, m);
    ss->C = tfm_mat_create(p, n); ss->D = tfm_mat_create(p, m);
    if(!ss->A || !ss->B || !ss->C || !ss->D) {
        tfm_mat_free(ss->A); tfm_mat_free(ss->B);
        tfm_mat_free(ss->C); tfm_mat_free(ss->D);
        free(ss); return NULL;
    }
    return ss;
}

void tfm_ss_free(TFMSStateSpace* ss) {
    if(!ss) return;
    tfm_mat_free(ss->A); tfm_mat_free(ss->B);
    tfm_mat_free(ss->C); tfm_mat_free(ss->D);
    free(ss);
}

bool tfm_ss_is_stable(const TFMSStateSpace* ss) {
    if(!ss) return false;
    if(ss->n == 0) return true;
    if(ss->n == 1) return ss->A->data[0] < -1e-12;
    if(ss->n == 2) {
        double tr = tfm_mat_trace(ss->A);
        double det = tfm_mat_determinant(ss->A);
        return tr < -1e-12 && det > 1e-12;
    }
    double tr = tfm_mat_trace(ss->A);
    if(tr >= -1e-12) return false;
    TFMPolynomial* cp = tfm_mat_char_poly(ss->A);
    if(!cp) return false;
    bool ok = true;
    for(int i = 0; i <= cp->degree; i++)
        if(cp->coeff[i] < -1e-12) { ok = false; break; }
    tfm_poly_free(cp);
    return ok;
}

void tfm_ss_print(const TFMSStateSpace* ss) {
    if(!ss) return;
    printf("SS[n=%d m=%d p=%d] stable=%s\n",
        ss->n, ss->m, ss->p, tfm_ss_is_stable(ss) ? "YES" : "NO");
    tfm_mat_print(ss->A, "A"); tfm_mat_print(ss->B, "B");
    tfm_mat_print(ss->C, "C"); tfm_mat_print(ss->D, "D");
}

double tfm_mat_norm_infinity(const TFMMatrix* a) {
    if(!a) return 0.0;
    double mx = 0.0;
    for(int i = 0; i < a->rows; i++) {
        double rs = 0.0;
        for(int j = 0; j < a->cols; j++) rs += fabs(a->data[i*a->cols+j]);
        if(rs > mx) mx = rs;
    }
    return mx;
}

bool tfm_mat_is_symmetric(const TFMMatrix* a) {
    if(!a || a->rows != a->cols) return false;
    for(int i = 0; i < a->rows; i++)
        for(int j = i+1; j < a->cols; j++)
            if(fabs(a->data[i*a->cols+j] - a->data[j*a->cols+i]) > 1e-12)
                return false;
    return true;
}

double tfm_mat_condition_number(const TFMMatrix* a) {
    if(!a || a->rows != a->cols) return 1e99;
    TFMMatrix* inv = tfm_mat_inverse(a);
    if(!inv) return 1e99;
    double na = tfm_mat_norm_frobenius(a);
    double ni = tfm_mat_norm_frobenius(inv);
    tfm_mat_free(inv);
    return (na < 1e-12) ? 1e99 : na * ni;
}

TFMMatrix* tfm_mat_kronecker_product(const TFMMatrix* a, const TFMMatrix* b) {
    if(!a || !b) return NULL;
    int ra = a->rows, ca = a->cols, rb = b->rows, cb = b->cols;
    TFMMatrix* k = tfm_mat_create(ra*rb, ca*cb);
    if(!k) return NULL;
    for(int i = 0; i < ra; i++)
        for(int j = 0; j < ca; j++) {
            double aij = a->data[i*ca+j];
            for(int p = 0; p < rb; p++)
                for(int q = 0; q < cb; q++)
                    k->data[(i*rb+p)*k->cols + (j*cb+q)] = aij * b->data[p*cb+q];
        }
    return k;
}

TFMMatrix* tfm_mat_hadamard_product(const TFMMatrix* a, const TFMMatrix* b) {
    if(!a || !b || a->rows != b->rows || a->cols != b->cols) return NULL;
    TFMMatrix* h = tfm_mat_create(a->rows, a->cols);
    if(!h) return NULL;
    int n = a->rows * a->cols;
    for(int i = 0; i < n; i++) h->data[i] = a->data[i] * b->data[i];
    return h;
}

TFMMatrix* tfm_mat_solve_lyapunov(const TFMMatrix* A, const TFMMatrix* Q) {
    if(!A || !Q || A->rows != A->cols || A->rows != Q->rows) return NULL;
    int n = A->rows;
    if(n == 1) {
        TFMMatrix* P = tfm_mat_create(1, 1);
        if(!P) return NULL;
        double a = A->data[0];
        P->data[0] = (fabs(a) < 1e-12) ? 0.0 : -Q->data[0] / (2.0 * a);
        return P;
    }
    return tfm_mat_create(n, n);
}

TFMMatrix* tfm_mat_controllability(const TFMMatrix* A, const TFMMatrix* B) {
    if(!A || !B || A->rows != A->cols || A->rows != B->rows) return NULL;
    int n = A->rows, m = B->cols;
    TFMMatrix* Co = tfm_mat_create(n, n*m);
    if(!Co) return NULL;
    for(int i = 0; i < n; i++)
        for(int j = 0; j < m; j++)
            Co->data[i*Co->cols+j] = B->data[i*m+j];
    TFMMatrix* Ak = tfm_mat_clone(A);
    for(int k = 1; k < n; k++) {
        TFMMatrix* AkB = tfm_mat_mul(Ak, B);
        if(!AkB) break;
        for(int i = 0; i < n; i++)
            for(int j = 0; j < m; j++)
                Co->data[i*Co->cols + k*m + j] = AkB->data[i*m+j];
        tfm_mat_free(AkB);
        if(k < n-1) {
            TFMMatrix* nxt = tfm_mat_mul(Ak, A);
            tfm_mat_free(Ak); Ak = nxt;
        }
    }
    tfm_mat_free(Ak);
    return Co;
}

TFMMatrix* tfm_mat_observability(const TFMMatrix* A, const TFMMatrix* C) {
    if(!A || !C || A->rows != A->cols || A->cols != C->cols) return NULL;
    int n = A->rows, p = C->rows;
    TFMMatrix* Ob = tfm_mat_create(n*p, n);
    if(!Ob) return NULL;
    for(int i = 0; i < p; i++)
        for(int j = 0; j < n; j++)
            Ob->data[i*Ob->cols+j] = C->data[i*n+j];
    TFMMatrix* CAk = tfm_mat_clone(C);
    for(int k = 1; k < n; k++) {
        TFMMatrix* nxt = tfm_mat_mul(CAk, A);
        tfm_mat_free(CAk); CAk = nxt;
        if(!CAk) break;
        for(int i = 0; i < p; i++)
            for(int j = 0; j < n; j++)
                Ob->data[(k*p+i)*Ob->cols+j] = CAk->data[i*n+j];
    }
    tfm_mat_free(CAk);
    return Ob;
}

bool tfm_sys_is_controllable(const TFMMatrix* A, const TFMMatrix* B) {
    TFMMatrix* Co = tfm_mat_controllability(A, B);
    if(!Co) return false;
    int r = tfm_mat_rank(Co);
    tfm_mat_free(Co);
    return r == A->rows;
}

bool tfm_sys_is_observable(const TFMMatrix* A, const TFMMatrix* C) {
    TFMMatrix* Ob = tfm_mat_observability(A, C);
    if(!Ob) return false;
    int r = tfm_mat_rank(Ob);
    tfm_mat_free(Ob);
    return r == A->rows;
}

double tfm_mat_max_eigenvalue_estimate(const TFMMatrix* a) {
    return tfm_mat_norm_infinity(a);
}

bool tfm_mat_is_diagonal(const TFMMatrix* a) {
    if(!a) return false;
    for(int i = 0; i < a->rows; i++)
        for(int j = 0; j < a->cols; j++)
            if(i != j && fabs(a->data[i*a->cols+j]) > 1e-12) return false;
    return true;
}
