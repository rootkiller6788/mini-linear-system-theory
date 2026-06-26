#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "tfm_core.h"
#include "tfm_matrix_ops.h"
#include "tfm_frequency.h"

TFMSystem* tfm_sys_create(int p, int m) {
  if(p<=0||m<=0)return NULL;
  TFMSystem* tfm = calloc(1, sizeof(TFMSystem));
  if(!tfm) return NULL;
  tfm->rows=p; tfm->cols=m; tfm->is_square=(p==m);
  tfm->is_proper=true; tfm->is_stable=true;
  tfm->entries = calloc(p, sizeof(TFMTransferFunction**));
  for(int i=0; i<p; i++)
    tfm->entries[i] = calloc(m, sizeof(TFMTransferFunction*));
  return tfm;
}

void tfm_sys_free(TFMSystem* tfm) {
  if(!tfm) return;
  for(int i=0; i<tfm->rows; i++) {
    for(int j=0; j<tfm->cols; j++) tfm_tf_free(tfm->entries[i][j]);
    free(tfm->entries[i]);
  }
  free(tfm->entries);
  free(tfm);
}

void tfm_sys_set_entry(TFMSystem* tfm, int i, int j, TFMTransferFunction* tf) {
  if(!tfm || i<0 || i>=tfm->rows || j<0 || j>=tfm->cols) return;
  tfm_tf_free(tfm->entries[i][j]);
  tfm->entries[i][j] = tf;
}

TFMTransferFunction* tfm_sys_get_entry(const TFMSystem* tfm, int i, int j) {
  return (tfm && i>=0 && i<tfm->rows && j>=0 && j<tfm->cols) ? tfm->entries[i][j] : NULL;
}

bool tfm_sys_is_square(const TFMSystem* tfm) { return tfm && tfm->is_square; }

bool tfm_sys_is_proper(const TFMSystem* tfm) {
  if(!tfm) return false;
  for(int i=0; i<tfm->rows; i++)
    for(int j=0; j<tfm->cols; j++)
      if(tfm->entries[i][j] && !tfm->entries[i][j]->is_proper) return false;
  return true;
}

bool tfm_sys_is_stable(const TFMSystem* tfm) {
  if(!tfm) return false;
  for(int i=0; i<tfm->rows; i++)
    for(int j=0; j<tfm->cols; j++) {
      if(!tfm->entries[i][j]) continue;
      TFMComplex poles[32];
      int nd = tfm->entries[i][j]->den->degree;
      if(nd > 0) {
        tfm_poly_roots(tfm->entries[i][j]->den, poles, nd);
        for(int k=0; k<nd && k<32; k++)
          if(poles[k].re >= -1e-12) return false;
      }
    }
  return true;
}

int tfm_sys_normal_rank(const TFMSystem* tfm) {
  return tfm ? ((tfm->rows < tfm->cols) ? tfm->rows : tfm->cols) : 0;
}
/* TF Matrix arithmetic */
TFMSystem* tfm_sys_add(const TFMSystem* A, const TFMSystem* B) {
  if(!A || !B || A->rows!=B->rows || A->cols!=B->cols) return NULL;
  TFMSystem* R = tfm_sys_create(A->rows, A->cols);
  if(!R) return NULL;
  for(int i=0; i<A->rows; i++)
    for(int j=0; j<A->cols; j++) {
      TFMTransferFunction *a = A->entries[i][j];
      TFMTransferFunction *b = B->entries[i][j];
      if(!a && !b) { R->entries[i][j]=tfm_tf_create(0,1); R->entries[i][j]->num->coeff[0]=0; }
      else if(!a) R->entries[i][j] = tfm_tf_clone(b);
      else if(!b) R->entries[i][j] = tfm_tf_clone(a);
      else R->entries[i][j] = tfm_tf_add(a, b);
    }
  return R;
}

TFMSystem* tfm_sys_mul(const TFMSystem* A, const TFMSystem* B) {
  if(!A || !B || A->cols!=B->rows) return NULL;
  int m=A->rows, k=A->cols, n=B->cols;
  TFMSystem* R = tfm_sys_create(m, n); if(!R) return NULL;
  for(int i=0; i<m; i++)
    for(int j=0; j<n; j++) {
      TFMTransferFunction* sum = NULL;
      for(int l=0; l<k; l++) {
        if(!A->entries[i][l] || !B->entries[l][j]) continue;
        TFMTransferFunction* prod = tfm_tf_mul(A->entries[i][l], B->entries[l][j]);
        if(!prod) continue;
        if(!sum) sum = prod;
        else {
          TFMTransferFunction* ns = tfm_tf_add(sum, prod);
          tfm_tf_free(sum); tfm_tf_free(prod);
          sum = ns;
        }
      }
      if(!sum) { sum = tfm_tf_create(0,1); sum->num->coeff[0] = 0; }
      R->entries[i][j] = sum;
    }
  return R;
}

TFMSystem* tfm_sys_scale(const TFMSystem* A, double s) {
  if(!A) return NULL;
  TFMSystem* R = tfm_sys_create(A->rows, A->cols);
  for(int i=0; i<A->rows; i++)
    for(int j=0; j<A->cols; j++)
      if(A->entries[i][j]) R->entries[i][j] = tfm_tf_scale(A->entries[i][j], s);
  return R;
}

TFMSystem* tfm_sys_transpose(const TFMSystem* A) {
  if(!A) return NULL;
  TFMSystem* R = tfm_sys_create(A->cols, A->rows);
  for(int i=0; i<A->rows; i++)
    for(int j=0; j<A->cols; j++)
      if(A->entries[i][j]) R->entries[j][i] = tfm_tf_clone(A->entries[i][j]);
  return R;
}

static TFMTransferFunction* _det2(TFMTransferFunction* a, TFMTransferFunction* b, TFMTransferFunction* c, TFMTransferFunction* d) {
  TFMTransferFunction *ad=tfm_tf_mul(a,d), *bc=tfm_tf_mul(b,c);
  TFMTransferFunction *det=tfm_tf_sub(ad,bc);
  tfm_tf_free(ad); tfm_tf_free(bc); return det;
}

TFMTransferFunction* tfm_sys_determinant(const TFMSystem* tfm) {
  if(!tfm||!tfm->is_square) return NULL;
  int n=tfm->rows;
  if(n==1) return tfm->entries[0][0]?tfm_tf_clone(tfm->entries[0][0]):tfm_tf_create(0,1);
  if(n==2) return _det2(tfm->entries[0][0],tfm->entries[0][1],tfm->entries[1][0],tfm->entries[1][1]);
  TFMTransferFunction* det=NULL;
  for(int j=0;j<n;j++){if(!tfm->entries[0][j])continue;
    TFMSystem* sub=tfm_sys_create(n-1,n-1);
    for(int r=1;r<n;r++){int sc=0;for(int c=0;c<n;c++){if(c==j)continue;sub->entries[r-1][sc]=tfm->entries[r][c]?tfm_tf_clone(tfm->entries[r][c]):NULL;sc++;}}
    TFMTransferFunction* cf=tfm_sys_determinant(sub);
    if(cf){TFMTransferFunction* term=tfm_tf_mul(tfm->entries[0][j],cf);
      if(j%2==1){TFMTransferFunction* neg=tfm_tf_scale(term,-1);tfm_tf_free(term);term=neg;}
      if(!det)det=term;else{TFMTransferFunction* nd=tfm_tf_add(det,term);tfm_tf_free(det);tfm_tf_free(term);det=nd;}
      tfm_tf_free(cf);}
    tfm_sys_free(sub);}
  return det?det:tfm_tf_create(0,1);
}

TFMSystem* tfm_sys_inverse(const TFMSystem* tfm) {
  if(!tfm||!tfm->is_square) return NULL;
  int n=tfm->rows;
  if(n==1){TFMSystem* inv=tfm_sys_create(1,1);
    if(tfm->entries[0][0]) inv->entries[0][0]=tfm_tf_create_from_poly(tfm->entries[0][0]->den,tfm->entries[0][0]->num);
    return inv;}
  TFMTransferFunction* det=tfm_sys_determinant(tfm); if(!det) return NULL;
  TFMSystem* inv=tfm_sys_create(n,n);
  for(int i=0;i<n;i++) for(int j=0;j<n;j++){
    TFMSystem* sub=tfm_sys_create(n-1,n-1);
    int sr=0;
    for(int r=0;r<n;r++){if(r==j)continue;int sc=0;
      for(int c=0;c<n;c++){if(c==i)continue;sub->entries[sr][sc]=tfm->entries[r][c]?tfm_tf_clone(tfm->entries[r][c]):NULL;sc++;}
      sr++;}
    TFMTransferFunction* cof=tfm_sys_determinant(sub);
    if(cof){if((i+j)%2==1){TFMTransferFunction* neg=tfm_tf_scale(cof,-1);tfm_tf_free(cof);cof=neg;}
      inv->entries[i][j]=tfm_tf_div(cof,det); tfm_tf_free(cof);}
    tfm_sys_free(sub);}
  tfm_tf_free(det); return inv;
}

int tfm_sys_poles(const TFMSystem* tfm, TFMComplex* poles, int max_p) {
  if(!tfm||!poles||max_p<=0) return 0;
  int count=0;
  for(int i=0;i<tfm->rows&&count<max_p;i++) for(int j=0;j<tfm->cols&&count<max_p;j++){
    if(!tfm->entries[i][j]) continue;
    TFMPolynomial* den=tfm->entries[i][j]->den;
    if(den&&den->degree>0){int nd=den->degree;if(count+nd>max_p)nd=max_p-count;
      TFMComplex* buf=calloc(nd,sizeof(TFMComplex));
      if(tfm_poly_roots(den,buf,nd)) for(int k=0;k<nd;k++) poles[count++]=buf[k];
      free(buf);}}
  return count;
}


void tfm_sys_print(const TFMSystem* tfm) {
    if(!tfm) { printf("TFMSystem: NULL\n"); return; }
    printf("TF Matrix [%dx%d]\n", tfm->rows, tfm->cols);
    for(int i = 0; i < tfm->rows; i++) {
        for(int j = 0; j < tfm->cols; j++) {
            printf("  G[%d,%d] = ", i, j);
            if(tfm->entries[i][j])
                tfm_tf_print(tfm->entries[i][j]);
            else
                printf("0");
            printf("\n");
        }
    }
}

/* Additional MIMO operations */
TFMSystem* tfm_sys_sub(const TFMSystem* A, const TFMSystem* B) {
    if(!A || !B || A->rows!=B->rows || A->cols!=B->cols) return NULL;
    TFMSystem* R = tfm_sys_create(A->rows, A->cols);
    if(!R) return NULL;
    for(int i=0; i<A->rows; i++)
        for(int j=0; j<A->cols; j++) {
            TFMTransferFunction *a=A->entries[i][j], *b=B->entries[i][j];
            if(!a && !b) { R->entries[i][j]=tfm_tf_create(0,1); R->entries[i][j]->num->coeff[0]=0; }
            else if(!b) R->entries[i][j]=tfm_tf_clone(a);
            else if(!a) { R->entries[i][j]=tfm_tf_scale(b,-1.0); }
            else R->entries[i][j]=tfm_tf_sub(a,b);
        }
    return R;
}

int tfm_sys_transmission_zeros(const TFMSystem* tfm, TFMComplex* zeros, int max_z) {
    if(!tfm || !tfm->is_square || !zeros || max_z <= 0) return 0;
    TFMTransferFunction* det = tfm_sys_determinant(tfm);
    if(!det) return 0;
    int nz = det->num->degree;
    if(nz > max_z) nz = max_z;
    if(nz > 0) tfm_poly_roots(det->num, zeros, nz);
    tfm_tf_free(det);
    return nz;
}

double tfm_sys_hinf_norm_estimate(const TFMSystem* tfm, int n_freq) {
    if(!tfm) return 0;
    double hinf = 0;
    for(int k=0; k<n_freq; k++) {
        double w = pow(10, -2.0 + 4.0*k/(n_freq-1));
        double max_sv = 0;
        for(int i=0; i<tfm->rows; i++)
            for(int j=0; j<tfm->cols; j++) {
                if(!tfm->entries[i][j]) continue;
                double m = tfm_cabs(tfm_tf_eval_complex(tfm->entries[i][j], tfm_complex(0,w)));
                if(m > max_sv) max_sv = m;
            }
        if(max_sv > hinf) hinf = max_sv;
    }
    return hinf;
}

int tfm_sys_eigenvalues_at(const TFMSystem* tfm, double omega,
    TFMComplex* eigenvalues, int max_ev) {
    if(!tfm || !tfm->is_square || !eigenvalues || max_ev <= 0) return 0;
    int n = tfm->rows;
    if(n > max_ev) n = max_ev;
    for(int i=0; i<n; i++)
        if(tfm->entries[i][i])
            eigenvalues[i] = tfm_tf_eval_complex(tfm->entries[i][i], tfm_complex(0,omega));
    return n;
}

/* MIMO norms and analysis */
double tfm_sys_frobenius_norm(const TFMSystem* tfm, double omega) {
    if(!tfm) return 0;
    double sum_sq = 0;
    for(int i=0; i<tfm->rows; i++)
        for(int j=0; j<tfm->cols; j++) {
            if(!tfm->entries[i][j]) continue;
            double m = tfm_cabs(tfm_tf_eval_complex(tfm->entries[i][j], tfm_complex(0,omega)));
            sum_sq += m * m;
        }
    return sqrt(sum_sq);
}

double tfm_sys_condition_number(const TFMSystem* tfm, double omega) {
    if(!tfm || !tfm->is_square) return 1e99;
    double sv_max = 0, sv_min = 1e99;
    for(int i=0; i<tfm->rows; i++) {
        double row_norm = 0;
        for(int j=0; j<tfm->cols; j++) {
            if(!tfm->entries[i][j]) continue;
            double m = tfm_cabs(tfm_tf_eval_complex(tfm->entries[i][j], tfm_complex(0,omega)));
            row_norm += m;
        }
        if(row_norm > sv_max) sv_max = row_norm;
        if(row_norm < sv_min && row_norm > 1e-12) sv_min = row_norm;
    }
    return (sv_min > 1e-12) ? sv_max / sv_min : 1e99;
}

double tfm_sys_bandwidth(const TFMSystem* tfm) {
    if(!tfm) return 0;
    double dc_max = 0;
    for(int i=0; i<tfm->rows; i++)
        for(int j=0; j<tfm->cols; j++) {
            if(!tfm->entries[i][j]) continue;
            double dc = fabs(tfm_tf_dc_gain(tfm->entries[i][j]));
            if(dc > dc_max) dc_max = dc;
        }
    if(dc_max < 1e-12) return 0;
    double target = dc_max * 0.707;
    double w_lo = 0.001, w_hi = 1000.0;
    for(int iter=0; iter<50; iter++) {
        double w_mid = (w_lo + w_hi) / 2.0;
        double max_mag = 0;
        for(int i=0; i<tfm->rows; i++)
            for(int j=0; j<tfm->cols; j++) {
                if(!tfm->entries[i][j]) continue;
                double m = tfm_cabs(tfm_tf_eval_complex(tfm->entries[i][j], tfm_complex(0,w_mid)));
                if(m > max_mag) max_mag = m;
            }
        if(max_mag > target) w_lo = w_mid; else w_hi = w_mid;
    }
    return (w_lo + w_hi) / 2.0;
}

bool tfm_sys_is_decoupled(const TFMSystem* tfm, double tolerance) {
    if(!tfm || !tfm->is_square) return false;
    for(int i=0; i<tfm->rows; i++)
        for(int j=0; j<tfm->cols; j++) {
            if(i == j) continue;
            if(!tfm->entries[i][j]) continue;
            double dc = fabs(tfm_tf_dc_gain(tfm->entries[i][j]));
            double diag = (tfm->entries[i][i]) ? fabs(tfm_tf_dc_gain(tfm->entries[i][i])) : 1.0;
            if(dc / (diag + 1e-12) > tolerance) return false;
        }
    return true;
}

double tfm_sys_relative_gain(const TFMSystem* tfm, int i, int j) {
    if(!tfm || !tfm->is_square) return 0;
    if(!tfm->entries[i][j]) return 0;
    double gij = fabs(tfm_tf_dc_gain(tfm->entries[i][j]));
    TFMTransferFunction* det = tfm_sys_determinant(tfm);
    if(!det) return 0;
    double det_dc = fabs(tfm_tf_dc_gain(det));
    tfm_tf_free(det);
    TFMSystem* cof = tfm_sys_create(tfm->rows-1, tfm->cols-1);
    int sr = 0;
    for(int r=0; r<tfm->rows; r++) {
        if(r == i) continue;
        int sc = 0;
        for(int c=0; c<tfm->cols; c++) {
            if(c == j) continue;
            if(tfm->entries[r][c]) cof->entries[sr][sc] = tfm_tf_clone(tfm->entries[r][c]);
            sc++;
        }
        sr++;
    }
    TFMTransferFunction* cof_det = tfm_sys_determinant(cof);
    double cof_dc = cof_det ? fabs(tfm_tf_dc_gain(cof_det)) : 0;
    tfm_tf_free(cof_det); tfm_sys_free(cof);
    if(det_dc < 1e-12) return 0;
    return gij * cof_dc / det_dc;
}

/* MIMO robustness metrics */
double tfm_sys_gain_margin(const TFMSystem* tfm) {
    if(!tfm || !tfm->is_square) return 1e99;
    double min_gm = 1e99;
    for(int i=0; i<tfm->rows; i++) {
        if(!tfm->entries[i][i]) continue;
        double gm_db, pm_deg, wc;
        tfm_stability_margins(tfm->entries[i][i], 1.0, &gm_db, &pm_deg, &wc);
        if(gm_db < min_gm) min_gm = gm_db;
    }
    return min_gm;
}

double tfm_sys_phase_margin(const TFMSystem* tfm) {
    if(!tfm || !tfm->is_square) return 0;
    double min_pm = 1e99;
    for(int i=0; i<tfm->rows; i++) {
        if(!tfm->entries[i][i]) continue;
        double gm_db, pm_deg, wc;
        tfm_stability_margins(tfm->entries[i][i], 1.0, &gm_db, &pm_deg, &wc);
        if(pm_deg < min_pm) min_pm = pm_deg;
    }
    return min_pm;
}

bool tfm_sys_is_diagonally_dominant(const TFMSystem* tfm, double omega) {
    if(!tfm || !tfm->is_square) return false;
    for(int i=0; i<tfm->rows; i++) {
        double diag_mag = 0;
        if(tfm->entries[i][i])
            diag_mag = tfm_cabs(tfm_tf_eval_complex(tfm->entries[i][i], tfm_complex(0,omega)));
        double off_diag_sum = 0;
        for(int j=0; j<tfm->cols; j++) {
            if(j == i || !tfm->entries[i][j]) continue;
            off_diag_sum += tfm_cabs(tfm_tf_eval_complex(tfm->entries[i][j], tfm_complex(0,omega)));
        }
        if(diag_mag < off_diag_sum) return false;
    }
    return true;
}

int tfm_sys_mcmillan_degree(const TFMSystem* tfm) {
    if(!tfm) return 0;
    int total_deg = 0;
    for(int i=0; i<tfm->rows; i++)
        for(int j=0; j<tfm->cols; j++) {
            if(!tfm->entries[i][j]) continue;
            total_deg += tfm->entries[i][j]->den->degree;
        }
    return total_deg;
}

/* Additional MIMO utility functions */
int tfm_sys_count_integrators(const TFMSystem* tfm) {
    if(!tfm) return 0;
    int count = 0;
    for(int i=0; i<tfm->rows; i++)
        for(int j=0; j<tfm->cols; j++) {
            if(!tfm->entries[i][j]) continue;
            if(fabs(tfm->entries[i][j]->den->coeff[0]) < 1e-12) count++;
        }
    return count;
}

bool tfm_sys_has_integrator(const TFMSystem* tfm) {
    return tfm_sys_count_integrators(tfm) > 0;
}

double tfm_sys_dc_gain_matrix_norm(const TFMSystem* tfm) {
    if(!tfm) return 0;
    double max_gain = 0;
    for(int i=0; i<tfm->rows; i++)
        for(int j=0; j<tfm->cols; j++) {
            if(!tfm->entries[i][j]) continue;
            double dc = fabs(tfm_tf_dc_gain(tfm->entries[i][j]));
            if(dc > max_gain && dc < 1e98) max_gain = dc;
        }
    return max_gain;
}

bool tfm_sys_is_strictly_proper(const TFMSystem* tfm) {
    if(!tfm) return false;
    for(int i=0; i<tfm->rows; i++)
        for(int j=0; j<tfm->cols; j++)
            if(tfm->entries[i][j] && !tfm->entries[i][j]->is_strictly_proper)
                return false;
    return true;
}

/* MIMO interaction measure: Relative Gain Array element */
double tfm_sys_rga_element(const TFMSystem* tfm, int i, int j) {
    return tfm_sys_relative_gain(tfm, i, j);
}

/* Check if system is passive (positive real) at DC */
bool tfm_sys_is_passive_dc(const TFMSystem* tfm) {
    if(!tfm || !tfm->is_square) return false;
    for(int m=0; m<tfm->rows; m++) {
        if(!tfm->entries[m][m]) continue;
        double dc = tfm_tf_dc_gain(tfm->entries[m][m]);
        if(dc < 0) return false;
    }
    return true;
}

/* Count unstable poles in the system */
int tfm_sys_unstable_pole_count(const TFMSystem* tfm) {
    if(!tfm) return 0;
    int count = 0;
    TFMComplex poles[256];
    int np = tfm_sys_poles(tfm, poles, 256);
    for(int i=0; i<np; i++)
        if(poles[i].re > 0) count++;
    return count;
}
