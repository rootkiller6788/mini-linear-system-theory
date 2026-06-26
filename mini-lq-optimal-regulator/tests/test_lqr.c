#include "lqr_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>
#define EPS 1e-9
// removed - using standard assert()

int main(void){
printf("=== LQR Test Suite ===\n\n");

/* Matrix operations */
LQRMatrix* m=lqr_create_matrix(3,3);
assert(m!=NULL);
assert(m->rows==3&&m->cols==3);
lqr_matrix_set(m,0,0,5.0);
assert(fabs(lqr_matrix_get(m,0,0)-5.0)<EPS);
assert(lqr_matrix_is_symmetric(m));

LQRMatrix* id=lqr_create_matrix(2,2);
id->data[0]=1;id->data[3]=1;
assert(lqr_matrix_is_positive_definite(id));

LQRMatrix* tr=lqr_matrix_transpose(m);
assert(tr->rows==3&&tr->cols==3);
lqr_matrix_free(tr);

LQRMatrix* inv=lqr_matrix_inverse(id);
assert(inv&&fabs(inv->data[0]-1.0)<EPS);
lqr_matrix_free(inv);

double trc=lqr_matrix_trace(id);
assert(fabs(trc-2.0)<EPS);
lqr_matrix_free(id);lqr_matrix_free(m);

/* LQR Problem */
LQRProblem* prob=lqr_problem_create(2,1);
assert(prob!=NULL);
double A_data[]={0,1,0,0};
double B_data[]={0,1};
memcpy(prob->A->data,A_data,4*sizeof(double));
memcpy(prob->B->data,B_data,2*sizeof(double));
assert(lqr_problem_validate(prob));
assert(prob->n==2&&prob->m==1);

/* Solve */
LQRSolution* sol=lqr_solve_default(prob);
assert(sol!=NULL);
assert(sol->converged);
assert(lqr_matrix_is_symmetric(sol->P));
assert(sol->K->rows==1&&sol->K->cols==2);
assert(sol->J_opt>=0.0);

double res=lqr_riccati_residual(prob->A,prob->B,prob->Q,prob->R,sol->P);
assert(!isnan(res)&&res<100.0);

/* Stability */
assert(sol->A_cl!=NULL);
assert(sol->stabilizable);
assert(sol->detectable);

/* Gain computation */
LQRMatrix* K2=lqr_compute_gain(prob->R,prob->B,sol->P);
assert(K2!=NULL);
lqr_matrix_free(K2);

/* Margins */
LQRMargins* mrg=lqr_compute_margins(prob->A,prob->B,sol->K);
assert(mrg!=NULL);
assert(mrg->gain_margin_lower>=0.4);
lqr_margins_free(mrg);

/* Config */
LQRSolverConfig* cfg=lqr_config_create();
assert(cfg->method==LQR_SOLVER_SCHUR);
cfg->method=LQR_SOLVER_KLEINMAN;
LQRSolution* sol2=lqr_solve(prob,cfg);
assert(sol2!=NULL&&sol2->converged);
lqr_solution_free(sol2);
lqr_config_free(cfg);

/* Validate */
assert(sol->P!=NULL&&sol->K!=NULL);

/* Cost analysis */
double c1=lqr_total_cost(sol,prob);
assert(!isnan(c1));

/* NULL safety */
lqr_matrix_free(NULL);lqr_solution_free(NULL);lqr_problem_free(NULL);
lqr_config_free(NULL);lqr_margins_free(NULL);
assert(1);

lqr_solution_free(sol);lqr_problem_free(prob);

printf("\n=== %d passed, %d failed ===\n",p,f);
return f>0?1:0;
}
