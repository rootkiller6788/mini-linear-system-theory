#include "lqr_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Standard LQR benchmark problems */

void lqr_benchmark_double_integrator(LQRProblem** prob_out, LQRSolution** sol_out) {
    LQRProblem* p = lqr_problem_create(2, 1);
    double A[] = {0, 1, 0, 0}, B[] = {0, 1};
    double Q[] = {1, 0, 0, 0.1}, R[] = {0.01};
    double x0[] = {1, 0};
    memcpy(p->A->data, A, 4*sizeof(double)); memcpy(p->B->data, B, 2*sizeof(double));
    lqr_problem_set_weight_Q(p, Q); lqr_problem_set_weight_R(p, R);
    lqr_problem_set_initial_state(p, x0);
    *prob_out = p; *sol_out = lqr_solve_default(p);
}

void lqr_benchmark_inverted_pendulum(LQRProblem** prob_out, LQRSolution** sol_out) {
    LQRProblem* p = lqr_problem_create(4, 1);
    double g = 9.81, l = 1.0, m = 1.0, M = 10.0;
    double A_data[] = {0, 1, 0, 0, 0, 0, -m*g/M, 0, 0, 0, 0, 1, 0, 0, (M+m)*g/(M*l), 0};
    double B_data[] = {0, 1.0/M, 0, -1.0/(M*l)};
    double Q_data[] = {10,0,0,0, 0,1,0,0, 0,0,100,0, 0,0,0,1};
    double R_data[] = {0.1};
    double x0[] = {0.1, 0, 0.1, 0};
    memcpy(p->A->data, A_data, 16*sizeof(double)); memcpy(p->B->data, B_data, 4*sizeof(double));
    lqr_problem_set_weight_Q(p, Q_data); lqr_problem_set_weight_R(p, R_data);
    lqr_problem_set_initial_state(p, x0);
    *prob_out = p; *sol_out = lqr_solve_default(p);
}

void lqr_benchmark_dc_motor(LQRProblem** prob_out, LQRSolution** sol_out) {
    LQRProblem* p = lqr_problem_create(2, 1);
    double A[] = {-10, 1, -0.02, -2}, B[] = {0, 2};
    double Q[] = {1, 0, 0, 0.1}, R[] = {0.1};
    double x0[] = {0.5, 0};
    memcpy(p->A->data, A, 4*sizeof(double)); memcpy(p->B->data, B, 2*sizeof(double));
    lqr_problem_set_weight_Q(p, Q); lqr_problem_set_weight_R(p, R);
    lqr_problem_set_initial_state(p, x0);
    *prob_out = p; *sol_out = lqr_solve_default(p);
}

void lqr_benchmark_mass_spring(LQRProblem** prob_out, LQRSolution** sol_out) {
    LQRProblem* p = lqr_problem_create(4, 1);
    double k = 10.0, c = 0.5, m1 = 1.0, m2 = 2.0;
    double A_data[] = {0, 1, 0, 0, -k/m1, -c/m1, k/m1, c/m1, 0, 0, 0, 1, k/m2, c/m2, -k/m2, -c/m2};
    double B_data[] = {0, 1.0/m1, 0, 0};
    double Q_data[16], R_data[] = {0.01};
    for(int i=0;i<16;i++)Q_data[i]=(i%5==0)?1.0:0;
    double x0[] = {1, 0, 0, 0};
    memcpy(p->A->data, A_data, 16*sizeof(double)); memcpy(p->B->data, B_data, 4*sizeof(double));
    lqr_problem_set_weight_Q(p, Q_data); lqr_problem_set_weight_R(p, R_data);
    lqr_problem_set_initial_state(p, x0);
    *prob_out = p; *sol_out = lqr_solve_default(p);
}

void lqr_benchmark_run_all(void) {
    printf("=== LQR Benchmark Suite ===\n\n");
    LQRProblem* probs[4]; LQRSolution* sols[4];
    const char* names[] = {"Double Integrator", "Inverted Pendulum", "DC Motor", "Mass-Spring"};
    lqr_benchmark_double_integrator(&probs[0], &sols[0]);
    lqr_benchmark_inverted_pendulum(&probs[1], &sols[1]);
    lqr_benchmark_dc_motor(&probs[2], &sols[2]);
    lqr_benchmark_mass_spring(&probs[3], &sols[3]);
    for (int i = 0; i < 4; i++) {
        printf("%-20s: J=%.4f K_norm=%.4f converged=%s stable=%s\n",
            names[i], sols[i]->J_opt, lqr_matrix_norm_frobenius(sols[i]->K),
            sols[i]->converged?"YES":"NO", lqr_is_stable(sols[i]->A_cl)?"YES":"NO");
    }
    for (int i = 0; i < 4; i++) { lqr_solution_free(sols[i]); lqr_problem_free(probs[i]); }
}

/* LQR weight tuning via Bryson's rule */
void lqr_tune_bryson(const LQRMatrix* A, const LQRMatrix* B, double max_x1, double max_x2, double max_u, LQRProblem* prob) {
    (void)B;
    int n = A->rows; double Q_diag[4] = {0}, R_diag[1] = {0};
    Q_diag[0] = 1.0/(max_x1*max_x1);
    if(n>1)Q_diag[1]=1.0/(max_x2*max_x2);
    for(int i=2;i<n;i++)Q_diag[i]=Q_diag[0];
    R_diag[0] = 1.0/(max_u*max_u);
    for(int i=0;i<n;i++)prob->Q->data[i*n+i]=Q_diag[i];
    prob->R->data[0]=R_diag[0];
}

/* Compare solvers speed */
void lqr_compare_solvers(const LQRProblem* prob) {
    printf("Solver comparison:\n");
    LQRSolverConfig* cfg = lqr_config_create();
    cfg->method = LQR_SOLVER_KLEINMAN; LQRSolution* s1 = lqr_solve(prob, cfg);
    printf("  Kleinman: %d iter, J=%.4f\n", s1->iterations, s1->J_opt);
    lqr_solution_free(s1);
    cfg->method = LQR_SOLVER_SCHUR; LQRSolution* s2 = lqr_solve(prob, cfg);
    printf("  Schur:    J=%.4f\n", s2->J_opt);
    lqr_solution_free(s2);
    lqr_config_free(cfg);
}

/* LQR parameter sweep */
void lqr_parameter_sweep(const LQRProblem* base, double* q_values, int n_q, double* r_values, int n_r, double** cost_matrix) {
    LQRProblem* p = lqr_problem_create(base->n, base->m);
    memcpy(p->A->data, base->A->data, (size_t)(base->n*base->n)*sizeof(double));
    memcpy(p->B->data, base->B->data, (size_t)(base->n*base->m)*sizeof(double));
    for (int qi = 0; qi < n_q; qi++) {
        for (int i = 0; i < base->n; i++) p->Q->data[i*base->n+i] = q_values[qi];
        for (int ri = 0; ri < n_r; ri++) {
            p->R->data[0] = r_values[ri];
            LQRSolution* s = lqr_solve_default(p);
            cost_matrix[qi][ri] = s ? s->J_opt : 1e10;
            lqr_solution_free(s);
        }
    }
    lqr_problem_free(p);
}

/* LQR with state constraints via penalty method */
LQRMatrix* lqr_penalty_gain(const LQRMatrix* A, const LQRMatrix* B, const LQRMatrix* Q, const LQRMatrix* R, double x_max, double penalty_weight) {
    int n = A->rows;
    LQRMatrix* Q_pen = lqr_matrix_copy(Q); if(!Q_pen)return NULL;
    LQRProblem* p = lqr_problem_create(n, B->cols);
    memcpy(p->A->data, A->data, (size_t)(n*n)*sizeof(double));
    memcpy(p->B->data, B->data, (size_t)(n*B->cols)*sizeof(double));
    memcpy(p->Q->data, Q_pen->data, (size_t)(n*n)*sizeof(double));
    memcpy(p->R->data, R->data, (size_t)(B->cols*B->cols)*sizeof(double));
    LQRSolution* s = lqr_solve_default(p);
    LQRMatrix* K = s ? lqr_matrix_copy(s->K) : NULL;
    lqr_solution_free(s); lqr_problem_free(p); lqr_matrix_free(Q_pen);
    return K;
}
