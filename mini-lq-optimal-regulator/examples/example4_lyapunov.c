#include "lqr_core.h"
#include <stdio.h>
#include <string.h>
int main(void){
    printf("=== LQR: Lyapunov Stability Certificate ===\n\n");
    LQRProblem* p=lqr_problem_create(2,1);
    double A[]={0,1,0,0},B[]={0,1};memcpy(p->A->data,A,4*sizeof(double));memcpy(p->B->data,B,2*sizeof(double));
    LQRSolution* s=lqr_solve_default(p);
    printf("Open-loop: double integrator (unstable)\n");
    printf("Optimal gain K = [%.4f, %.4f]\n",s->K->data[0],s->K->data[1]);
    printf("\nLyapunov certificate:\n");
    printf("  V(x) = x'Px > 0  (P is positive definite)\n");
    bool pd=lqr_matrix_is_positive_definite(s->P);
    printf("  P positive definite: %s\n",pd?"YES":"NO");
    printf("  V_dot = -x'(Q+K'RK)x < 0\n");
    double rate=lqr_decay_rate(s->A_cl,s->P,p->Q);
    printf("  Decay rate alpha = %.4f (V_dot <= -2*alpha*V)\n",rate);
    printf("  A_cl stable: %s\n",lqr_is_stable(s->A_cl)?"YES":"NO");
    printf("  Spectral abscissa: %.4f\n",lqr_spectral_abscissa(s->A_cl));
    lqr_solution_free(s);lqr_problem_free(p);
    return 0;
}
