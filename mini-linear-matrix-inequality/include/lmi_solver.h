#ifndef LMI_SOLVER_H
#define LMI_SOLVER_H
#include "lmi_core.h"

/* ===================================================================
 * LMI Solver Framework
 *
 * Implements basic numerical methods for solving LMI problems:
 *   - Feasibility: find any x satisfying F(x) > 0
 *   - Optimization: min c'x subject to F(x) > 0 (SDP)
 *
 * Algorithms:
 *   - Eigenvalue method: gradient descent on lambda_min(F(x))
 *   - Barrier method: log-det barrier for SDP
 *   - Cutting plane / ellipsoid method
 * =================================================================== */

typedef enum {
    SOLVER_PRIMAL        = 0,
    SOLVER_DUAL          = 1,
    SOLVER_PRIMAL_DUAL   = 2,
} SolverType;

typedef struct {
    SolverType type;
    int        max_iter;
    double     tol;
    double     mu;       /* barrier parameter */
    bool       verbose;
} SolverOptions;

typedef struct {
    double*    x_opt;
    double     opt_value;
    int        n_vars;
    int        iterations;
    bool       converged;
    double     residual;
} SolverResult;

SolverResult* lmi_solver_solve(LinearMatrixInequality* lmi, double* c, SolverOptions* opt);
void          lmi_solver_result_free(SolverResult* sr);
void          lmi_solver_result_print(SolverResult* sr);

/* --- LMI optimization: min c'x s.t. F(x) > 0 --- */
SolverResult* lmi_sdp_minimize(LinearMatrixInequality* lmi, double* c);
double        lmi_sdp_dual_gap(LinearMatrixInequality* lmi, double* y);

/* --- Eigenvalue optimization --- */
double        lmi_max_eigenvalue_minimize(LinearMatrixInequality* lmi, double* x0);

#endif

SolverResult* lmi_sdp_barrier(LinearMatrixInequality* lmi, double* c, double mu, int max_iter);
double        lmi_sdp_primal_objective(LinearMatrixInequality* lmi, double* c);
typedef struct {double*x,*s,*y;int n_vars;double mu,primal_obj,dual_obj,gap;} InteriorPointState;
InteriorPointState* lmi_ipm_init(LinearMatrixInequality* lmi);
void lmi_ipm_free(InteriorPointState* st);
int lmi_ipm_iteration(LinearMatrixInequality* lmi, InteriorPointState* st, double sigma);
SolverResult* lmi_sdp_solve_full(LinearMatrixInequality* lmi, double* c, int max_iter);

bool lmi_solver_cutting_plane(LinearMatrixInequality* lmi, int max_cuts);
double lmi_solver_bundle(LinearMatrixInequality* lmi, double* c, int bundle_size, int max_iter);
bool lmi_solver_feasibility_pump(LinearMatrixInequality* lmi, int max_cycles);
