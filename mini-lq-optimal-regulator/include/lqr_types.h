#ifndef LQR_TYPES_H
#define LQR_TYPES_H

#include <stdbool.h>
#include <stddef.h>

/* ============================================================================
 * LQR Types — Linear Quadratic Optimal Regulator
 *
 * Based on:  Kalman (1960) — Contributions to the Theory of Optimal Control
 *            Anderson & Moore (1971) — Linear Optimal Control
 *            Lewis, Vrabie & Syrmos (2012) — Optimal Control, 3rd Ed.
 *            Bryson & Ho (1975) — Applied Optimal Control
 *
 * The LQR problem: find u(t) that minimizes
 *   J = x(T)'Sx(T) + int_0^T [x(t)'Qx(t) + u(t)'Ru(t)] dt
 * subject to
 *   dx/dt = Ax + Bu,  x(0) = x0
 *
 * For infinite horizon (T=inf): u(t) = -Kx(t), K = R^{-1}B'P
 * where P solves the Algebraic Riccati Equation:
 *   A'P + PA - PBR^{-1}B'P + Q = 0
 * ============================================================================ */

/* ── Matrix Structure ── */
typedef struct {
    double* data;
    int     rows;
    int     cols;
    bool    owns_data;
} LQRMatrix;

/* ── LQR Problem Formulation ──
 * Defines the complete LQR optimization problem.
 *
 * A (n×n): system dynamics matrix
 * B (n×m): input matrix
 * Q (n×n): state weighting matrix (positive semi-definite)
 * R (m×m): control weighting matrix (positive definite)
 * S (n×n): terminal state cost matrix
 * x0 (n×1): initial state vector
 * T: time horizon (LQR_INF for infinite horizon)
 * n: state dimension, m: input dimension
 */

#define LQR_INF 1e100                /* Infinite horizon sentinel */

typedef struct {
    LQRMatrix* A;                     /* System dynamics (n x n)         */
    LQRMatrix* B;                     /* Input matrix (n x m)            */
    LQRMatrix* Q;                     /* State cost weight (n x n)       */
    LQRMatrix* R;                     /* Control cost weight (m x m)     */
    LQRMatrix* S;                     /* Terminal cost (n x n), optional */
    double*    x0;                    /* Initial state (n x 1)           */
    double     T;                     /* Time horizon (LQR_INF = inf)    */
    int        n;                     /* State dimension                 */
    int        m;                     /* Input dimension                 */
} LQRProblem;

/* ── LQR Solution ──
 * Contains the computed optimal solution.
 *
 * P (n×n): solution to the Riccati equation
 * K (m×n): optimal feedback gain matrix
 * K = R^{-1} B' P
 *
 * J_opt: optimal cost = x0' P x0 (infinite horizon)
 *      or from integrated cost (finite horizon)
 *
 * closed_loop_eigvals (n complex): eigenvalues of A - BK
 * iterations: number of Riccati iterations
 * converged: whether the solver converged
 * stabilizable: whether (A,B) is stabilizable
 * detectable: whether (A,Qhalf) is detectable
 */

typedef struct {
    LQRMatrix* P;                     /* Riccati solution (n x n)        */
    LQRMatrix* K;                     /* Optimal gain (m x n)            */
    LQRMatrix* A_cl;                  /* Closed-loop A - BK              */
    double     J_opt;                 /* Optimal cost                    */
    double*    closed_loop_eigvals;    /* [re0,im0,re1,im1,...]          */
    int        iterations;            /* Riccati iterations              */
    bool       converged;             /* Solver converged?               */
    bool       stabilizable;          /* (A,B) stabilizable?             */
    bool       detectable;            /* (A,Qhalf) detectable?            */
    double     tolerance;             /* Convergence tolerance           */
} LQRSolution;

/* ── Riccati Solver Method ──
 * KLEINMAN: Newton-Kleinman iteration. Fast quadratic convergence
 *   for problems where initial stabilizing guess is available.
 * SCHUR: Hamiltonian Schur decomposition. Direct, reliable,
 *   uses the invariant subspace of the Hamiltonian matrix.
 * EIGEN: Eigendecomposition of Hamiltonian. Simpler but less
 *   numerically stable for large problems.
 */

typedef enum {
    LQR_SOLVER_KLEINMAN = 0,
    LQR_SOLVER_SCHUR    = 1,
    LQR_SOLVER_EIGEN    = 2
} LQRSolverMethod;

/* ── Solver Configuration ── */
typedef struct {
    LQRSolverMethod method;           /* Solution method                 */
    int             max_iterations;   /* Max Kleinman iterations          */
    double          tolerance;        /* Convergence tolerance            */
    bool            check_stability;  /* Verify closed-loop stability     */
    bool            compute_margins;  /* Compute gain/phase margins       */
    double          regul_param;      /* Regularization parameter (eps)   */
} LQRSolverConfig;

/* ── Finite Horizon LQR State ──
 * For finite horizon, P(t) solves the Riccati differential equation:
 *   -dP/dt = A'P + PA - PBR^{-1}B'P + Q
 *   P(T) = S  (terminal condition, integrated backward)
 *
 * This struct holds the time trajectory of P(t) and K(t).
 */

typedef struct {
    double*    time;                  /* Time grid [T, T-dt, ..., 0]     */
    double*    P_trajectory;          /* P(t) flattened: n*n per step    */
    double*    K_trajectory;          /* K(t) flattened: m*n per step    */
    int        n_steps;               /* Number of time steps            */
    double     dt;                    /* Time step (years/seconds)       */
    double     T;                     /* Horizon                         */
    int        n;                     /* State dimension                 */
    int        m;                     /* Input dimension                 */
} FiniteHorizonLQR;

/* ── Stability Margins ──
 * LQR has guaranteed robustness properties (Kalman, 1964):
 *   - Infinite gain margin (gain reduction tolerance: 0.5 to inf)
 *   - At least 60 degrees phase margin
 *   - 50% gain reduction tolerance
 *
 * These are properties of the LQR return difference:
 *   |I + K(jwI - A)^{-1}B| >= 1  for all w
 */

typedef struct {
    double gain_margin_lower;         /* Minimum gain multiplier          */
    double gain_margin_upper;         /* Maximum gain multiplier          */
    double phase_margin_deg;          /* Phase margin in degrees          */
    double gain_reduction_tolerance;  /* Gain reduction (1 - g_min)       */
    double disk_margin;               /* Complex stability radius         */
    bool   satisfies_return_diff;     /* Return difference >= 1?          */
} LQRMargins;

/* ── Frequency Response ── */
typedef struct {
    double* frequencies;              /* Frequency points (rad/s)         */
    double* sigma_max;                /* Max singular value at each freq  */
    double* sigma_min;                /* Min singular value at each freq  */
    double* sensitivity;              /* ||S(jw)|| at each freq           */
    double* complementary;            /* ||T(jw)|| at each freq           */
    int     n_points;                 /* Number of frequency points       */
    double  bandwidth;                /* Closed-loop bandwidth (rad/s)    */
    double  h_inf_norm;              /* H-infinity norm                   */
} LQRFreqResponse;

#endif /* LQR_TYPES_H */
