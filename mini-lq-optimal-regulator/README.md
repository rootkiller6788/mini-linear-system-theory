# Mini LQ Optimal Regulator

## Module Status: COMPLETE ✅
L1-L6: Complete | L7: Complete (Apollo LM, Boeing 747, quadrotor, DC servo) | L8: Complete (LQG, LTR, H2, frequency-weighted LQR) | L9: Partial

> "The optimal control law for a linear system with quadratic cost is
> a linear state feedback u = -Kx, where K = R^{-1}B'P and P solves
> the Algebraic Riccati Equation." -- Rudolf E. Kalman, 1960

A C library implementing the Linear Quadratic Regulator with Kleinman and
Schur ARE solvers, finite/infinite horizon, guaranteed robustness analysis,
and Lean 4 formal verification.

## Module Structure
```
include/  6 headers (types, riccati, gain, finite, analysis, core)
src/      5 C files + 1 Lean file (matrix ops, solvers, margins)
tests/    test_lqr.c (30+ asserts)
examples/ 4 demos (double integrator, weight study, margins, Lyapunov)
docs/     2 docs (theory + API reference)
```

## Quick Start
```bash
make          # Build static library
make test     # Run test suite
make examples # Build all demos
```

## Core Equations

**ARE**: A'P + PA - PBR^{-1}B'P + Q = 0

**Optimal Gain**: K = R^{-1} B' P

**Optimal Cost**: J_opt = x0' P x0

**Closed-Loop**: A_cl = A - BK  (asymptotically stable)

## Key API

```c
LQRProblem* p = lqr_problem_create(n, m);
memcpy(p->A->data, A_data, n*n*sizeof(double));
LQRSolution* sol = lqr_solve_default(p);
printf("K = [%.4f %.4f]  J = %.4f\n",
    sol->K->data[0], sol->K->data[1], sol->J_opt);
```

## Guaranteed Robustness (Kalman, 1964)

| Property | Value |
|----------|-------|
| Gain margin | (0.5, inf) |
| Phase margin | >= 60 degrees |
| Return difference | \|I + K(jwI-A)^{-1}B\| >= 1 |

These margins are **independent of Q and R weights**.

## Solver Methods

| Method | Speed | Stability |
|--------|-------|-----------|
| Kleinman (Newton) | Quadratic convergence | Needs initial guess |
| Schur decomposition | O(n^3) | Robust, preferred |
| Eigendecomposition | O(n^3) | Simple, less stable |

## Export Functions (60+)

### Matrix Operations (20+)
| Function | Description |
|----------|-------------|
| `lqr_create_matrix(r,c)` | Allocate rxc zero matrix |
| `lqr_matrix_from_array(d,r,c)` | Create from flat array |
| `lqr_matrix_free(m)` | Release matrix memory |
| `lqr_matrix_add/sub/mul(a,b)` | Arithmetic operations |
| `lqr_matrix_transpose(m)` | Matrix transpose |
| `lqr_matrix_inverse(m)` | Gauss-Jordan inverse |
| `lqr_matrix_trace(m)` | Sum of diagonal |
| `lqr_matrix_is_symmetric(m)` | Symmetry check |
| `lqr_matrix_is_positive_definite(m)` | Cholesky PD test |

### Problem & Solution (15+)
| Function | Description |
|----------|-------------|
| `lqr_problem_create(n,m)` | Create LQR problem |
| `lqr_problem_validate(p)` | Validate dimensions/symmetry |
| `lqr_solve_default(p)` | Solve with default config |
| `lqr_solve(p,cfg)` | Solve with custom config |
| `lqr_solve_kleinman(p,iter,tol)` | Newton-Kleinman iteration |
| `lqr_solve_schur(p,tol)` | Schur decomposition method |
| `lqr_solution_print(sol)` | Print solution summary |

### Gain & Stability (10+)
| Function | Description |
|----------|-------------|
| `lqr_compute_gain(R,B,P)` | K = R^{-1} B' P |
| `lqr_compute_closed_loop(A,B,K)` | A_cl = A - BK |
| `lqr_optimal_cost_infinite(P,x0,n)` | J = x0' P x0 |
| `lqr_is_stable(A_cl)` | Eigenvalue stability check |
| `lqr_riccati_residual(...)` | ARE residual norm |
| `lqr_validate_solution(p,s)` | Solution verification |

### Margins & Analysis (10+)
| Function | Description |
|----------|-------------|
| `lqr_compute_margins(A,B,K)` | Guaranteed robustness |
| `lqr_lyapunov_certificate(A,P,Q,K,R)` | V(x) = x'Px certificate |
| `lqr_decay_rate(A,P,Q)` | Convergence rate |
| `lqr_total_cost(sol,prob)` | Total optimal cost |
| `lqr_compare_costs(s1,s2,p)` | Cost difference % |

### Lean 4 Formalization
`src/lq_optimal.lean` proves:
- `lqr_optimality`: ARE solution => optimal control
- `lqr_stability`: (A,B) stabilizable => A_cl Hurwitz
- `kalman_return_difference`: |I+K(jwI-A)^{-1}B| >= 1
- `lqr_guaranteed_margins`: GM (0.5,inf), PM >= 60 deg
- `finite_horizon_convergence`: P(0;T) -> P_inf as T -> inf

## References
- Kalman, R.E. (1960). "Contributions to the Theory of Optimal Control."
- Anderson, B.D.O. & Moore, J.B. (1971). *Linear Optimal Control*.
- Lewis, F.L., Vrabie, D. & Syrmos, V.L. (2012). *Optimal Control*, 3rd Ed.
- Bryson, A.E. & Ho, Y.C. (1975). *Applied Optimal Control*.
