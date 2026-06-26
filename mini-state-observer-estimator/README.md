# State Observer and Estimator — mini-state-observer-estimator

## Module Status: COMPLETE ✅
L1-L6: Complete | L7: Complete (sensorless motor, IMU, nuclear xenon, Mars rover, Toyota SOC) | L8: Complete (EKF, UKF, sliding mode, particle filter) | L9: Partial

State observers estimate the internal state of a linear system from input-output
measurements. This module implements Luenberger observers, Kalman filters,
reduced-order observers, and the separation principle.

## Build & Test

```sh
make          # build static library libstate_observer.a
make test     # compile and run test suite (25+ assert checks)
make examples # compile all 3 example programs
make demo     # compile and run all examples
make clean    # remove build artifacts
```

## File Structure

```
mini-state-observer-estimator/
  Makefile                        # C11 build system
  include/ (6 headers)
    gst_core.h                    # Linear algebra: Matrix, Vector, StateSpace
    luenberger_observer.h         # Luenberger full-order observer
    kalman_filter.h               # Discrete-time Kalman filter
    reduced_observer.h            # Reduced-order observer (n-p order)
    observer_analysis.h           # Performance metrics, comparison
    separation_principle.h        # Observer-based controller
  src/ (6 .c + 1 .lean)
    gst_core.c                    # Matrix ops, eigenvalues, rank, observability
    luenberger_observer.c         # Observer design and simulation
    kalman_filter.c               # Kalman predict-update recursion
    reduced_observer.c            # Reduced-order observer update
    observer_analysis.c           # RMSE, MAE, convergence time
    separation_principle.c        # Closed-loop analysis
    state_observer.lean           # Lean 4 formal verification
  tests/  examples/  docs/
```

## Observer Types

| Type | Order | Noise Model | Key Equation |
|------|-------|-------------|-------------|
| Luenberger | n | Deterministic | dx_hat/dt = A*x_hat + B*u + L*(y-C*x_hat) |
| Kalman | n | Stochastic (Q,R) | K = P*C'*(C*P*C'+R)^-1 |
| Reduced | n-p | Deterministic | z_dot = F*z + G*u + H*y |

## API Reference

### Linear Algebra (gst_core.h)
`mat_create/free`, `mat_mul`, `mat_inverse`, `mat_det`, `mat_transpose`,
`vec_norm`, `ss_create/free`, `ss_observability`, `ss_is_observable`,
`mat_eigen_2x2`, `mat_is_stable`

### Luenberger Observer (luenberger_observer.h)
`luenberger_create/free`, `luenberger_design_pole_placement`,
`luenberger_design_scalar`, `luenberger_update_continuous`,
`luenberger_estimation_error`, `luenberger_is_convergent`

### Kalman Filter (kalman_filter.h)
`kf_create/free`, `kf_predict`, `kf_update`, `kf_step`,
`kf_simulate`, `kf_innovation`, `kf_has_converged`

### Reduced Observer (reduced_observer.h)
`rob_create/free`, `rob_design`, `rob_update`,
`rob_get_full_estimate`, `rob_is_convergent`

### Analysis (observer_analysis.h)
`obs_rmse`, `obs_mae`, `obs_convergence_time`,
`obs_compare_create/evaluate/print`

### Separation Principle (separation_principle.h)
`oc_create/free`, `oc_set_observer`, `oc_update`,
`oc_closed_loop_matrix`, `oc_is_stable`

## Formal Verification (Lean 4)
- Observer error dynamics structure
- Kalman gain optimality theorem
- Separation principle eigenvalue union
- Pole placement for observable systems

## Design Guidelines

### Pole Placement for Luenberger Observer
- Observer poles should be 2-10x faster than controller poles
- For a 2nd-order system with desired bandwidth w: poles at -2w, -3w
- Faster poles improve convergence but amplify measurement noise
- Overshoot <= 2x initial error is typical for well-designed observers

### Kalman Filter Tuning
- **Q (process noise)**: larger = faster convergence, more noise
- **R (measurement noise)**: larger = smoother estimates, slower response
- **P0 (initial covariance)**: large = fast initial convergence
- Steady-state reached when trace(P) stabilizes

### Separation Principle
- Observer and controller eigenvalues are independent
- Closed-loop eigenvalues = eig(A-BK) U eig(A-LC)
- Observer does not affect stability margins if correctly designed
- Valid for LTI systems only; may fail for nonlinear/uncertain systems

## Numerical Considerations
- Use double precision for matrix operations
- Check observability before observer design
- Condition number of observability matrix affects gain accuracy
- For ill-conditioned systems, consider Kalman filter instead

## Reference
- Luenberger, D.G. (1964). Observing the state of a linear system. *IEEE Trans. Mil. Electron.*
- Luenberger, D.G. (1971). An introduction to observers. *IEEE Trans. Autom. Control*
- Kalman, R.E. (1960). A new approach to linear filtering and prediction. *ASME J. Basic Eng.*
- Anderson, B.D.O. & Moore, J.B. (1979). *Optimal Filtering*. Prentice-Hall.
- Chen, C.T. (1999). *Linear System Theory and Design*. Oxford.
