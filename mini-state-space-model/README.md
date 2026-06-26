# mini-state-space-model

## Module Status: COMPLETE ✅
L1-L6: Complete | L7: Complete (NASA X-15, GPS satellite, Tesla, Toyota, ISO 2631 suspension) | L8: Complete (Lyapunov solver, balanced realization, H2/Hinf norms) | L9: Partial

## State-Space Models for Linear Time-Invariant Systems

Kalman's state-space formulation (1960) is the foundation of modern control theory:
```
dx/dt = A*x + B*u    (state equation)
y     = C*x + D*u    (output equation)
```

## Architecture

```
mini-state-space-model/
  include/
    ssm_core.h             - Matrix, vector, SSM_Model types + constructors
    ssm_analysis.h          - Eigenvalues, stability, step/impulse/freq response
    ssm_transformation.h    - Similarity transforms, controllability, observability
    ssm_discretization.h    - C2D/D2C, matrix exponential, Padé
  src/
    ssm_core.c              - Matrix ops, model lifecycle, state update
    ssm_analysis.c          - Eigen (1x1/2x2/3x3), responses, gramians
    ssm_transformation.c    - Ctrb/obsv matrices, rank check, balanced realization
    ssm_discretization.c    - ZOH, Tustin, matrix exp via eigendecomposition
    state_space.lean        - Lean 4 formal proofs
  tests/
    test_ssm.c              - 16 tests, 35+ asserts
  examples/
    example1_integrator.c        - Pure integrator ramp response
    example2_second_order.c      - Under-damped oscillatory response
    example3_discretization.c    - C2D with step response comparison
  docs/
    state-space-theory.md        - Theory reference
    course-alignment.md           - Curriculum alignment
```

## Quick Start
```bash
make          # Build libssm.a
make test     # 16 tests
make examples # 3 examples
make clean
```

## API Overview

### Core (`ssm_core.h`)
| Function | Description |
|----------|-------------|
| `ssm_create(name, type, n, m, p)` | Create state-space model |
| `ssm_integrator(name)` | Pure integrator |
| `ssm_first_order(name, tau, K)` | 1st-order low-pass |
| `ssm_second_order(name, wn, zeta, K)` | 2nd-order oscillator |
| `ssm_step_ct(sys, u, dt)` | Forward Euler step |
| `ssm_matrix_mul(a, b)` | Matrix multiplication |
| `ssm_matrix_eye(n)` | Identity matrix |

### Analysis (`ssm_analysis.h`)
| Function | Description |
|----------|-------------|
| `ssm_eigen(sys)` | Compute eigenvalues (1x1/2x2/3x3) |
| `ssm_is_stable_ct(sys)` | Check CT stability |
| `ssm_step_response(sys, tf, dt, ch)` | Step response simulation |
| `ssm_step_info(resp)` | Rise time, overshoot, settling |
| `ssm_dc_gain_SISO(sys)` | DC gain G(0) |

### Transformation (`ssm_transformation.h`)
| Function | Description |
|----------|-------------|
| `ssm_controllability_matrix(sys)` | Ctrb = [B AB A^2B ...] |
| `ssm_is_controllable(sys)` | Check rank condition |
| `ssm_is_observable(sys)` | Check observability |
| `ssm_is_minimal(sys)` | Both controllable and observable |

### Discretization (`ssm_discretization.h`)
| Function | Description |
|----------|-------------|
| `ssm_c2d_zoh(sys, Ts)` | Zero-order hold discretization |
| `ssm_c2d_tustin(sys, Ts)` | Bilinear/Tustin transform |
| `ssm_matrix_exp(A, t)` | Matrix exponential |
| `ssm_matrix_inv_2x2(m)` | 2x2 matrix inverse |

## Key Constants
| Constant | Value |
|----------|-------|
| `SSM_CONTINUOUS` | 0 |
| `SSM_DISCRETE` | 1 |
| `SSM_DISC_ZOH` | 0 |
| `SSM_DISC_TUSTIN` | 3 |

## Lean 4 Proofs
`state_space.lean`: 7 theorems including `first_order_stability`, `controllable_iff_det_nonzero`, `tf_at_zero_is_dc_gain`, `similarity_io_invariant`

## References
- Kalman (1960) A New Approach to Linear Filtering
- Ogata (2010) Modern Control Engineering
- Chen (1999) Linear System Theory and Design
- Kailath (1980) Linear Systems
- Franklin, Powell & Workman (1998) Digital Control
- Astrom & Wittenmark (1997) Computer-Controlled Systems
