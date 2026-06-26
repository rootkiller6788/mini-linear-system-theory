# API Reference - LQ Optimal Regulator

## Architecture
```
include/  lqr_types.h      10+ structs, enums (LQRProblem, LQRSolution, etc.)
          lqr_riccati.h     ARE solvers + matrix ops (30+ functions)
          lqr_gain.h        Gain, stability, residual (15+ functions)
          lqr_finite.h      Finite horizon + time-varying (10+ functions)
          lqr_analysis.h    Margins, frequency, cost, Lyapunov (15+ functions)
          lqr_core.h        Convenience header + 25+ constants

src/      lqr_core.c        Matrix ops, problem setup (25+ functions)
          lqr_riccati.c     Kleinman/Schur/Eigen solvers
          lqr_gain.c        Optimal gain, stability checks
          lqr_finite.c      RK4 backward integration
          lqr_analysis.c    Robustness margins, cost analysis
          lq_optimal.lean   6 formal theorems
```

## Key Constants
```
LQR_INF             1e100     Infinite horizon sentinel
LQR_GAIN_MARGIN_LOWER 0.5    Guaranteed min gain margin
LQR_PHASE_MARGIN_MIN   60.0  Guaranteed phase margin (deg)
LQR_DEFAULT_MAX_ITER   100   Default Kleinman iterations
LQR_DEFAULT_TOLERANCE  1e-10 Convergence tolerance
```

## Lean 4 Theorems
- `lqr_optimality`: P solves ARE => u=-Kx is optimal
- `lqr_stability`: (A,B) stabilizable => A_cl is Hurwitz
- `kalman_return_difference`: |I+K(jwI-A)^{-1}B| >= 1
- `lqr_guaranteed_margins`: Gain margin (0.5,inf), phase >= 60 deg
- `finite_horizon_convergence`: P(0;T) -> P_inf as T -> inf
