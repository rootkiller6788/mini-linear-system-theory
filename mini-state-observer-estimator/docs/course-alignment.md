# Course Alignment -- State Observer & Estimator

## MIT 6.241J: Dynamic Systems and Control
- **Luenberger observer**: dx_hat/dt = A x_hat + B u + L(y - C x_hat)
- **Separation principle**: Observer poles + controller poles independent
- Connection: `luenberger_pole_place`

## Stanford AA203: Optimal Control
- **Kalman filter**: Optimal observer for stochastic systems
- **Duality**: Observer gain L <-> LQR gain K (via transpose)

## Berkeley EE221A
- **Observability Gramian**: Infinite-horizon observability cost
- **Reduced-order observer**: Only estimate unmeasured states

## Key Formulas
```
Luenberger: dx_hat/dt = A x_hat + B u + L(y - C x_hat)
            e = x - x_hat, de/dt = (A - LC)e

Kalman:     P_{k+1|k} = A P_{k|k} A^T + Q
            K_k = P_{k+1|k} C^T (C P_{k+1|k} C^T + R)^{-1}

Separation: det(sI - (A-BK)) * det(sI - (A-LC)) = closed-loop poles
```

## Exercises
1. Design Luenberger observer for mass-spring system
2. Implement Kalman filter for noisy measurements
3. Verify separation principle numerically
