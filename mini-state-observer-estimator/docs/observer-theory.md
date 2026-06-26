# State Observer and Estimator Theory

## Luenberger Observer (1964)

The Luenberger observer estimates the full state vector from output measurements:
```
dx_hat/dt = A*x_hat + B*u + L*(y - C*x_hat)
```
Design L so (A-LC) has desired eigenvalues (typically 2-10x faster than controller).

## Kalman Filter (1960)

Optimal state estimator for linear stochastic systems:
- **Prediction**: x_pred = A*x + B*u, P_pred = A*P*A' + Q
- **Update**: K = P_pred*C'*(C*P_pred*C' + R)^(-1)
- **State update**: x = x_pred + K*(y - C*x_pred)
- **Covariance**: P = (I - K*C)*P_pred

## Reduced-Order Observer

When some states are directly measured (y = x2), only estimate x1:
- Observer order: n - p (instead of n for full-order)
- Recovery: x1_hat = z - T*y

## Separation Principle

For linear systems, the observer and controller can be designed independently:
- Closed-loop poles = poles(A-BK) ∪ poles(A-LC)
- The observer does not affect the controller eigenvalues

## Reference
- Luenberger, D.G. (1964). Observing the state of a linear system. *IEEE Trans. Mil. Electron.*
- Kalman, R.E. (1960). A new approach to linear filtering and prediction problems. *ASME J. Basic Eng.*
