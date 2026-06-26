# LQR Optimal Regulator Theory

## 1. Problem Formulation

Given the linear time-invariant system:
  dx/dt = Ax + Bu,  x(0) = x0

Find the control u(t) that minimizes the quadratic cost:
  J = x(T)'Sx(T) + integral_0^T [x(t)'Qx(t) + u(t)'Ru(t)] dt

Where Q >= 0 (state weight), R > 0 (control weight), S >= 0 (terminal cost).

## 2. Algebraic Riccati Equation (ARE)

For infinite horizon (T = inf), the optimal cost is:
  J_opt = x0' P x0

where P solves the ARE:
  A'P + PA - P B R^{-1} B'P + Q = 0

And the optimal control law is:
  u(t) = -K x(t),  K = R^{-1} B' P

## 3. Solution Methods

### Kleinman (Newton) Iteration
Quadratic convergence. Each step solves a Lyapunov equation:
  A_k' P_{k+1} + P_{k+1} A_k + Q_k = 0

### Hamiltonian Schur Decomposition
Build the Hamiltonian matrix:
  H = [A    -B R^{-1} B']
      [-Q       -A'      ]

Order the Schur decomposition to separate stable/unstable subspaces.

## 4. Kalman's Stability Theorem

If (A,B) is stabilizable and (A,Qhalf) is detectable, then:
- P exists and is the unique positive semi-definite solution
- A_cl = A - BK is asymptotically stable
- u = -Kx is the unique optimal control

## 5. Guaranteed Robustness (Kalman, 1964)

The LQR return difference satisfies:
  |I + K(jwI - A)^{-1}B| >= 1  for all w

This guarantees:
- Gain margin: (0.5, inf) -- 50% to infinite gain tolerance
- Phase margin: >= 60 degrees
- These margins are INDEPENDENT of Q and R choices

## 6. Finite Horizon LQR

For finite T, the Riccati equation becomes time-varying:
  -dP/dt = A'P + PA - PBR^{-1}B'P + Q,  P(T) = S

As T -> inf, P(0) -> P_inf (the ARE solution).

## References
- Kalman, R.E. (1960). "Contributions to the Theory of Optimal Control."
- Anderson, B.D.O. & Moore, J.B. (1971). *Linear Optimal Control*.
- Lewis, F.L., Vrabie, D. & Syrmos, V.L. (2012). *Optimal Control*, 3rd Ed.
- Bryson, A.E. & Ho, Y.C. (1975). *Applied Optimal Control*.
