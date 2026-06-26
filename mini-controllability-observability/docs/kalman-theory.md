# Controllability & Observability — Kalman Theory

## Kalman Rank Condition (1960)
System (A,B) controllable iff rank([B AB ... A^{n-1}B]) = n
System (A,C) observable iff rank([C; CA; ...; CA^{n-1}]) = n

## PBH Test (Hautus, 1969)
Controllable: rank([lambda*I - A, B]) = n for all eigenvalues lambda
Observable: rank([lambda*I - A; C]) = n for all eigenvalues lambda

## Duality Principle
(A,B) controllable iff (A^T, C^T) observable in the dual system
This enables unified treatment of control and estimation.

## Gramians (Infinite Horizon)
A*Wc + Wc*A^T + B*B^T = 0  (Controllability Lyapunov)
A^T*Wo + Wo*A + C^T*C = 0  (Observability Lyapunov)

## Kalman Decomposition (1962)
Structural decomposition into 4 subsystems:
S1: controllable + observable (minimal realization)
S2: controllable + unobservable
S3: uncontrollable + observable
S4: uncontrollable + unobservable

## Minimal Realization
A realization (A,B,C) is minimal iff it is both controllable and observable.
McMillan degree = order of minimal realization.

## Key References
1. Kalman, R.E. (1960). On the general theory of control systems. IFAC.
2. Kalman, R.E. (1962). Canonical structure of linear systems. PNAS.
3. Gilbert, E.G. (1963). Controllability and observability. SIAM Control.
4. Hautus, M.L.J. (1969). Controllability and observability conditions. Indag. Math.
