# Pole Placement Theory

## State Feedback
For LTI system: dx/dt = Ax + Bu, apply u = -Kx
Closed loop: dx/dt = (A - BK)x
Poles = eigenvalues(A - BK)

## Controllability Requirement
Poles can be arbitrarily placed iff (A,B) is controllable.
rank([B AB ... A^{n-1}B]) = n

## Ackermann Formula
K = [0 ... 0 1] * C^{-1} * alpha_c(A)
where C = controllability matrix
alpha_c = desired characteristic polynomial evaluated at A

## Robustness
Condition number of eigenvector matrix determines
sensitivity. Multi-input systems provide freedom to
optimize robustness.
