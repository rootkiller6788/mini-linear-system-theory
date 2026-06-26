# Kalman Decomposition Theory

R.E. Kalman (1960, 1963) established the canonical structure theorem for linear
time-invariant systems: every state space decomposes into four orthogonal subspaces.

## The Four Subspaces

| Subspace | Controllable | Observable | I/O Contribution |
|----------|-------------|------------|-----------------|
| CO | Yes | Yes | Full |
| COb | Yes | No | None |
| CbO | No | Yes | None |
| CbOb | No | No | None |

Only the CO subsystem contributes to the transfer function G(s) = C(sI-A)^{-1}B + D.

## Key Results

1. **Minimal realization**: The CO subsystem is minimal (smallest state dimension)
2. **Controllability**: rank([B AB ... A^{n-1}B]) = n
3. **Observability**: rank([C; CA; ...; CA^{n-1}]) = n
4. **Duality**: (A,C) observable iff (A',C') controllable
5. **McMillan degree**: Order of minimal realization = rank of Hankel matrix

## References
- Kalman, R.E. (1960). On the General Theory of Control Systems. IFAC.
- Kalman, R.E. (1963). Mathematical Description of Linear Dynamical Systems. SIAM J. Control.
- Gilbert, E.G. (1963). Controllability and Observability. SIAM J. Control.
