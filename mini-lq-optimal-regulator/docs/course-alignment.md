# Course Alignment -- LQ Optimal Regulator

## MIT 6.241J: Dynamic Systems and Control
- **Quadratic cost**: J = integral(x^T Q x + u^T R u) dt
- **Algebraic Riccati Equation**: A^T P + P A - P B R^{-1} B^T P + Q = 0
- Connection: `lqr_solve_are` via Schur method

## Stanford AA203: Optimal Control
- **Dynamic programming**: HJB equation -> ARE for LQ case
- **Infinite horizon**: Stabilizing solution of the ARE

## Berkeley EE221A / EE222
- **LQR properties**: Guaranteed gain margin (1/2, inf) and phase margin >= 60 deg
- **Frequency-domain**: Return difference inequality |I + L(jw)| >= 1

## Key Formulas
```
Cost:     J = sum(x_k^T Q x_k + u_k^T R u_k)
ARE:      A^T P + P A - P B R^{-1} B^T P + Q = 0
Gain:     K = R^{-1} B^T P
Return difference: |I + L(jw)| >= 1 for all w
```

## Exercises
1. Solve ARE via Schur decomposition
2. Compute LQR gain and stability margins
3. Compare finite vs. infinite horizon solutions
