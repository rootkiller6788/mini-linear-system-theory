# Course Alignment -- Transfer Function Matrix

## MIT 6.241J: Dynamic Systems and Control
- **From state-space to TF**: G(s) = C(sI-A)^{-1}B + D
- **MIMO poles and zeros**: Transmission zeros vs. invariant zeros
- Connection: `tfm_from_ss`, `tfm_poles_zeros`

## Stanford EE363: Convex Optimization
- **H2 and Hinf norms**: Frequency-domain performance measures
- **Robust stability**: Small gain theorem in frequency domain

## Berkeley EE221A
- **McMillan degree**: Minimal realization order
- **Smith-McMillan form**: Canonical form for MIMO transfer functions

## Key Formulas
```
G(s) = C(sI-A)^{-1}B + D
G(s) = N(s) * D(s)^{-1}  (right coprime factorization)
||G||_2^2 = (1/2pi) * integral tr[G(jw)*G(jw)] dw
```

## Exercises
1. Convert state-space model to transfer function matrix
2. Compute MIMO poles and transmission zeros
3. Calculate H2 norm via Lyapunov equation
