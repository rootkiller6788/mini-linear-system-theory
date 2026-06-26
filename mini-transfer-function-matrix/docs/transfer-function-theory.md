# Transfer Function Theory

## Definition
The transfer function G(s) of an LTI system is the Laplace transform of
its impulse response: G(s) = Y(s)/U(s) (zero initial conditions).

For state-space systems: G(s) = C(sI - A)^{-1}B + D

## Properties
- **Proper**: degree(numerator) <= degree(denominator). Realizable.
- **Strictly proper**: degree(num) < degree(den). No direct feedthrough.
- **DC gain**: G(0) = steady-state gain to constant input.
- **Poles**: roots of denominator = eigenvalues of A.
- **Zeros**: roots of numerator = values where G(s)=0.

## Standard Forms
- **First-order**: K/(tau*s + 1) — time constant tau
- **Second-order**: K*wn^2/(s^2 + 2*zeta*wn*s + wn^2)
- **Integrator**: K/s — infinite DC gain, -90 degree phase
- **PID**: Kp + Ki/s + Kd*s — combined P, I, D action

## The Leverrier-Faddeev Algorithm
(sI-A)^{-1} = (s^{n-1}*R0 + ... + Rn-1) / (s^n + a1*s^{n-1} + ... + an)

where Rk and ak are computed iteratively:
a1 = -tr(A), R0 = I
ak = -tr(A*R_{k-1})/k
Rk = A*R_{k-1} + ak*I
