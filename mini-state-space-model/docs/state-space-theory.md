# State-Space Model Theory

## The State-Space Representation

Kalman's state-space formulation (1960) revolutionized control theory by
representing systems as first-order differential equations:

```
dx/dt = A*x + B*u    (state equation)
y     = C*x + D*u    (output equation)
```

Advantages over transfer functions:
- Handles MIMO systems naturally
- Captures internal dynamics (not just input-output)
- Generalizes to time-varying and nonlinear systems
- Amenable to numerical computation

## Matrix Operations

| Operation | Definition | Property |
|-----------|-----------|----------|
| Addition | C = A + B | Commutative |
| Multiplication | C = A * B | Non-commutative |
| Transpose | A^T | (A^T)^T = A |
| Determinant | det(A) | det(AB) = det(A)*det(B) |
| Trace | tr(A) | Sum of diagonal elements |

## Stability

### Continuous-Time
System is stable iff all eigenvalues of A satisfy: Re(lambda_i) < 0

### Discrete-Time
System is stable iff all eigenvalues of A satisfy: |lambda_i| < 1

### Stability Margin
- CT: min( -Re(lambda_i) )
- DT: min( 1 - |lambda_i| )

## Eigenvalue Analysis

For 2x2 system:
- Trace = a11 + a22 = sum of eigenvalues
- Determinant = a11*a22 - a12*a21 = product of eigenvalues
- Discriminant = trace^2 - 4*det
  - > 0: Real distinct eigenvalues
  - = 0: Repeated eigenvalue
  - < 0: Complex conjugate pair

Natural frequency: omega_n = |lambda|
Damping ratio: zeta = -Re(lambda) / |lambda|

## Controllability & Observability

### Controllability Matrix
C = [B | AB | A^2B | ... | A^{n-1}B]

System is controllable iff rank(C) = n.

### Observability Matrix
O = [C; CA; CA^2; ...; CA^{n-1}]

System is observable iff rank(O) = n.

### Kalman Decomposition
Every system can be decomposed into:
- Controllable + Observable (minimal)
- Controllable + Unobservable
- Uncontrollable + Observable
- Uncontrollable + Unobservable

## Discretization

### Zero-Order Hold (Exact)
Ad = expm(A*Ts)
Bd = int(expm(A*tau), 0..Ts) * B

### Forward Euler (Approximate)
Ad = I + A*Ts, Bd = B*Ts

### Tustin/Bilinear
Ad = (I + A*Ts/2) / (I - A*Ts/2)

## References
- Kalman (1960) A New Approach to Linear Filtering
- Ogata (2010) Modern Control Engineering
- Chen (1999) Linear System Theory and Design
- Kailath (1980) Linear Systems
