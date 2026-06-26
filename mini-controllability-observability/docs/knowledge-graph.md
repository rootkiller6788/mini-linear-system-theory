# Knowledge Graph -- Controllability Observability

## L1: Definitions

- Controllability
- Observability
- Controllability Gramian
- Observability Gramian
- PBH test
- Hautus test
- Duality principle

## L2: Core Concepts

- Controllability: can drive state from any x0 to any xf in finite time
- Observability: can reconstruct x(0) from y(t) over finite interval
- Duality: (A,B) controllable iff (A^T,B^T) observable

## L3: Math Structures

- Controllability matrix: C=[B AB A^2B ... A^{n-1}B]
- Observability matrix: O=[C; CA; CA^2; ... CA^{n-1}]
- Gramian: W_c(T)=integral exp(At)BB^T exp(A^Tt) dt
- PBH: rank([lambda*I-A, B]) = n for all lambda

## L4: Fundamental Laws

- Kalman controllability theorem (1960)
- Gilbert controllability theorem (1963)
- Hautus PBH test (1969)
- Popov-Belevitch-Hautus lemma

## L5: Algorithms/Methods

- Controllability matrix rank test
- Gramian computation and rank
- PBH eigenvalue test
- Canonical form (controllable)
- Stabilizability check

## L6: Canonical Problems

- Mass-spring-damper controllability
- Inverted pendulum controllability
- Double integrator observation
- Satellite attitude observability

## L7: Applications

- L6 examples: mass-spring, inverted pendulum, satellite
- Drone flight control
- Robot arm trajectory
- Power grid state estimation

## L8: Advanced Topics

- Output controllability
- Structural controllability
- Network controllability
- Controllability under constraints

## L9: Research Frontiers

- Controllability of quantum systems
- Data-driven controllability
- ML for observability analysis

