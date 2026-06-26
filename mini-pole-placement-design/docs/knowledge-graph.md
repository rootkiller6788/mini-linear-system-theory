# Knowledge Graph -- Pole Placement Design

## L1: Definitions

- Pole placement
- Ackermann formula
- State feedback
- Eigenvalue assignment
- Controllable canonical form
- Bass-Gura formula

## L2: Core Concepts

- Pole placement: choose K such that eig(A-BK)=desired poles
- Ackermann: K=[0...0 1]*C^{-1}*phi(A)
- Only possible if (A,B) controllable

## L3: Math Structures

- Feedback: A_cl = A - BK
- Ackermann: phi(A)=prod(A-lambda_i*I)
- Canonical form: controllable canonical
- Multi-input: dyadic feedback

## L4: Fundamental Laws

- Wonham pole placement theorem (1967)
- Ackermann formula (1972)
- Bass-Gura formula
- Kautsky-Nichols-VanDooren robust placement

## L5: Algorithms/Methods

- Ackermann formula implementation
- Pole placement via canonical form
- Multi-input pole placement
- Regional pole placement
- Robust eigenstructure assignment

## L6: Canonical Problems

- Mass-spring-damper pole placement
- Inverted pendulum stabilization
- DC motor speed control
- Aircraft pitch control

## L7: Applications

- Robotics joint control
- Aerospace attitude control
- Automotive suspension
- Power electronics

## L8: Advanced Topics

- Eigenstructure assignment
- Minimum norm pole placement
- Regional eigenvalue constraints
- Multi-model simultaneous stabilization

## L9: Research Frontiers

- Learning-based pole placement
- Adaptive eigenvalue assignment
- Data-driven controller design

