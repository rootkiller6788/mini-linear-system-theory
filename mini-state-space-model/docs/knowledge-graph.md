# Knowledge Graph -- State Space Model

## L1: Definitions

- State-space representation
- State vector
- Input/output
- System matrix
- State transition matrix
- Matrix exponential
- Discretization

## L2: Core Concepts

- xdot=Ax+Bu, y=Cx+Du
- State contains all memory of the system
- State transition: x(t)=exp(At)x(0)+integral exp(A(t-tau))Bu(tau)dtau

## L3: Math Structures

- exp(At)=sum (At)^k/k!
- Discretization: Ad=exp(A*dt), Bd=integral exp(A*tau)B dtau
- Coordinate transform: x~=Tx, A~=TAT^{-1}
- Eigenvalues of A = system poles

## L4: Fundamental Laws

- Kalman state-space theory (1960)
- Zadeh-Desoer linear systems
- Gilbert realization
- Rosenbrock system matrix

## L5: Algorithms/Methods

- Matrix exponential (Pad¨¦, scaling+squaring)
- Discretization (zero-order hold)
- Eigenvalue/pole analysis
- Coordinate transforms
- Stability check

## L6: Canonical Problems

- Mass-spring-damper to state-space
- RLC circuit state-space
- DC motor model
- Flexible structure modeling

## L7: Applications

- Control system design
- Simulation
- System identification
- Model-based control

## L8: Advanced Topics

- Descriptor systems (DAE)
- Time-varying state-space
- Switched linear systems
- Port-Hamiltonian systems

## L9: Research Frontiers

- Data-driven state-space models
- Koopman operator
- Neural state-space models

