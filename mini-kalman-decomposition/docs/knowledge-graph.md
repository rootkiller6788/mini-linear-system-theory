# Knowledge Graph -- Kalman Decomposition

## L1: Definitions

- Kalman decomposition
- Controllable/observable subspace
- Uncontrollable/unobservable subspace
- Minimal realization
- Canonical structure theorem

## L2: Core Concepts

- Every LTI system decomposes into 4 subsystems: CO, CObar, CbarO, CbarObar
- Only CO subsystem contributes to input-output behavior
- Minimal realization = CO subsystem
- Kalman decomposition is basis for model reduction

## L3: Math Structures

- Decomposition: A~TAT^{-1}, B~TB, C~CT^{-1} with T as basis change
- CO subspace dimension = rank([C AB ... A^{n-1}B])
- Minimal order = rank of Hankel matrix
- Balanced realization: equal controllability/observability Gramians

## L4: Fundamental Laws

- Kalman canonical structure theorem (1962)
- Gilbert realization theory
- Ho-Kalman minimal realization algorithm
- Moore balanced truncation (1981)

## L5: Algorithms/Methods

- Kalman decomposition via basis transform
- Minimal realization computation
- Balanced truncation
- Hankel singular value computation
- Model order reduction

## L6: Canonical Problems

- Reduce 4th-order system to 2nd-order minimal
- Balanced truncation of heat equation model
- Kalman decomposition of flexible beam model

## L7: Applications

- Control system design
- Model reduction for simulation
- System identification
- H-infinity controller synthesis

## L8: Advanced Topics

- Balanced POD
- Cross-Gramian methods
- Frequency-weighted balanced truncation
- Nonlinear balanced truncation

## L9: Research Frontiers

- Data-driven balanced truncation
- ML-based model reduction
- Quantum system model reduction

