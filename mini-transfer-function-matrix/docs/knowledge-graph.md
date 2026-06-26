# Knowledge Graph -- Transfer Function Matrix

## L1: Definitions

- Transfer function
- Transfer function matrix
- MIMO
- Pole
- Zero
- Nyquist plot
- Bode plot

## L2: Core Concepts

- G(s)=C(sI-A)^{-1}B+D
- Poles = eigenvalues of A
- Zeros: s where rank(G(s))<normal rank
- MIMO: G(s) is p x m matrix of transfer functions

## L3: Math Structures

- Smith-McMillan form: G(s)=U(s)M(s)V(s)
- McMillan degree = minimal realization order
- Transmission zeros
- H2 norm: trace integral
- Hinf norm: sup sigma_max(G(jw))

## L4: Fundamental Laws

- Kalman frequency-domain theory
- Rosenbrock multivariable frequency response
- Bode integral formula
- Youla parameterization
- Doyle-Francis-Tannenbaum robust control

## L5: Algorithms/Methods

- State-space to TF conversion
- Pole/zero computation
- Frequency response (Bode/Nyquist)
- H2/Hinf norm computation
- Smith-McMillan form

## L6: Canonical Problems

- SISO Bode plot generation
- MIMO Nyquist array
- Transmission zero detection
- Hinf norm via bisection

## L7: Applications

- Frequency-domain analysis
- Robust control design
- System identification
- Loop-shaping

## L8: Advanced Topics

- Gap metric
- V-gap metric
- Coprime factorization
- Characteristic loci
- Inverse Nyquist array

## L9: Research Frontiers

- Data-driven frequency response
- ML for transfer function fitting
- Neural operator for MIMO systems

