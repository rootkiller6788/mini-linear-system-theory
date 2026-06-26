# Knowledge Graph -- Linear Matrix Inequality

## L1: Definitions

- LMI
- Schur complement
- Semidefinite programming
- Lyapunov LMI
- Feasibility
- Convex optimization

## L2: Core Concepts

- LMI: F(x)=F0+sum(x_i*F_i)>=0
- Schur complement reduces nonlinear to LMI
- Lyapunov inequality A^TP+PA<0 is an LMI in P
- LMIs define convex feasible sets

## L3: Math Structures

- F(x)>=0 with F symmetric
- Schur: [A B;B^T C]>=0 iff A-BC^{-1}B^T>=0
- Lyapunov LMI: A^TP+PA+Q<=0
- KYP lemma: frequency condition <-> LMI

## L4: Fundamental Laws

- Boyd et al. LMI in control (1994)
- KYP lemma (Kalman-Yakubovich-Popov)
- Nesterov-Nemirovskii interior-point methods
- Gahinet-Apkarian LMI solver

## L5: Algorithms/Methods

- Schur complement test
- Lyapunov LMI setup
- Feasibility check via eigenvalues
- Interior-point LMI solver
- D-stability LMI

## L6: Canonical Problems

- Stability analysis via Lyapunov LMI
- H-infinity controller via bounded real lemma
- H2 controller via LMI
- D-stability pole placement

## L7: Applications

- Control system design
- Robust stability analysis
- Multi-objective control
- Gain-scheduled control

## L8: Advanced Topics

- Sum-of-squares (SOS) programming
- Polynomial LMI
- Parameter-dependent LMI
- Robust LMI

## L9: Research Frontiers

- Neural network verification via LMI
- Safe RL with LMI constraints
- Large-scale SDP for control

