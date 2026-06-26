# Knowledge Graph -- Lq Optimal Regulator

## L1: Definitions

- LQR
- Algebraic Riccati Equation
- Quadratic cost
- State feedback gain
- Stability margins
- LQG

## L2: Core Concepts

- LQR minimizes J=int(x^T Q x + u^T R u)dt
- ARE: A^TP+PA-PBR^{-1}B^TP+Q=0
- LQR gain: K=R^{-1}B^TP
- Guaranteed margins: GM=inf, PM>=60 deg

## L3: Math Structures

- Hamiltonian matrix: H=[A -BR^{-1}B^T; -Q -A^T]
- ARE solution via Schur decomposition
- Return difference: |I+L(jw)|>=1
- LQR cost: J*=x0^T P x0

## L4: Fundamental Laws

- Kalman LQR theorem (1960)
- Doyle-Stein robustness
- Anderson-Moore optimal control
- Willems dissipativity

## L5: Algorithms/Methods

- ARE solver (Schur method)
- LQR gain computation
- Stability margin check
- Discrete LQR (DARE)
- LQG = LQR + Kalman filter

## L6: Canonical Problems

- Satellite attitude LQR
- Drone hovering LQR
- Double integrator LQR
- Flexible beam LQR

## L7: Applications

- Aerospace guidance
- Robotics control
- Process control
- Automotive cruise control

## L8: Advanced Topics

- H2-optimal control via LMI
- Infinite-horizon vs finite-horizon LQR
- Output-weighted LQR
- Constrained LQR

## L9: Research Frontiers

- Learning-based LQR
- Data-driven ARE
- Safe RL with LQR baseline

