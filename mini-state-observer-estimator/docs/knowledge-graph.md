# Knowledge Graph -- State Observer Estimator

## L1: Definitions

- State observer
- Luenberger observer
- Kalman filter
- Separation principle
- Reduced-order observer
- Extended Kalman filter

## L2: Core Concepts

- Observer: estimates x from y=Cx with dynamics xhat_dot=A*xhat+Bu+L(y-C*xhat)
- Separation: observer+controller eigenvalues are independent
- Kalman: optimal observer minimizing estimation error covariance

## L3: Math Structures

- Luenberger error dynamics: edot=(A-LC)e
- Observer gain: pole placement on A^T and C^T
- Kalman: P_{k+1}=AP_kA^T+Q-K_k(CP_kC^T+R)K_k^T
- Separation: det(sI-(A-BK))*det(sI-(A-LC))

## L4: Fundamental Laws

- Luenberger observer (1964)
- Kalman filter (1960)
- Separation principle
- LQG theorem
- Duality: observer <-> controller

## L5: Algorithms/Methods

- Luenberger pole placement
- Kalman filter predict/update
- EKF linearization
- UKF sigma points
- Reduced-order observer

## L6: Canonical Problems

- Pendulum angle estimation from position
- Satellite orbit estimation
- Battery SOC estimation
- Drone IMU+GPS fusion

## L7: Applications

- Robotics state estimation
- Navigation systems
- Process monitoring
- Automotive sensor fusion

## L8: Advanced Topics

- High-gain observer
- Sliding mode observer
- Moving horizon estimation
- Distributed Kalman filter

## L9: Research Frontiers

- Learning-based observers
- Differentiable Kalman filter
- Neural network observers

