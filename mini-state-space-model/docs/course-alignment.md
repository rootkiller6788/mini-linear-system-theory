# Course Alignment — State-Space Models

## MIT 6.241J: Dynamic Systems and Control
- State-space = foundation of modern control
- Solution: x(t) = e^{At} x0 + int(e^{A(t-tau)} B u(tau) dtau)
- Module: ssm_step_ct, ssm_matrix_exp

## Stanford AA203: Optimal and Learning-based Control
- LQR requires state-space form
- Discretization for digital implementation
- Module: ssm_c2d_zoh, ssm_c2d_tustin

## Berkeley EE221A: Linear Systems Theory
- Controllability, observability, minimality
- Kalman decomposition
- Module: ssm_controllability_matrix, ssm_is_controllable

## Berkeley EE222: Nonlinear Systems
- Linearization around equilibrium: A = df/dx
- State-space as local approximation
- Module: ssm_eigen for stability of linearization

## Caltech CDS110: Introduction to Control Theory
- From ODE to state-space
- Pole placement via state feedback
- Module: ssm_second_order, ssm_step_response

## ETH 227-0216: System Identification
- State-space model structure selection
- Canonical forms for identifiability
- Module: ssm_to_canonical

## Key Formulas
- dx/dt = Ax + Bu, y = Cx + Du
- x(t) = e^{At} x0 + int_0^t e^{A(t-tau)} B u(tau) dtau
- G(s) = C(sI - A)^{-1}B + D
- eigenvalues: det(lambda*I - A) = 0
- Ad = e^{A*Ts}, Bd = (int_0^{Ts} e^{A*tau} dtau) B

## Teaching Notes
1. Week 1-2: From ODEs to state-space
2. Week 3-4: Matrix exponential and solution
3. Week 5-6: Stability via eigenvalues
4. Week 7-8: Controllability and observability
5. Week 9-10: Discretization, canonical forms
