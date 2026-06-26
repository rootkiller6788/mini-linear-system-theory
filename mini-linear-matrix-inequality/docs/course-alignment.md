# Course Alignment: LMI Module

## MIT 6.241J - Dynamic Systems & Control
Lyapunov stability: lmi_lyapunov.h
Positive definiteness: lmi_core.h

## Stanford AA203 - Optimal & Learning-Based Control
LMI formulation: lmi_core.h
SDP solving: lmi_solver.h
H-infinity control: lmi_robust.h

## Berkeley EE222 - Robust Control
Bounded Real Lemma: lmi_robust_hinf_feasible
Quadratic stability: lmi_robust_polytopic_check
Stability margins: lmi_robust_stability_margin

## Learning Objectives
1. Formulate stability conditions as LMIs
2. Apply Schur complement for dimension reduction
3. Check LMI feasibility via eigenvalue methods
4. Solve Lyapunov equations for stability
5. Compute H-infinity norm bounds via BRL
