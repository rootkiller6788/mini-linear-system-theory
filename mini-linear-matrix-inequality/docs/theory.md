# Linear Matrix Inequalities in Control

## Definition: F(x) = F0 + sum x_i*F_i > 0

## Key Theorems
1. Schur Complement: M>0 iff C>0 and A-B*inv(C)*B'>0
2. Lyapunov LMI: A''P+PA<0, P>0 => A is Hurwitz
3. Bounded Real Lemma: Hinf norm bound via LMI
4. Quadratic stability under polytopic uncertainty

## Solver Methods
- Eigenvalue gradient descent
- Cholesky-based PD check  
- Iterative Lyapunov equation solver

## References
Boyd, El Ghaoui, Feron, Balakrishnan (1994) LMIs in Control
Gahinet, Apkarian (1994) LMI Control Toolbox
Scherer, Weiland (2000) LMI in Control
