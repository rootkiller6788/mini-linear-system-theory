# MIMO System Analysis via Transfer Function Matrices

## Transfer Function Matrix
For a p-output, m-input system, G(s) is a p*m matrix where each entry
g_ij(s) is the transfer function from input j to output i.

## Poles and Zeros of MIMO Systems
- **System poles**: roots of the pole polynomial (least common denominator)
- **Transmission zeros**: values of s where G(s) loses normal rank
- **Invariant zeros**: eigenvalues of the system matrix pencil
- **Smith-McMillan form**: diagonal form revealing pole/zero structure

## Interconnections
- **Series**: G(s) = G2(s)*G1(s) (dimensions must match: p1=m2)
- **Parallel**: G(s) = G1(s)+G2(s) (same dimensions)
- **Feedback**: G(s) = G1(s)*(I+G2(s)*G1(s))^{-1}
- **Sensitivity**: S(s) = (I+L(s))^{-1}
- **Complementary Sensitivity**: T(s) = L(s)*(I+L(s))^{-1}

## Singular Value Analysis
For MIMO systems, Bode plots generalize to singular value plots:
- sigma_max(G(jw)): maximum gain at frequency w
- sigma_min(G(jw)): minimum gain at frequency w
- H-infinity norm: sup_w sigma_max(G(jw))
- Condition number: sigma_max/sigma_min — measures directionality

## The Small Gain Theorem
If |G1*G2|_{inf} < 1, the feedback interconnection is stable.
This is the foundation of robust control theory.
