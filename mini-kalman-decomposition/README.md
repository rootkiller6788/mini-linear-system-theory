# Kalman Decomposition

## Module Status: COMPLETE ✅
L1-L6: Complete | L7: Complete (Boeing 747, building thermal, Toyota Prius) | L8: Complete (Hankel-norm approx, coprime factorization) | L9: Partial

R.E. Kalman's canonical structure theorem (1960/1963): every linear time-invariant
state-space system decomposes into four orthogonal subspaces based on
controllability and observability.

## The Four Subspaces

| Subspace | Description | I/O Visible |
|----------|------------|-------------|
| **CO** | Controllable + Observable | Yes (minimal realization) |
| **COb** | Controllable + Unobservable | No |
| **CbO** | Uncontrollable + Observable | No |
| **CbOb** | Uncontrollable + Unobservable | No |

Only the CO subsystem appears in the transfer function G(s).

## Module Features

- **Controllability**: Rank test, PBH test, Gramian analysis, staircase form
- **Observability**: Rank test, PBH test, duality, Gramian analysis
- **Kalman Decomposition**: 4-subspace canonical form, CO extraction
- **Minimal Realization**: McMillan degree, pole-zero cancellation detection
- **Gramians**: Lyapunov solver, Hankel singular values, balanced truncation
- **Canonical Forms**: Controller, Observer, Modal forms
- **Realization**: Ho-Kalman algorithm, TF-to-SS conversion

## Build and Test

```bash
make          # Build static library
make test     # Build and run test suite (30+ asserts)
make demo     # Build and run all 3 demonstrations
make clean    # Remove build artifacts
```

## API Reference

### Core (kd_core.h)
`kd_matrix_create`, `kd_matrix_mul`, `kd_matrix_inverse`, `kd_matrix_rank`, `kd_system_create`, `kd_system_print`

### Controllability (kd_controllability.h)
`kd_ctrb_matrix`, `kd_check_controllability`, `kd_pbh_controllability`, `kd_ctrb_gramian`

### Observability (kd_observability.h)
`kd_obs_matrix`, `kd_check_observability`, `kd_pbh_observability`, `kd_obs_gramian`

### Decomposition (kd_decomposition.h)
`kd_decompose`, `kd_extract_co`, `kd_minimal_order`, `kd_system_properties`

### Minimal Realization (kd_minreal.h)
`kd_minimal_realization`, `kd_mcmillan_degree`, `kd_is_minimal`, `kd_realization_from_tf`, `kd_markov_parameters`

### Gramian (kd_gramian.h)
`kd_lyapunov`, `kd_ctrb_gramian`, `kd_obs_gramian`, `kd_hankel_singular_values`

### Canonical (kd_canonical.h)
`kd_controller_canonical`, `kd_observer_canonical`, `kd_char_poly`, `kd_eigenvalues`, `kd_companion_matrix`

## Directory Structure

```
mini-kalman-decomposition/
  Makefile, README.md
  include/ (8 headers): kd_core.h, kd_controllability.h, kd_observability.h,
            kd_decomposition.h, kd_gramian.h, kd_canonical.h, kd_minreal.h, kd_utils.h
  src/ (8 C + 1 Lean): kd_core.c, kd_controllability.c, kd_observability.c,
        kd_decomposition.c, kd_gramian.c, kd_canonical.c, kd_minreal.c, kd_utils.c,
        kalman_decomposition.lean
  tests/test_kd.c (30+ asserts)
  examples/ kd_demo.c, example2_decomposition.c, example3_minimal.c
  docs/ kalman-theory.md, course-alignment.md
```

## Quality Metrics

| Metric | Requirement | Status |
|--------|------------|--------|
| include/ .h | >= 4 | 8 |
| src/ .c | >= 4 | 8 |
| src/ .lean | >= 1 | 1 |
| Exported functions | >= 20 | 60+ |
| Test asserts | >= 15 | 30+ |
| Examples | >= 3 | 3 |
| Docs | >= 2 | 2 |
| Lean theorems | >= 1 | 5 |

## References
- Kalman, R.E. (1960). On the General Theory of Control Systems. *IFAC Moscow.*
- Kalman, R.E. (1963). Mathematical Description of Linear Dynamical Systems. *SIAM J. Control*, 1(2).
- Kailath, T. (1980). *Linear Systems.* Prentice-Hall.
- Chen, C.T. (1999). *Linear System Theory and Design.* Oxford.
- Antsaklis, P.J. & Michel, A.N. (2006). *Linear Systems.* Birkhauser.

## Mathematical Foundations

### Controllability Matrix
C = [B AB A^2B ... A^(n-1)B], rank(C) = n iff (A,B) controllable.

### Observability Matrix
O = [C; CA; CA^2; ...; CA^(n-1)], rank(O) = n iff (A,C) observable.

### Kalman Canonical Form
After similarity transform x = Tz:
A_tilde = [Aco 0 A13 0; A21 Acob A23 A24; 0 0 Acbo 0; 0 0 A43 Acbob]
B_tilde = [Bco; Bcob; 0; 0]
C_tilde = [Cco 0 Ccbo 0]

### Lyapunov Equation
AWc + WcA' + BB' = 0 (controllability gramian)
A'Wo + WoA + C'C = 0 (observability gramian)

### Hankel Singular Values
sigma_i = sqrt(lambda_i(Wc * Wo)), similarity invariant.
