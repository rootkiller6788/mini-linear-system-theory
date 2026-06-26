# Mini Linear System Theory

A collection of **from-scratch, zero-dependency C implementations** of university-level linear system theory — the mathematical foundation of modern control engineering established by Kalman (1960). Each module translates state-space formalism, canonical decompositions, and optimal design methods into runnable C code, bridging textbook equations with computational practice.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|--------|--------|-------------|
| [mini-state-space-model](mini-state-space-model/) | LTI state-space representation (A,B,C,D), stability analysis, Gramians, discretization (ZOH, Tustin), realization theory | MIT 6.241J, Stanford EE363 |
| [mini-controllability-observability](mini-controllability-observability/) | Kalman rank condition, controllability/observability Gramians, PBH tests, canonical forms, balanced realization | MIT 6.241J, MIT 2.151 |
| [mini-pole-placement-design](mini-pole-placement-design/) | Ackermann formula, Bass-Gura method, Sylvester equation, multi-input SVD/QR placement, robust eigenstructure assignment, minimum-gain design | MIT 6.241J, Stanford AA203 |
| [mini-state-observer-estimator](mini-state-observer-estimator/) | Luenberger observer, adaptive observer, disturbance observer (DOB), extended Kalman filter (EKF), joint state-parameter estimation | MIT 6.241J, MIT 16.30 |
| [mini-lq-optimal-regulator](mini-lq-optimal-regulator/) | Continuous/discrete LQR, algebraic Riccati equation (ARE/DARE), finite-horizon LQR, guaranteed robustness margins (Kalman 1964) | MIT 6.241J, Stanford AA203 |
| [mini-kalman-decomposition](mini-kalman-decomposition/) | Kalman's 4-subspace decomposition (CO/COb/CbO/CbOb), controller/observer canonical forms, modal decomposition, minimal realization extraction | MIT 6.241J, MIT 2.151 |
| [mini-transfer-function-matrix](mini-transfer-function-matrix/) | MIMO transfer function matrices, SS↔TF conversion, matrix fraction descriptions (MFD), Smith-McMillan form, coprime factorization, transmission zeros | MIT 6.241J, Stanford EE363 |
| [mini-linear-matrix-inequality](mini-linear-matrix-inequality/) | LMI formulation (F₀ + ΣxᵢFᵢ ≻ 0), Lyapunov stability LMIs, semidefinite programming (SDP), feasibility analysis, decay-rate constraints | MIT 6.241J, Stanford EE363 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with alignment to Kalman (1960), Chen (1999), Kailath (1980)
- **From-scratch implementations** — no existing control libraries; every algorithm built from linear algebra and optimization primitives

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-state-space-model
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-linear-system-theory/
├── mini-state-space-model/          # State-space representation, stability, discretization, Gramians
├── mini-controllability-observability/ # Kalman rank, Gramians, PBH tests, canonical forms
├── mini-pole-placement-design/      # Ackermann, Bass-Gura, multi-input placement, eigenstructure
├── mini-state-observer-estimator/   # Luenberger, adaptive, disturbance observers, EKF
├── mini-lq-optimal-regulator/       # LQR, Riccati equation, guaranteed robustness margins
├── mini-kalman-decomposition/       # 4-subspace decomposition, canonical forms, minimal realization
├── mini-transfer-function-matrix/   # MIMO TF, SS↔TF conversion, MFD, coprime factorization
└── mini-linear-matrix-inequality/   # LMI formulation, Lyapunov LMIs, SDP feasibility
```

## License

MIT
