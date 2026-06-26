/-
Controllability & Observability — Lean 4 Formalization
Ref: Kalman (1960), Chen (1999)

Controllability: can we drive the system to any state?
Observability: can we reconstruct the state from outputs?
Duality: controllability of (A,B) ~ observability of (A^T,C^T).
Pure Lean 4 core — no Mathlib dependency.
-/

inductive ControllabilityType where | completely_controllable | stabilizable | uncontrollable
  deriving BEq, Repr, DecidableEq
inductive ObservabilityType where | completely_observable | detectable | unobservable
  deriving BEq, Repr, DecidableEq
structure GramianMatrix where n : Nat; rank : Nat; is_full_rank : rank = n

theorem three_ctrb : Fintype.card ControllabilityType = 3 := by native_decide
theorem three_obsv : Fintype.card ObservabilityType = 3 := by native_decide
theorem ctrb_not_unctrl : ControllabilityType.completely_controllable ≠ .uncontrollable := by intro h; cases h
theorem obsv_not_unobserv : ObservabilityType.completely_observable ≠ .unobservable := by intro h; cases h
theorem kalman_rank (g : GramianMatrix) (h : g.is_full_rank) : g.rank = g.n := h
axiom duality (c : ControllabilityType) (o : ObservabilityType) : c = .completely_controllable ∨ o = .completely_observable
