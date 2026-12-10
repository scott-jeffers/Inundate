module

/-
Lean target 2 of the design spec (Section 10.2): a single step conserves mass exactly when the
nonlinear system is solved exactly.

The model is the continuity equation of spec Section 4.2 written on the graph of Section 3.1.
Volumes are a finite type `ι`; links are a finite type `κ`. Link `j` runs from `src j` to
`dst j`, and positive flow runs from `src` to `dst`, as in `inundate-hydraulics` (`step.rs`).
An end that is `none` is a fixed-head boundary: water there is not counted in the model's volume.

Each link carries one number for the step, `F j`: the volume per unit time that it moves. In
the scheme this is `θ Q_j^{n+1} + (1 − θ) Q_j^n`, after the explicit-outflow limiter, or a
structure's or pump's flow. Nothing is assumed about how it was computed. What the proof needs,
and all it needs, is that the same `F j` leaves `src j` and enters `dst j` (spec 4.2: the scaled
flux is used at both ends of the link). Each volume `i` also has a point source `P i`.

The arithmetic is that of any commutative ring, so the theorems hold over ℚ and ℝ. They are
about the scheme in exact arithmetic, not about floating point: in `f64` the sums round, and
the engine reports the step's rounding and solver error as `mass_error`.
-/
public import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Tactic.Ring

@[expose] public section

namespace Inundate

open Finset

variable {ι κ R : Type*} [Fintype ι] [Fintype κ] [DecidableEq ι] [CommRing R]

/-- A network: links between volumes or fixed-head boundaries (`none`). -/
structure Network (ι κ : Type*) where
  /-- The volume that link `j` starts at; positive flow leaves it. -/
  src : κ → Option ι
  /-- The volume that link `j` ends at; positive flow enters it. -/
  dst : κ → Option ι

variable (N : Network ι κ)

/-- `s_ij` of spec 4.2: +1 if link `j` enters volume `i`, −1 if it leaves it, and 0 if it does
neither (or does both, a link from a volume to itself). -/
def Network.sign (i : ι) (j : κ) : R :=
  (if N.dst j = some i then 1 else 0) - (if N.src j = some i then 1 else 0)

/-- Net inflow to volume `i` through the links, `Σ_j s_ij F_j`. -/
def Network.netInflow (F : κ → R) (i : ι) : R :=
  ∑ j, N.sign i j * F j

/-- What link `j` brings in from fixed-head boundaries: `F j` if it starts at one, `−F j` if it
ends at one (both, or neither: 0). -/
def Network.boundaryInflow (F : κ → R) (j : κ) : R :=
  (if N.src j = none then F j else 0) - (if N.dst j = none then F j else 0)

/-- Summing the indicator `dst j = some i` over the volumes counts 1 if the end is a volume and
0 if it is a boundary. -/
lemma sum_ite_some_eq (o : Option ι) :
    (∑ i : ι, (if o = some i then (1 : R) else 0)) = if o = none then 0 else 1 := by
  cases o with
  | none => simp
  | some k => simp

/-- The key identity: summed over every volume, each link's flux cancels between its two ends,
and only what crosses a boundary is left. -/
theorem sum_netInflow (F : κ → R) :
    ∑ i, N.netInflow F i = ∑ j, N.boundaryInflow F j := by
  unfold Network.netInflow
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp only [Network.sign, sub_mul, Finset.sum_sub_distrib, ← Finset.sum_mul,
    sum_ite_some_eq, Network.boundaryInflow]
  by_cases hs : N.src j = none <;> by_cases hd : N.dst j = none <;> simp [hs, hd]

/-- **Mass conservation of one step (spec 10.2, target 2).** If every volume satisfies the
continuity equation of spec 4.2 exactly,
`V_i(η_i^{n+1}) = V_i(η_i^n) + Δt (Σ_j s_ij F_j + P_i)`,
then the total volume changes by exactly `Δt` times the sources plus the boundary inflow. The
volume functions `V_i` and the levels are arbitrary: only their values enter. -/
theorem step_conserves_mass (V₀ V₁ P : ι → R) (F : κ → R) (Δt : R)
    (hcont : ∀ i, V₁ i = V₀ i + Δt * (N.netInflow F i + P i)) :
    ∑ i, V₁ i - ∑ i, V₀ i = Δt * (∑ i, P i + ∑ j, N.boundaryInflow F j) := by
  rw [← Finset.sum_sub_distrib, ← sum_netInflow N F, ← Finset.sum_add_distrib,
    Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [hcont i]
  ring

/-- **Solved to a tolerance.** If volume `i`'s continuity equation is met only up to a residual
`ρ i` (the nonlinear solve stopped early), the step's mass error is exactly the sum of the
residuals. So the mass error is bounded by the solver's tolerance, and no other part of the
scheme adds to it. -/
theorem mass_error_eq_sum_residuals (V₀ V₁ P ρ : ι → R) (F : κ → R) (Δt : R)
    (hcont : ∀ i, V₁ i = V₀ i + Δt * (N.netInflow F i + P i) + ρ i) :
    ∑ i, V₁ i - ∑ i, V₀ i - Δt * (∑ i, P i + ∑ j, N.boundaryInflow F j) = ∑ i, ρ i := by
  have h := step_conserves_mass N V₀ (fun i => V₁ i - ρ i) P F Δt
    (fun i => by simp only [hcont i]; ring)
  simp only [Finset.sum_sub_distrib] at h
  rw [← h]
  ring

/-- A closed network (no link touches a boundary) with no sources keeps its volume exactly. -/
theorem closed_network_conserves_volume (V₀ V₁ : ι → R) (F : κ → R) (Δt : R)
    (hclosed : ∀ j, N.src j ≠ none ∧ N.dst j ≠ none)
    (hcont : ∀ i, V₁ i = V₀ i + Δt * N.netInflow F i) :
    ∑ i, V₁ i = ∑ i, V₀ i := by
  have h := step_conserves_mass N V₀ V₁ 0 F Δt (fun i => by simp [hcont i])
  have hb : ∀ j, N.boundaryInflow F j = 0 := fun j => by
    simp [Network.boundaryInflow, (hclosed j).1, (hclosed j).2]
  simp only [hb, Pi.zero_apply, Finset.sum_const_zero, add_zero, mul_zero] at h
  exact sub_eq_zero.mp h

end Inundate

end
