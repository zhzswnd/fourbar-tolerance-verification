import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

namespace FourBar.R12

/-- Localization in Proposition 6. The Taylor bounds and equality on the
neighborhood are supplied by the smoothness and sign argument in the paper. -/
theorem localize {P : Type*} (U : Set P) (p : P) (L F V : P → ℝ)
    (t C gap : ℝ) (hp : p ∈ U) (ht : 0 < t) (small : 2 * C * t < gap)
    (separated : ∀ i, i ∉ U → L i ≤ L p - gap)
    (lower : t * L p - C * t^2 ≤ F p)
    (upper : ∀ i, F i ≤ t * L i + C * t^2)
    (exactOn : ∀ i, i ∈ U → F i = V i)
    (i : P) (peak : ∀ j, F j ≤ F i) :
    i ∈ U ∧ F i = V i := by
  have hin : i ∈ U := by
    by_contra h
    have sep := mul_le_mul_of_nonneg_left (separated i h) ht.le
    have gap' := mul_lt_mul_of_pos_left small ht
    have link := exactOn p hp
    nlinarith [peak p, upper i]
  exact ⟨hin, exactOn i hin⟩

#print axioms localize
end FourBar.R12
