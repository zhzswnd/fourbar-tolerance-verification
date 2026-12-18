import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace FourBar.R10
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem radial (w : E) (b r : ℝ) (hr : 0 ≤ r) (hb : r < b) :
    (∃ δ : E, ‖δ‖ ≤ r ∧ ‖w + δ‖ = b) ↔ b - r ≤ ‖w‖ ∧ ‖w‖ ≤ b + r := by
  constructor
  · rintro ⟨δ, hd, he⟩
    have h := norm_sub_le (w + δ) δ
    rw [add_sub_cancel_right] at h
    constructor <;> linarith [norm_add_le w δ]
  · rintro ⟨hl, hu⟩
    have hw : 0 < ‖w‖ := by linarith
    have hp : 0 < b := by linarith
    refine ⟨(b / ‖w‖ - 1) • w, ?_, ?_⟩
    · rw [norm_smul, Real.norm_eq_abs]
      have h : |b / ‖w‖ - 1| * ‖w‖ = |b - ‖w‖| := by
        conv => lhs; rhs; rw [← abs_of_pos hw]
        rw [← abs_mul, sub_mul, div_mul_cancel₀ _ hw.ne', one_mul]
      rw [h, abs_le]
      constructor <;> linarith
    · rw [sub_smul, one_smul, add_sub_cancel, norm_smul, Real.norm_eq_abs,
          abs_of_pos (div_pos hp hw), div_mul_cancel₀ _ hw.ne']

theorem expanded (w : E) (l u r : ℝ) (hr : 0 ≤ r) (hl : r < l) (hu : l ≤ u) :
    (∃ b : ℝ, l ≤ b ∧ b ≤ u ∧ ∃ δ : E, ‖δ‖ ≤ r ∧ ‖w + δ‖ = b) ↔
    l - r ≤ ‖w‖ ∧ ‖w‖ ≤ u + r := by
  constructor
  · rintro ⟨b, h, k, p⟩
    obtain ⟨a,c⟩ := (radial w b r hr (hl.trans_le h)).mp p
    constructor <;> linarith
  · rintro ⟨a,c⟩
    refine ⟨max l (‖w‖ - r), le_max_left _ _, max_le hu (by linarith),
      (radial w _ r hr (hl.trans_le (le_max_left _ _))).mpr ?_⟩
    constructor
    · apply sub_le_iff_le_add.mpr
      exact max_le (by linarith) (by linarith)
    · linarith [le_max_right l (‖w‖ - r)]

theorem simplex (u v w : E) (x y z R : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (hs : x+y+z=1) (a : ‖u‖ < R) (b : ‖v‖ < R) (c : ‖w‖ < R) :
    ‖x • u + y • v + z • w‖ < R := by
  have h := (norm_add_le (x • u + y • v) (z • w)).trans
    (add_le_add_right (norm_add_le (x • u) (y • v)) _)
  rw [norm_smul, norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_eq_abs,
      abs_of_nonneg hx, abs_of_nonneg hy, abs_of_nonneg hz] at h
  let M := max (max ‖u‖ ‖v‖) ‖w‖
  have hm : M < R := max_lt (max_lt a b) c
  have hu : ‖u‖ ≤ M := (le_max_left _ _).trans (le_max_left _ _)
  have hv : ‖v‖ ≤ M := (le_max_right _ _).trans (le_max_left _ _)
  have hw : ‖w‖ ≤ M := le_max_right _ _
  nlinarith [mul_le_mul_of_nonneg_left hu hx, mul_le_mul_of_nonneg_left hv hy,
    mul_le_mul_of_nonneg_left hw hz, congrArg (fun t : ℝ => t*M) hs]

#print axioms radial
#print axioms expanded
#print axioms simplex
end FourBar.R10

