import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Analysis.Normed.Module.Basic

namespace FourBar.Window

theorem allowance (a v m : ℝ) (hm : m < v) (ha : m < a) :
    ∃ g : ℝ, 0 < g ∧ a-v < g ∧ g < a-m := by
  have h : max 0 (a-v) < a-m := max_lt (by linarith) (by linarith)
  obtain ⟨g,l,r⟩ := exists_between h
  exact ⟨g,lt_of_le_of_lt (le_max_left _ _) l,lt_of_le_of_lt (le_max_right _ _) l,r⟩

theorem persistent {f g : ℝ → ℝ} {t : ℝ} (hf : ContinuousAt f t)
    (hg : ContinuousAt g t) (a : f t < 0) (b : 0 < g t) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x : ℝ, |x-t| ≤ ε → f x < 0 ∧ 0 < g x := by
  have p := (hf.eventually (gt_mem_nhds a)).and (hg.eventually (lt_mem_nhds b))
  obtain ⟨r,hr,h⟩ := Metric.eventually_nhds_iff.mp p
  exact ⟨r/2,by linarith,fun x hx => h (by rw [Real.dist_eq];linarith)⟩

theorem local_signs (X K : ℝ) (h : K+X > 0) (j : K-X < 0) :
    |K| < X ∧ 0 < X^2-K^2 := by
  have w : 0 < (X+K)*(X-K) := mul_pos (by linarith) (by linarith)
  exact ⟨abs_lt.mpr ⟨by linarith,by linarith⟩, by nlinarith⟩

#print axioms allowance
#print axioms persistent
#print axioms local_signs
end FourBar.Window

