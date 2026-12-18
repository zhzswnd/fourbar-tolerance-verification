import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace FourBar.R12

/-- Work in axes along and normal to W. The resultant has prescribed length r. -/
theorem circle (s b r : ℝ) (hs : 0 ≤ s) (hr : 0 ≤ r) (hb : r < b) :
    (∃ x y : ℝ, x^2 + y^2 = r^2 ∧ (s + x)^2 + y^2 = b^2) ↔
    b - r ≤ s ∧ s ≤ b + r := by
  constructor
  · rintro ⟨x,y,h,k⟩
    have h₁ : x ≤ r := by nlinarith [sq_nonneg y]
    have h₂ : -r ≤ x := by nlinarith [sq_nonneg y]
    constructor
    · nlinarith [mul_le_mul_of_nonneg_left h₁ hs]
    · nlinarith [mul_le_mul_of_nonneg_left h₂ hs]
  · rintro ⟨ha,hc⟩
    have hpos : 0 < s := by linarith
    let x := (b^2-s^2-r^2)/(2*s)
    have hx : x*(2*s) = b^2-s^2-r^2 := div_mul_cancel₀ _ (by nlinarith)
    have lo : -r ≤ x := by
      apply le_of_mul_le_mul_right _ (show 0 < 2*s by linarith)
      nlinarith [mul_nonneg (show 0 ≤ b-s+r by linarith) (show 0 ≤ b+s-r by linarith)]
    have hi : x ≤ r := by
      apply le_of_mul_le_mul_right _ (show 0 < 2*s by linarith)
      nlinarith [mul_nonneg (show 0 ≤ s+r-b by linarith) (show 0 ≤ s+r+b by linarith)]
    have hy : 0 ≤ r^2-x^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr hi) (show 0 ≤ r+x by linarith)]
    refine ⟨x, Real.sqrt (r^2-x^2), ?_, ?_⟩ <;> rw [Real.sq_sqrt hy] <;> nlinarith

/-- The common direction used by all freely rotating offsets when r > 0. -/
theorem commonDirection (x y r : ℝ) (hr : 0 < r) (h : x^2+y^2=r^2) :
    (x/r)^2 + (y/r)^2 = 1 ∧ r*(x/r) = x ∧ r*(y/r) = y := by
  refine ⟨?_, ?_, ?_⟩
  · rw [div_pow, div_pow, ← add_div, h, div_self (by positivity)]
  · field_simp
  · field_simp

/-- Identities for the contact direction in S22. -/
theorem contact (a b k v n : ℝ) (h : a^2+b^2=n) (hv : k^2+v^2=n) (hn : 0 < n) :
    let x := (a*k-b*v)/n
    let y := (b*k+a*v)/n
    x^2+y^2=1 ∧ a*x+b*y=k := by
  dsimp
  constructor
  · rw [div_pow, div_pow, ← add_div]
    have p : (a*k-b*v)^2 + (b*k+a*v)^2 = n^2 := by
      rw [show (a*k-b*v)^2 + (b*k+a*v)^2 = (a^2+b^2)*(k^2+v^2) by ring,h,hv]
      ring
    rw [p,div_self (by positivity)]
  · field_simp
    nlinarith [congrArg (fun t : ℝ => t*k) h]

theorem contactResidual (x y b z a : ℝ) (h : x^2+y^2=1) :
    (b*y+(a-z)*x)^2+(-b*x+(a-z)*y)^2-b^2 = (z-a)^2 := by
  calc
    _ = (b^2+(z-a)^2)*(x^2+y^2)-b^2 := by ring
    _ = _ := by rw [h]; ring

#print axioms circle
#print axioms commonDirection
#print axioms contact
#print axioms contactResidual
end FourBar.R12
