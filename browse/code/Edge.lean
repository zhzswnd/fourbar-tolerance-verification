import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace FourBar.Edge

theorem contact (p q x y a b : ℝ) (norm : p^2+q^2=b^2)
    (dir : x^2+y^2=1) (orth : p*x+q*y=0) :
    (p-a*x)^2+(q-a*y)^2=b^2+a^2 := by
  linear_combination norm+a^2*dir-2*a*orth

theorem shift (p q x y a b r : ℝ) (norm : p^2+q^2=b^2)
    (dir : x^2+y^2=1) (orth : p*x+q*y=0) :
    (p+(r-a)*x)^2+(q+(r-a)*y)^2-b^2=(r-a)^2 := by
  linear_combination norm+(r-a)^2*dir+2*(r-a)*orth

theorem nearest (m h a : ℝ) (lo : m-h ≤ a) (hi : a ≤ m+h) :
    (m-h-a)^2 ≤ h^2 ∨ (m+h-a)^2 ≤ h^2 := by
  rcases le_total a m with h1|h2
  · left
    nlinarith [mul_nonneg (sub_nonneg.mpr h1) (show 0 ≤ 2*h+a-m by linarith)]
  · right
    nlinarith [mul_nonneg (sub_nonneg.mpr h2) (show 0 ≤ 2*h+m-a by linarith)]

theorem necessary (l u a b y z : ℝ) (pos : 0 < l) (lo : l < a) (hi : a < u)
    (ll : (y-z)^2 ≤ b^2+a^2) (uu : b^2+a^2 ≤ (y+z)^2) :
    (y-z)^2 < b^2+u^2 ∧ b^2+l^2 < (y+z)^2 := by
  constructor <;> nlinarith

#print axioms contact
#print axioms shift
#print axioms nearest
#print axioms necessary
end FourBar.Edge
