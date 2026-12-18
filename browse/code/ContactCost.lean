import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

namespace FourBar.R7
set_option maxHeartbeats 1200000
-- A perpendicular perturbation contributes no linear term.
theorem residual (x y m n i j u v b B : ℝ)
    (hw : x^2+y^2=b^2) (free : x*i+y*j=0) :
    (x+m+i+u)^2+(y+n+j+v)^2-B^2 =
      b^2-B^2 + 2*(x*m+y*n) + (m+i)^2+(n+j)^2 +
      2*((x+m+i)*u+(y+n+j)*v)+u^2+v^2 := by
  linear_combination hw + 2 * free
-- Inverse construction of unit vectors by a dot product and signed cross product.
theorem inverse (x y a b k s : ℝ) (h : a^2+b^2=1)
    (hk : x*a+y*b=k) (hs : x*b-y*a=s) :
    (x^2+y^2)*a=k*x-s*y ∧ (x^2+y^2)*b=k*y+s*x ∧
    k^2+s^2=x^2+y^2 := by
  subst k; subst s
  refine ⟨by ring,by ring,?_⟩
  linear_combination (x^2+y^2)*h
theorem compare (M V γ : ℝ) (h : V ≤ M) (w : γ ≤ V)
    (bound : M ≤ V ∨ M ≤ γ) : M = V := by
  rcases bound with h'|h' <;> linarith
-- x = norm W(h), r = norm W(p), w = W(p) dot y
theorem necessary (x r w y Q B p d : ℝ) (hr : 0 < r)
    (cap : y ≤ 3*Q) (h : x^2 = r^2 - 2*w + y)
    (feasible : B+p+d ≤ x) :
    w/r + d ≤ r-B-p + 3*Q/(2*r) := by
  have s := sq_nonneg (x-r)
  have q := mul_le_mul_of_nonneg_left feasible hr.le
  have strong : 2*r*(w/r + d) ≤ 2*r*(r-B-p+3*Q/(2*r)) := by
    have z : 2*r*(w/r) = 2*w := by field_simp; ring
    have z' : 2*r*(3*Q/(2*r)) = 3*Q := by field_simp
    rw [mul_add, mul_add, z, z']
    nlinarith
  apply le_of_not_gt
  intro hh
  exact not_lt.mpr strong (mul_lt_mul_of_pos_left hh (by positivity))
theorem curvature (p h H : ℝ) (hp : 0 < p) (hh : 0 < h) (cap : h ≤ H) :
    1/p-(h-p)/p^2+(h-p)^2/(p^2*H) ≤ 1/h := by
  have hH : 0 < H := lt_of_lt_of_le hh cap
  have a := mul_nonneg (sq_nonneg (h-p)) (sub_nonneg.mpr cap)
  have eq : 1/h-(1/p-(h-p)/p^2+(h-p)^2/(p^2*H)) = ((h-p)^2*(H-h))/(h*p^2*H) := by field_simp; ring
  apply sub_nonneg.mp
  rw [eq]
  exact div_nonneg a (by positivity)
theorem penalty (l q d : ℝ) (hq : 0 < q) :
    -(l^2/(4*q)) ≤ l*d+q*d^2 := by
  rw [← neg_div, div_le_iff₀ (by positivity : 0 < 4*q)]
  nlinarith [sq_nonneg (l+2*q*d)]
#print axioms residual
#print axioms inverse
#print axioms compare
#print axioms necessary
#print axioms curvature
#print axioms penalty
end FourBar.R7



