import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp

namespace FourBar.R8

-- W=(x,y), u=(u,v), e=(i,j), T times the two partial derivatives.
theorem weighted_positive (x y u v i j d a b c T pd pc : ℝ)
    (hx : x = d-a*u+c*i) (hy : y = -a*v+c*j)
    (circle : x^2+y^2=b^2) (unit : u^2+v^2=1)
    (hd : T*pd=2*x) (hc : T*pc=2*(x*i+y*j))
    (ha : 0 < a) (hab : a < b) (ht : 0 < T) :
    0 < d*pd+c*pc := by
  have hb : 0 < b := by linarith
  have sq : (x*u+y*v)^2+(x*v-y*u)^2=b^2 := by
    linear_combination (u^2+v^2)*circle + b^2*unit
  have dot : -b ≤ x*u+y*v := by
    by_contra! h
    nlinarith [sq_nonneg (x*v-y*u), mul_pos (show 0 < -b-(x*u+y*v) by linarith)
      (show 0 < b-(x*u+y*v) by linarith)]
  have eq : T*(d*pd+c*pc) = 2*(b^2+a*(x*u+y*v)) := by
    linear_combination d*hd + c*hc - 2*x*hx - 2*y*hy + 2*circle
  have h : 0 < T*(d*pd+c*pc) := by
    rw [eq]
    nlinarith [mul_pos hb (sub_pos.mpr hab),mul_le_mul_of_nonneg_left dot ha.le]
  exact pos_of_mul_pos_right h ht.le

theorem exclude (d c pd pc : ℝ) (hd : 0 < d) (hc : 0 < c)
    (hw : 0 < d*pd+c*pc) : 0 < pd ∨ 0 < pc := by
  by_contra! h
  exact (not_lt.mpr (add_nonpos (mul_nonpos_of_nonneg_of_nonpos hd.le h.1)
    (mul_nonpos_of_nonneg_of_nonpos hc.le h.2))) hw

theorem nearest (l h x : ℝ) (hl : l ≤ x) (hu : x ≤ h) :
    (l-x)^2 ≤ ((h-l)/2)^2 ∨ (h-x)^2 ≤ ((h-l)/2)^2 := by
  rcases le_total (x-l) (h-x) with a|a
  · left
    nlinarith [mul_nonneg (sub_nonneg.mpr a) (sub_nonneg.mpr (hl.trans hu))]
  · right
    nlinarith [mul_nonneg (sub_nonneg.mpr a) (sub_nonneg.mpr (hl.trans hu))]

theorem shift (x y i j u b : ℝ) (hr : x^2+y^2=b^2)
    (hs : x*i+y*j=0) (hv : i^2+j^2=1) :
    (x+u*i)^2+(y+u*j)^2-b^2=u^2 := by
  linear_combination hr + 2*u*hs + u^2*hv

theorem transfer_floor (b L S cap : ℝ) (hb : L ≤ b)
    (hcap : S-b ≤ cap) :
    let t := b - max L (S-cap)
    0 ≤ t ∧ t ≤ b-L ∧ t ≤ cap-(S-b) ∧ b-t=max L (S-cap) := by
  dsimp
  have h : max L (S-cap) ≤ b := max_le hb (by linarith)
  have h1 := le_max_left L (S-cap)
  have h2 := le_max_right L (S-cap)
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

#print axioms weighted_positive
#print axioms exclude
#print axioms nearest
#print axioms shift
#print axioms transfer_floor
end FourBar.R8
