import Mathlib.Topology.Order.Real
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace FourBar.Switch
-- Midpoint residual with the common angle fixed, multiplied by four.
theorem midpoint (x y X Y b : ℝ) (p : x^2+y^2=b^2) (q : X^2+Y^2=b^2)
    (h : 4*b^2 ≤ (x+X)^2+(y+Y)^2) : x=X ∧ y=Y := by
  have hs : (x-X)^2+(y-Y)^2 ≤ 0 := by nlinarith
  constructor
  · nlinarith [sq_nonneg (y-Y)]
  · nlinarith [sq_nonneg (x-X)]

-- Distinct vertices of the same crank group cannot tie at a box minimum.
theorem same_group (d c x y : ℝ) (hy : 0 < y)
    (hx : d+c*x=0) (hv : c*y=0) : d=0 ∧ c=0 := by
  have h := (mul_eq_zero.mp hv).resolve_right hy.ne'
  subst c
  simp_all

-- A joint change in d and c at a tie would force both projections to vanish.
theorem both_free (x y u v b : ℝ) (hb : 0 < b) (hv : 0 < v)
    (p : x^2+y^2=b^2) (hd : x=0) (hc : x*u+y*v=0) : False := by
  subst x
  have z : y*v=0 := by linarith
  have h := (mul_eq_zero.mp z).resolve_right hv.ne'
  subst y
  nlinarith

-- Positive crank displacement forces an endpoint change of the same magnitude.
theorem parallel (a d x y : ℝ) (ha : 0<a) (h : x^2+y^2=1)
    (u : d=a*x) (v : a*y=0) : (x=1 ∧ d=a) ∨ (x= -1 ∧ d= -a) := by
  have h0 := (mul_eq_zero.mp v).resolve_left ha.ne'
  subst y
  have z : (x-1)*(x+1)=0 := by nlinarith
  rcases mul_eq_zero.mp z with h1|h1
  · left
    have hx : x=1 := by linarith
    simp [hx,u]
  · right
    have hx : x= -1 := by linarith
    simp [hx,u]

-- The tied high-crank vertex (d,c) is the same at both ends of the component.
-- A positive change of d or c is encoded by a strict inequality over its lower end.
theorem incompatible (d c dl cl a b : ℝ) (hd : 0 < d) (hc : 0 < c) (ha : 0 < a)
    (right : (dl < d ∧ c=cl) ∨ (c=cl ∧ d^2=b^2+(c+a)^2))
    (left : (d=dl ∧ c^2=b^2+(d+a)^2) ∨ (cl < c ∧ d=dl)) : False := by
  rcases right with ⟨r,s⟩|⟨r,s⟩ <;> rcases left with ⟨u,v⟩|⟨u,v⟩
  · linarith
  · linarith
  · nlinarith [sq_nonneg b, mul_pos hd ha, mul_pos hc ha]
  · linarith
-- f = minimum over all other vertices minus the chosen high-crank vertex angle.
-- The two implications are the geometry of a zero on either side of the vertical.
local instance : TopologicalSpace ℝ := Preorder.topology ℝ
local instance : OrderTopology ℝ := ⟨rfl⟩
theorem two_sided (f : ℝ → ℝ) (hf : Continuous f)
    (l m r : ℝ) (hl : l < m) (hr : m < r)
    (fl : f l < 0) (fm : 0 < f m) (fr : f r < 0)
    (d c dl cl a b : ℝ) (hd : 0 < d) (hc : 0 < c) (ha : 0 < a)
    (right : ∀ t ∈ Set.Ioo l m, f t=0 →
      (dl < d ∧ c=cl) ∨ (c=cl ∧ d^2=b^2+(c+a)^2))
    (left : ∀ t ∈ Set.Ioo m r, f t=0 →
      (d=dl ∧ c^2=b^2+(d+a)^2) ∨ (cl < c ∧ d=dl)) : False := by
  obtain ⟨x,hx,ex⟩ := intermediate_value_Ioo hl.le hf.continuousOn
    (show (0:ℝ) ∈ Set.Ioo (f l) (f m) from ⟨fl,fm⟩)
  obtain ⟨y,hy,ey⟩ := intermediate_value_Ioo' hr.le hf.continuousOn
    (show (0:ℝ) ∈ Set.Ioo (f r) (f m) from ⟨fr,fm⟩)
  exact incompatible d c dl cl a b hd hc ha (right x hx ex) (left y hy ey)
#print axioms two_sided
#print axioms midpoint
#print axioms same_group
#print axioms both_free
#print axioms parallel
#print axioms incompatible
end FourBar.Switch


