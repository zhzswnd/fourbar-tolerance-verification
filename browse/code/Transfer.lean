import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FourBar.Transfer
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

theorem clip (x h r : ℝ) (hh : 0 ≤ h) (hr : 0 ≤ r) (hx : |x| ≤ h+r) :
    ∃ z : ℝ, |z| ≤ h ∧ |x-z| ≤ r := by
  rw [abs_le] at hx
  by_cases hp : h < x
  · exact ⟨h, by rw [abs_of_nonneg hh], abs_le.mpr ⟨by linarith, by linarith⟩⟩
  by_cases hm : x < -h
  · exact ⟨-h, by rw [abs_neg, abs_of_nonneg hh], abs_le.mpr ⟨by linarith, by linarith⟩⟩
  exact ⟨x, abs_le.mpr ⟨by linarith,by linarith⟩, by simpa using hr⟩

theorem transfer (u v w base : V) (hu : ‖u‖=1) (hv : ‖v‖=1) (hw : ‖w‖=1)
    (d a c p q r B b : ℝ) (hd : 0 ≤ d) (ha : 0 ≤ a) (hc : 0 ≤ c)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hr : 0 ≤ r) (s : Bool)
    (old : ∀ x y z : ℝ, |x| ≤ d → |y| ≤ a → |z| ≤ c →
      if s then ‖base + x • u + y • v + z • w‖ ≤ B-b
      else B+b ≤ ‖base + x • u + y • v + z • w‖)
    (X Y Z : ℝ) (hx : |X| ≤ d+p) (hy : |Y| ≤ a+q) (hz : |Z| ≤ c+r) :
      if s then ‖base + X • u + Y • v + Z • w‖ ≤ B-(b-(p+q+r))
      else B+(b-(p+q+r)) ≤ ‖base + X • u + Y • v + Z • w‖ := by
  obtain ⟨x,h1,h2⟩ := clip X d p hd hp hx
  obtain ⟨y,h3,h4⟩ := clip Y a q ha hq hy
  obtain ⟨z,h5,h6⟩ := clip Z c r hc hr hz
  have ho := old x y z h1 h3 h5
  have hh := abs_norm_sub_norm_le (base + X • u + Y • v + Z • w)
    (base + x • u + y • v + z • w)
  rw [add_sub_add_comm, add_sub_add_comm, add_sub_add_comm, sub_self, zero_add,
      ← sub_smul, ← sub_smul, ← sub_smul] at hh
  have bound := hh.trans ((norm_add_le _ _).trans
      (add_le_add_right (norm_add_le _ _) _))
  simp only [norm_smul,Real.norm_eq_abs,hu,hv,hw,mul_one,abs_le] at bound
  cases s <;> simp at ho ⊢ <;> linarith

#print axioms clip
#print axioms transfer
end FourBar.Transfer

