import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/- Real scalar identities underlying the degree-six phase test.
   X=L*x, Y=L*y and (x,y) is the unit input. p=(h,k)+r u+s Ju.
   K is the nominal closure numerator and W/L the scalar part of the test.
   These lemmas certify algebra, not the phase enumeration or software. -/
namespace FourBar.Sextic
set_option maxHeartbeats 2000000

theorem projections (D A x y L h k r s : ℝ) (hc : x^2+y^2=1) :
    let X:=L*x
    let Y:=L*y
    let zx:=D*L-A*X
    let zy:=-A*Y
    let px:=h+r*x-s*y
    let py:=k+r*y+s*x
    px*zx+py*zy=h*zx+k*zy+r*(D*X-A*L)-s*D*Y ∧
    py*zx-px*zy=k*zx-h*zy+r*D*Y+s*(D*X-A*L) ∧
    L*(px^2+py^2)=L*(h^2+k^2+r^2+s^2)+2*r*(h*X+k*Y)+2*s*(k*X-h*Y) := by
  dsimp
  refine ⟨?_,?_,?_⟩
  · linear_combination -A*L*r*hc
  · linear_combination -A*L*s*hc
  · linear_combination L*(r^2+s^2)*hc

theorem diagonal (D A x y L : ℝ) (hc : x^2+y^2=1) :
    (D*L-A*(L*x))^2+(-A*(L*y))^2=L*((D^2+A^2)*L-2*D*A*(L*x)) := by
  linear_combination L^2*A^2*hc

theorem gram (px py zx zy L R : ℝ) (hz : zx^2+zy^2=L*R) :
    (px*zx+py*zy)^2+(py*zx-px*zy)^2=R*(L*(px^2+py^2)) := by
  linear_combination (px^2+py^2)*hz

theorem factor (C R L W K P Q N : ℝ) (hn : P^2+Q^2=R*N) :
    (2*C*R*W-K*P)^2-Q^2*(4*C^2*R*L-K^2)=
    R*(4*C^2*R*W^2-4*C*K*W*P+K^2*N-4*C^2*L*Q^2) := by
  linear_combination K^2*hn

#print axioms projections
#print axioms diagonal
#print axioms gram
#print axioms factor
end FourBar.Sextic

