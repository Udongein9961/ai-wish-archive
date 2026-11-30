import Std

set_option warningAsError true

namespace SixSpineOddFiveOuterArithmetic

theorem weightedFiveCount (a b c : Int) (ha : -1 ≤ a ∧ a ≤ 1)
    (hb : -1 ≤ b ∧ b ≤ 1) (hc : -1 ≤ c ∧ c ≤ 1)
    (h : (a+2*b+2*c)%8=0) : a+2*b+2*c=0 := by omega

theorem endpointDoubleFlip (x z w : Int) (hw : w ≠ 0)
    (hW : 4*z=7*w) (hQ : 2*x*(z-w)=-w) : False := by
  have hproduct : ((3*x+2)*w)=0 := by
    have hdir : 3*w=4*z-4*w := by omega
    calc
      (3*x+2)*w = x*(3*w)+2*w := by grind
      _ = x*(4*z-4*w)+2*w := by rw [hdir]
      _ = 2*(2*x*(z-w)+w) := by grind
      _ = 0 := by omega
  have := (Int.mul_eq_zero.mp hproduct).resolve_right hw
  omega

theorem evenOffset (v : Int) (hv : v%2=0) : v-1 ≠ 0 := by omega

#print axioms weightedFiveCount
#print axioms endpointDoubleFlip
#print axioms evenOffset

end SixSpineOddFiveOuterArithmetic
