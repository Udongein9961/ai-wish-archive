import Lean

set_option warningAsError true

namespace MarkedMarginsArithmetic

private def twiceLog (a c s : Int) : Int := -2*a*c - 4*(a-1)*s

theorem toggle_projection (a : Int) :
    twiceLog a 0 1 - twiceLog a 1 (-1) + twiceLog a 2 1 - twiceLog a 3 (-1) =
      4*(4-3*a) := by
  unfold twiceLog
  grind

theorem margin_two_leading_coefficient (d i : Int) :
    (2*(6*d*(2*i-1)-19)) % 3 = 1 := by
  have hzero : (2*(6*d*(2*i-1)-19)) = 3*(4*d*(2*i-1)-13)+1 := by grind
  omega

theorem small_margin_unique (l r l' r' : Nat)
    (hsum : l+r = l'+r') (hl : l ≤ 1) (hr : r ≤ 1) (hl' : l' ≤ 1) (hr' : r' ≤ 1) :
    (l=l' ∧ r=r') ∨ (l=r' ∧ r=l') := by
  omega

theorem long_margin_dominates (H U V last : Nat)
    (hU : H ≤ U) (hDiff : V+H ≤ U+2) (hLast : 2 ≤ last) :
    V+H < U+1+last ∧ H+2 < U+1+last := by
  omega

theorem homometric_margin_dominates (d U V : Nat) (hU : 2 ≤ U) (hUV : V < U) :
    V+1+d < U+1+d ∧ d+2 < U+1+d := by
  omega

theorem guard_padding (H M L R hleft hright : Nat)
    (hsum : hleft+hright = H) (hleft' : hleft+L ≤ M) (hright' : hright+R ≤ M) :
    H+L+R ≤ 2*M := by
  omega

#print axioms toggle_projection
#print axioms margin_two_leading_coefficient
#print axioms small_margin_unique
#print axioms long_margin_dominates
#print axioms homometric_margin_dominates
#print axioms guard_padding

end MarkedMarginsArithmetic
