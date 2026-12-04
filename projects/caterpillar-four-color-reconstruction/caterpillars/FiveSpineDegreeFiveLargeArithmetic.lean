import Std

set_option warningAsError true

namespace FiveSpineDegreeFiveLargeArithmetic

theorem injectiveDifferenceFortyTwo (x y : Int)
    (h : 42*x^2-56*x = 42*y^2-56*y) : x = y := by
  have hf : (x-y)*(42*(x+y)-56) = 0 := by grind
  rcases Int.mul_eq_zero.mp hf with hxy | hsum <;> omega

theorem injectiveDifferenceThirtySix (x y : Int)
    (h : 36*x^2-8*x = 36*y^2-8*y) : x = y := by
  have hf : (x-y)*(36*(x+y)-8) = 0 := by grind
  rcases Int.mul_eq_zero.mp hf with hxy | hsum <;> omega

theorem sixthCoefficientOrder (a c s : Int) (ha : 1 ≤ a)
    (hs : 3 ≤ s) (h : a+c=s) :
    c+18+(if a=1 then 1 else 0)+2*(if c=1 then 1 else 0) < s+22 ∧
      s+22 < 2*s+20 ∧ 2*s+20 < 2*s+24 := by
  split <;> split <;> omega

#print axioms injectiveDifferenceFortyTwo
#print axioms injectiveDifferenceThirtySix
#print axioms sixthCoefficientOrder

end FiveSpineDegreeFiveLargeArithmetic
