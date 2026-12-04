import Std

set_option warningAsError true

namespace FiveSpineLowDegreeArithmetic

theorem weightThreeZeroPositions (i j : Int) (hi : 2 ≤ i)
    (hgap : i + 2 ≤ j) (hj : j ≤ 4) : i = 2 ∧ j = 4 := by
  omega

theorem directionalSquare (x d t : Int) :
    (x + t*d)^2 - x^2 = t*d*(2*x + t*d) := by
  grind

theorem directionalBilinear (x y d e t : Int) :
    2*((x + t*d)*(y + t*e) - x*y) =
      t*(d*(2*y + t*e) + e*(2*x + t*d)) := by
  grind

theorem varianceElimination (total c squareSum x : Int)
    (hx : x^2 = 2*squareSum - total^2 + 2*total*c - 3*c^2) :
    104*c^2 + (96-64*total)*c + 40*x^2 =
      16*c*(total+6-c) + 80*squareSum - 40*total^2 := by
  grind

theorem complementaryCenterProduct (total c d : Int) (h : c+d = total+6) :
    d*(total-d)-c*(total-c) = -6*(d-c) := by
  have ht : total-c-d = -6 := by omega
  calc
    d*(total-d)-c*(total-c) = (d-c)*(total-c-d) := by grind
    _ = -6*(d-c) := by rw [ht]; grind

theorem phaseAsymmetry (a b numerator denominator : Int)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hden : 0 < denominator) (hR : numerator < denominator)
    (h : (denominator-numerator)*(3*a+3*b+21) = -23*denominator) : False := by
  have hnonneg : 0 ≤ (denominator-numerator)*(3*a+3*b+21) :=
    Int.mul_nonneg (by omega) (by omega)
  rw [h] at hnonneg
  omega

#print axioms weightThreeZeroPositions
#print axioms directionalSquare
#print axioms directionalBilinear
#print axioms varianceElimination
#print axioms complementaryCenterProduct
#print axioms phaseAsymmetry

end FiveSpineLowDegreeArithmetic
