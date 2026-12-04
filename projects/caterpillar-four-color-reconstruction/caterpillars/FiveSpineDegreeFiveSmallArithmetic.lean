import Std

set_option warningAsError true

namespace FiveSpineDegreeFiveSmallArithmetic

theorem sumAndSquares (u v x y : Int)
    (hs : u+v = x+y) (hq : u^2+v^2 = x^2+y^2) :
    (u=x ∧ v=y) ∨ (u=y ∧ v=x) := by
  have hp : (u-x)*(u-y) = 0 := by grind
  rcases Int.mul_eq_zero.mp hp with h | h
  · left
    omega
  · right
    omega

theorem eighthCoefficientDifference (a b A d : Int) :
    (b^2-(A-d+2)*b)-(a^2-(A-d+2)*a) = (b-a)*(b+a-A+d-2) := by
  grind

theorem conflictingComplements (a b A d : Int)
    (h : a+b = A-d) (h' : a+b = A-d+2) : False := by
  omega

theorem farEndpointIndicator (a b m k : Int) (h : b-a = 6*k) :
    (b-a)*m ≠ 2 ∧ (b-a)*m ≠ -2 := by
  have hp : (b-a)*m = 6*(k*m) := by rw [h]; grind
  rw [hp]
  omega

theorem extremeSquareDifference (c e : Int) :
    (c+e-5)^2+25-c^2-e^2 = 2*(c-5)*(e-5) := by
  grind

theorem extremeIndicatorSeparates (c e : Int) (hc : 5 ≤ c) (he : 5 ≤ e) :
    (c+e-5)^2+25+2 > c^2+e^2 := by
  have hp : 0 ≤ 2*(c-5)*(e-5) := Int.mul_nonneg (by omega) (by omega)
  have h := extremeSquareDifference c e
  omega

theorem exceptionNotDivisible (k : Int) : 24*k ≠ 9 := by
  omega

#print axioms sumAndSquares
#print axioms eighthCoefficientDifference
#print axioms conflictingComplements
#print axioms farEndpointIndicator
#print axioms extremeSquareDifference
#print axioms extremeIndicatorSeparates
#print axioms exceptionNotDivisible

end FiveSpineDegreeFiveSmallArithmetic
