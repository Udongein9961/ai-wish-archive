import Lean

set_option warningAsError true

namespace SixSpineHighSamePhasesArithmetic

theorem squareDifference (a b u d m : Int) :
    (a*(u+m*d)^2+b*(u+m*d)) - (a*u^2+b*u) =
      m*((2*a*u+b)*d+m*a*d^2) := by grind

theorem productDifference (a b d e m : Int) :
    (a+m*d)*(b+m*e)-a*b = m*(d*b+e*a+m*d*e) := by grind

theorem polarSquare (a b d m : Int) (h : b=a+m*d) :
    b^2-a^2=m*d*(a+b) := by
  subst b
  grind

theorem evenDirectionFactor (s h : Int) (hs : s%2=0) :
    (-75*s+56*h-179)%2=1 := by omega

#print axioms squareDifference
#print axioms productDifference
#print axioms polarSquare
#print axioms evenDirectionFactor

end SixSpineHighSamePhasesArithmetic
