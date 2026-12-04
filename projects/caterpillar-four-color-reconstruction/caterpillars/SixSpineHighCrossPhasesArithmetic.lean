import Lean

set_option warningAsError true

namespace SixSpineHighCrossPhasesArithmetic

def unitPeriod (p : Nat) : Bool :=
  (List.range p).all fun x => x == 0 || x ^ (p-1) % p == 1

theorem fieldPeriods : ([37,61,73,97].all unitPeriod) = true := by decide +kernel

theorem cubePair (a b k : Int) (hk : a+b=k) :
    2*(a^3+b^3)=3*k*(a^2+b^2)-k^3 := by
  subst k
  grind

theorem positiveShiftSquare (x n : Int) :
    (x+12*n)^2 % 24 = x^2 % 24 := by
  have h : (x+12*n)^2 = x^2 + 24*(x*n+6*n^2) := by grind
  rw [h,Int.add_emod]
  simp

theorem fullParameterPeriod (a b k m : Int) :
    (a + b*k + m*b) % m = (a+b*k) % m := by
  rw [Int.add_emod]
  simp

#print axioms fieldPeriods
#print axioms cubePair
#print axioms positiveShiftSquare
#print axioms fullParameterPeriod

end SixSpineHighCrossPhasesArithmetic
