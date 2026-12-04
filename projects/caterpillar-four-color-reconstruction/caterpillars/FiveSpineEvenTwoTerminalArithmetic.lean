import Lean

set_option warningAsError true

namespace FiveSpineEvenTwoTerminalArithmetic

theorem exponent_gap (a a' c d e A : Int)
    (hA : A = a+c+e) (ha : a'%12 = e%12)
    (hc : c%12 = 8) (hd : d%12 = 2) :
    (a+a'-A+d)%12 = 6 := by omega

theorem binomial_difference (A a a' d : Int) :
    ((A-a)*(A-a-1)+(d+a)*(d+a-1)) -
      ((A-a')*(A-a'-1)+(d+a')*(d+a'-1)) =
      -2*(a'-a)*(a+a'-A+d) := by grind

theorem six_leaf_budget (x g : Int)
    (hx : x%12 = 0) (hne : x ≠ 0) (hg : g%12 = 6) :
    432 < (36*x*g).natAbs := by
  have xLarge : 12 ≤ x.natAbs := by omega
  have gLarge : 6 ≤ g.natAbs := by omega
  have productLarge : 72 ≤ x.natAbs*g.natAbs := Nat.mul_le_mul xLarge gLarge
  have whole : 2592 ≤ 36*(x.natAbs*g.natAbs) :=
    Nat.mul_le_mul_left 36 productLarge
  rw [Int.natAbs_mul, Int.natAbs_mul]
  change 432 < 36*x.natAbs*g.natAbs
  rw [Nat.mul_assoc]
  omega

#print axioms exponent_gap
#print axioms binomial_difference
#print axioms six_leaf_budget

end FiveSpineEvenTwoTerminalArithmetic
