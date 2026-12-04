import Lean

set_option warningAsError true

namespace NegativeThreeInversionArithmetic

theorem sum_difference_squares (x y : Int) : (x+y)^2 - (x-y)^2 = 4*x*y := by
  grind

theorem square_update (Q C O c o Z : Int) :
    4*Q-(C+c*Z)^2+(O+o*Z)^2 =
      4*Q-C^2+O^2-Z*(2*c*C-2*o*O+(c^2-o^2)*Z) := by
  grind

theorem unique_count_residue (c o C O Z : Int) :
    (2*c*(2+3*C)-2*o*(3*O)+(c^2-o^2)*(3*Z)) % 3 = c % 3 := by
  have h : 2*c*(2+3*C)-2*o*(3*O)+(c^2-o^2)*(3*Z) =
      c+3*(c+2*c*C-2*o*O+(c^2-o^2)*Z) := by grind
  omega

theorem leading_difference_unit (a b : Int) (ha : 0 ≤ a) (ha' : a ≤ 2)
    (hb : 0 ≤ b) (hb' : b ≤ 2) (h : a ≠ b) : (a-b) % 3 ≠ 0 := by
  omega

theorem midpoint_exclusion (H first second flip : Nat)
    (candidate : second ≤ flip) (deep : H/2 ≤ first+second) :
    ¬ first+flip < H/2 := by
  omega

#print axioms sum_difference_squares
#print axioms square_update
#print axioms unique_count_residue
#print axioms leading_difference_unit
#print axioms midpoint_exclusion

end NegativeThreeInversionArithmetic
