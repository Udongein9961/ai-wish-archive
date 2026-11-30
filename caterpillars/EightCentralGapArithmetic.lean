import Lean

set_option warningAsError true

namespace EightCentralGapArithmetic

/-- The scaled perturbation estimate when one exponent is at least twelve. -/
theorem perturbation_budget (k : Nat) :
    1000 * (500*k+1000) < 531441 * (k+2) := by
  omega

theorem positive_edge (d : Int) (hd : 1 ≤ d) :
    81*(d+2) < 1000*(5184+4*d) := by
  omega

theorem near_side_negative_edge (d : Int) (hd : 1 ≤ d) (hd' : d ≤ 13) :
    9*(d+2) < 4000 := by
  omega

theorem far_side_negative_edge (d : Int) (hd : 14 ≤ d) :
    9*(d+2) < 1000*(44*d-576) := by
  omega

#print axioms perturbation_budget
#print axioms positive_edge
#print axioms near_side_negative_edge
#print axioms far_side_negative_edge

end EightCentralGapArithmetic
