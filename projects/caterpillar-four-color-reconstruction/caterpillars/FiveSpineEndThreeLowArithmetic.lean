import Lean

set_option warningAsError true

namespace FiveSpineEndThreeLowArithmetic

theorem remove_square_difference (w B y y' D eta : Int)
    (hV : 8*(36-6*w-B)+3*D-2*((4-w)*y'+w*y)=0)
    (hJ : D+2*(1-w)*y+2*(w-5)*y'+128-20*w-4*B+2*eta=0) :
    6*w+2*B+(2*w-3)*y+(11-2*w)*y'-3*eta-48=0 := by
  have h :
      8*(36-6*w-B)+3*D-2*((4-w)*y'+w*y)
      -3*(D+2*(1-w)*y+2*(w-5)*y'+128-20*w-4*B+2*eta)
      = 2*(6*w+2*B+(2*w-3)*y+(11-2*w)*y'-3*eta-48) := by
    grind
  omega

theorem four_even_same_direction (b k e : Int) (hb : 4 ≤ b)
    (hk : (k=2 ∧ e=6) ∨ (k=4 ∧ 9 ≤ e)) :
    2*b ≠ 6*k+12+6*(3-e) := by
  omega

theorem shifted_even_six_forces_twelve (w z : Int) (hw : 7 ≤ w)
    (h : (2*w-8)*(z-12)=0) : z=12 := by
  rcases Int.mul_eq_zero.mp h with h | h
  · omega
  · omega

theorem even_six_excluded (w : Int) (hw : 7 ≤ w) :
    168-42*w ≠ 0 := by
  omega

theorem center_six_edge_excluded (b y' : Int) (hb : 11 ≤ b) (hy : y' ≤ b-7) :
    3*y' ≠ 13*b-69 := by
  omega

theorem eighth_jet_budget (first second : Int)
    (hfirst : 9 ≤ first) (hsecond : 3 ≤ second) :
    3*(4+22) < 4*first*second := by
  have h1 := Int.mul_le_mul_of_nonneg_right hfirst (show 0 ≤ second by omega)
  rw [Int.mul_assoc]
  omega

#print axioms remove_square_difference
#print axioms four_even_same_direction
#print axioms shifted_even_six_forces_twelve
#print axioms even_six_excluded
#print axioms center_six_edge_excluded
#print axioms eighth_jet_budget

end FiveSpineEndThreeLowArithmetic
