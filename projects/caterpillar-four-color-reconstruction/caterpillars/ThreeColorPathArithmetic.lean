import Lean

set_option warningAsError true

namespace ThreeColorPathArithmetic

/-- The two parity interpretations give different squared radii in the open path case. -/
theorem parity_radii (delta center tag : Int) (hDelta : delta ≠ 0) (hTag : center ≠ tag) :
    (center+delta-tag)^2 ≠ (delta-center+tag)^2 := by
  have hProduct : 4*delta*(center-tag) ≠ 0 :=
    Int.mul_ne_zero (Int.mul_ne_zero (by decide) hDelta) (by omega)
  have hDifference : (center+delta-tag)^2 - (delta-center+tag)^2 = 4*delta*(center-tag) := by
    grind
  intro h
  rw [h, Int.sub_self] at hDifference
  exact hProduct hDifference.symm

/-- The two symmetric representatives of a quotient edge lift to the required step. -/
theorem reflected_edge (delta a b tag : Int) (h : a+b = delta-tag) :
    (delta-b)-a = tag ∧ b-(delta-a) = -tag := by
  constructor <;> omega

theorem even_marker_pair_sum (delta left right tag : Int) (h : left+right = delta+tag) :
    (delta-left)+(delta-right) = delta-tag := by
  omega

theorem adjacent_kernel_difference (x left leftPrev right rightPrev : Int) :
    (left+2*x*leftPrev)*right-left*(right+2*x*rightPrev) =
      (-2*x)*(left*rightPrev-leftPrev*right) := by
  grind

#print axioms parity_radii
#print axioms reflected_edge
#print axioms even_marker_pair_sum
#print axioms adjacent_kernel_difference

end ThreeColorPathArithmetic
