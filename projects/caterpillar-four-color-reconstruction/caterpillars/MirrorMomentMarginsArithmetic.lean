import Lean

set_option warningAsError true

namespace MirrorMomentMarginsArithmetic

theorem fourth_residual_multiplier (threeDistinct fourDistinct : Int) :
    12 * threeDistinct + 24 * fourDistinct =
      12 * (threeDistinct + 2 * fourDistinct) := by
  omega

theorem short_pair_convolution_multiplier (multiplicity : Int) :
    24 * 25 * multiplicity = 12 * (50 * multiplicity) := by
  omega

theorem equal_margin_rank_split (t a b l r : Int) :
    (2 * (t-a) - 1) * l + (2 * (t-b) - 1) * r =
      ((2*t-1) - (a+b)) * (l+r) - (a-b) * (l-r) := by
  grind

theorem boundary_coefficient_unit (d rank : Int) :
    (6*d*(2*rank-1)-19) % 3 = 2 := by
  have h : 6*d*(2*rank-1)-19 = 3*(2*d*(2*rank-1)-7)+2 := by grind
  omega

theorem boundary_rank_deeper (v j e : Int) (hv : j ≤ v) :
    e+j < e+1+v := by
  omega

theorem short_pair_contained (a b s h x y : Nat)
    (hs : y = x+s) (hbudget : h = a+b+s) (lexterior : x ≤ a) :
    y ≤ h := by
  omega

theorem unequal_margin_boundary_dominates (e U v : Int)
    (hv : 0 ≤ v) (hU : 0 ≤ U) (hcut : e-3*v ≤ U) :
    e-U-1 < 3*v ∧ e-U-1 < v+e := by
  omega

theorem equal_margin_boundary_dominates (e j m v : Int)
    (hval : j ≤ v) (hm : 0 ≤ m) (hcut : e+j-3*v ≤ m) :
    e+j-m-1 < 3*v ∧ e+j-m-1 < v+e := by
  omega

theorem homometric_unequal_margin_dominates (e U v : Int)
    (hv : 0 ≤ v) (hU : 1 ≤ U) :
    e-U-1 < e+3*v-1 ∧ e-U-1 < e+v := by
  omega

theorem homometric_equal_margin_dominates (e j m v : Int)
    (hj : 1 ≤ j) (hval : j ≤ v) (hm : 0 ≤ m) :
    e+j-m-1 < e+3*v-1 ∧ e+j-m-1 < e+v := by
  omega

theorem critical_margin_unique (e U a : Int)
    (htie : e-U-1 = a-1) : U = e-a := by
  omega

theorem critical_residue_multiplier :
    (-50 : Int) % 3 = 4 % 3 := by
  decide

#print axioms fourth_residual_multiplier
#print axioms short_pair_convolution_multiplier
#print axioms equal_margin_rank_split
#print axioms boundary_coefficient_unit
#print axioms boundary_rank_deeper
#print axioms short_pair_contained
#print axioms unequal_margin_boundary_dominates
#print axioms equal_margin_boundary_dominates
#print axioms homometric_unequal_margin_dominates
#print axioms homometric_equal_margin_dominates
#print axioms critical_margin_unique
#print axioms critical_residue_multiplier

end MirrorMomentMarginsArithmetic
