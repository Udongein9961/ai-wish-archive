import Lean

set_option warningAsError true

namespace FiveSpineMultipleThreesArithmetic

def ind (p : Prop) [Decidable p] : Int := if p then 1 else 0

def centerVariance (A B c : Int) : Int :=
  104*(c-3)^2-(64*(A-9)+24*(B-6))*(c-3)

theorem center_variance_shift (A B c r : Int) :
    centerVariance A B (c+r) - centerVariance A B c =
      r*(208*c+104*r-48-64*A-24*(B-6)) := by
  simp only [centerVariance]
  grind

theorem opposite_large (u y I J K : Int) (hu : 10 ≤ u) (hy : y ≤ -1)
    (hi : I ≤ 1) (hj : 0 ≤ J) (hk : 0 ≤ K) :
    y*(u*u-9*u-4) ≠ 6*(u*u+5*u+9)-24*I+12*J+12*K := by
  have h := Int.mul_le_mul_of_nonneg_right (show 1 ≤ u-9 by omega) (show 0 ≤ u by omega)
  have low : 0 ≤ u*u-9*u-4 := by
    simp only [Int.one_mul] at h
    have ident : (u-9)*u = u*u-9*u := by grind
    omega
  have p := Int.mul_nonpos_of_nonpos_of_nonneg (show y ≤ 0 by omega) low
  have square := Int.mul_nonneg (show 0 ≤ u by omega) (show 0 ≤ u by omega)
  omega

theorem opposite_small (u c y : Int) (hlo : 2 ≤ u) (hhi : u ≤ 9)
    (hy : y ≤ -1) (hV : 6*c = 6*u+30-y*(u+2)) :
    y*(u*u-9*u-4) ≠ 6*(u*u+5*u+9)-24*ind (c=7)+12*ind (u=2)+12*ind (y = -1) := by
  intro he
  by_cases hc7 : c = 7 <;> by_cases hy1 : y = -1
  all_goals
    have h : u=2 ∨ u=3 ∨ u=4 ∨ u=5 ∨ u=6 ∨ u=7 ∨ u=8 ∨ u=9 := by omega
    rcases h with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
    all_goals simp [ind,hc7,hy1] at he
    all_goals omega

theorem central_four_candidates (u y : Int) (hu : 4 ≤ u) (hy : y ≤ -1)
    (h : (u-2)*(y+6) = 6) :
    (u=4 ∧ y= -3) ∨ (u=5 ∧ y= -4) ∨ (u=8 ∧ y= -5) := by
  have hp : 0 < y+6 := by
    by_cases hy6 : 0 < y+6
    · exact hy6
    · have := Int.mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ u-2 by omega) (show y+6 ≤ 0 by omega)
      omega
  have hb := Int.mul_le_mul_of_nonneg_left (show 1 ≤ y+6 by omega) (show 0 ≤ u-2 by omega)
  simp only [Int.mul_one] at hb
  have ht : u=4 ∨ u=5 ∨ u=6 ∨ u=7 ∨ u=8 := by omega
  rcases ht with rfl | rfl | rfl | rfl | rfl <;> omega

theorem remove_even_squares (c S r square extra : Int)
    (h : r*(144*c+104*r-48-64*S)+40*square = 0) :
    5*(8*c*r+4*r*r+r+3*square-(c+S+18)*r+2*extra) =
      r*(19*(S-c-r)-67)+10*extra := by
  have t : 8*(5*(8*c*r+4*r*r+r+3*square-(c+S+18)*r+2*extra) -
      (r*(19*(S-c-r)-67)+10*extra)) = 3*(r*(144*c+104*r-48-64*S)+40*square) := by
    grind
  omega

theorem even_four_shift (r Z D : Int) (hr : r=2 ∨ r=4) (hd : -8 ≤ D ∧ D ≤ 8)
    (h : r*(19*Z-67)+10*D = 0) : Z=3 ∧ D=r := by
  rcases hr with rfl | rfl <;> omega

theorem central_four_positive (r Z D : Int) (hr : 2 ≤ r) (hZ : 4 ≤ Z) (hD : -4 ≤ D) :
    0 < r*(19*Z-67)+80+10*D := by
  have p := Int.mul_nonneg (show 0 ≤ r by omega) (show 0 ≤ 19*Z-67 by omega)
  omega

#print axioms center_variance_shift
#print axioms opposite_large
#print axioms opposite_small
#print axioms central_four_candidates
#print axioms remove_even_squares
#print axioms even_four_shift
#print axioms central_four_positive

end FiveSpineMultipleThreesArithmetic
