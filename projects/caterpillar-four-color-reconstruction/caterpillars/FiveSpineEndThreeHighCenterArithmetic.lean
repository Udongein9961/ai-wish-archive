import Lean

set_option warningAsError true

namespace FiveSpineEndThreeHighCenterArithmetic

theorem near_side_excluded (m c k s extra : Int)
    (hm : 3 ≤ m) (hk : 1 ≤ k) (hs : 1 ≤ s) (he : -4 ≤ extra)
    (hq : 3*c = 2*m+7+2*k*s-2*(m-2)*k-extra)
    (hv : 3*c = 3*m+8+3*k*s-(m-1)*k) : False := by
  have identity : 2*m+7+2*k*s-2*(m-2)*k-extra - (3*m+8+3*k*s-(m-1)*k) =
      -m-1-k*s-(m-3)*k-extra := by grind
  have positive := Int.mul_pos (show 0 < k by omega) (show 0 < s by omega)
  have nonnegative := Int.mul_nonneg (show 0 ≤ m-3 by omega) (show 0 ≤ k by omega)
  rw [← hq, ← hv] at identity
  omega

theorem far_side_elimination (m c k s extra : Int)
    (hq : 3*c = 2*m+7+2*(k+s)+2*k*s+2*(m-2)*k-extra)
    (hv : 3*c = 3*m+8+(k+s)+3*k*s+(m-1)*k) :
    (k-1)*(m-s-2) = 3+extra := by
  have identity : 2*m+7+2*(k+s)+2*k*s+2*(m-2)*k-extra -
      (3*m+8+(k+s)+3*k*s+(m-1)*k) = (k-1)*(m-s-2)-3-extra := by grind
  rw [← hq, ← hv] at identity
  omega

theorem low_endpoint_excluded (k s extra : Int)
    (hk : 1 ≤ k) (hs : 1 ≤ s) (he : -2 ≤ extra)
    (h : (k-1)*(3-s-2) = 3+extra) : False := by
  have hle := Int.mul_le_mul_of_nonneg_left (show 3-s-2 ≤ 0 by omega)
    (show 0 ≤ k-1 by omega)
  omega

theorem low_center_excluded (m k s : Int) (hm : 4 ≤ m) (hk : 1 ≤ k) (hs : 1 ≤ s)
    (h : 15 = 3*m+8+(k+s)+3*k*s+(m-1)*k) : False := by
  have p := Int.mul_pos (show 0 < k by omega) (show 0 < s by omega)
  have pp := Int.mul_nonneg (show 0 ≤ m-1 by omega) (show 0 ≤ k by omega)
  have identity : 3*k*s = 3*(k*s) := by grind
  rw [identity] at h
  omega

theorem factor_four (k m : Int) (hk : 2 ≤ k) (hm : 4 ≤ m)
    (h : (k-1)*(m-3) = 4) :
    (k = 2 ∧ m = 7) ∨ (k = 3 ∧ m = 5) ∨ (k = 5 ∧ m = 4) := by
  have boundK := Int.mul_le_mul_of_nonneg_left (show 1 ≤ m-3 by omega) (show 0 ≤ k-1 by omega)
  have boundM := Int.mul_le_mul_of_nonneg_right (show 1 ≤ k-1 by omega) (show 0 ≤ m-3 by omega)
  rw [h] at boundK boundM
  obtain h2 | h3 | h4 | h5 : k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 := by omega
  all_goals subst k <;> omega

theorem factor_three (k t : Int) (hk : 2 ≤ k) (h : (k-1)*t = 3) :
    (k = 2 ∧ t = 3) ∨ (k = 4 ∧ t = 1) := by
  have ht : 1 ≤ t := by
    by_cases p : t ≤ 0
    · have hle := Int.mul_le_mul_of_nonneg_left p (show 0 ≤ k-1 by omega)
      omega
    · omega
  have boundK := Int.mul_le_mul_of_nonneg_left ht (show 0 ≤ k-1 by omega)
  rw [h] at boundK
  obtain h2 | h3 | h4 : k = 2 ∨ k = 3 ∨ k = 4 := by omega
  all_goals subst k <;> omega

theorem disjoint_phases_two (s : Int) :
    ¬ ((s+8)%6 = 1 ∧ ((s+2)-(4*s+11))%6 = 3) := by
  omega

theorem nonzero_left_phase_four (v : Int) : (8+3*v)%6 ≠ 1 := by
  omega

theorem only_finite_center (k m c : Int)
    (h : (k = 2 ∧ m = 7) ∨ (k = 3 ∧ m = 5) ∨ (k = 5 ∧ m = 4))
    (hc : 3*c = 3*m+8+k+1+3*k+(m-1)*k) : k = 3 ∧ m = 5 ∧ c = 16 := by
  rcases h with (⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩) <;> omega

#print axioms near_side_excluded
#print axioms far_side_elimination
#print axioms low_endpoint_excluded
#print axioms low_center_excluded
#print axioms factor_four
#print axioms factor_three
#print axioms disjoint_phases_two
#print axioms nonzero_left_phase_four
#print axioms only_finite_center

end FiveSpineEndThreeHighCenterArithmetic
