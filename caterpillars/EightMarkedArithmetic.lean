import Lean

set_option warningAsError true

namespace EightMarkedArithmetic

theorem coefficient_budget (d i : Int) (hi : 1 ≤ i) (hi' : i ≤ 8)
    (hd : 1 ≤ d.natAbs) : (6*d*(2*i-1)-19).natAbs ≤ 109*d.natAbs := by
  have h1 : 0 ≤ 2*i-1 := by omega
  have h2 : (2*i-1).natAbs ≤ 15 := by
    have := Int.natAbs_of_nonneg h1
    omega
  calc
    _ ≤ (6*d*(2*i-1)).natAbs + 19 := Int.natAbs_sub_le _ _
    _ = (6*d).natAbs*(2*i-1).natAbs + 19 := by rw [Int.natAbs_mul]
    _ ≤ (6*d).natAbs*15 + 19 := Nat.add_le_add_right (Nat.mul_le_mul_left _ h2) _
    _ = 90*d.natAbs + 19 := by
      rw [Int.natAbs_mul]
      change 6*d.natAbs*15 + 19 = 90*d.natAbs + 19
      omega
    _ ≤ 109*d.natAbs := by omega

theorem boundary_scale (H R : Nat) (hR : H+11 ≤ R) :
    3488*16*3^(H+2) < 3^(R+1) := by
  calc
    3488*16*3^(H+2) < 3^10*3^(H+2) :=
      Nat.mul_lt_mul_of_pos_right (by decide) (Nat.pow_pos (by decide))
    _ = 3^(10+(H+2)) := (Nat.pow_add 3 10 (H+2)).symm
    _ ≤ 3^(R+1) := Nat.pow_le_pow_right (by decide) (by omega)

theorem largest_margin (H L R : Nat) (hR : R ≤ H+10)
    (notLong : ¬ (H ≤ L ∧ R+H ≤ L+2)) : L ≤ 2*H+7 := by
  omega

#print axioms coefficient_budget
#print axioms boundary_scale
#print axioms largest_margin

end EightMarkedArithmetic
