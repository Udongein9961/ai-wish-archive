import Std

namespace EightMarkedFamilyArithmetic

private theorem boundFromFive (n : Nat) : 4 * (5 + n) + 1 < 3 ^ (4 + n) := by
  induction n with
  | zero => decide
  | succ n ih =>
    have he : 4 + n.succ = (4 + n).succ := by omega
    rw [he, Nat.pow_succ]
    omega

theorem linearBelowPower (s : Nat) (h : 5 ≤ s) : 4 * s + 1 < 3 ^ (s - 1) := by
  have hs : 5 + (s - 5) = s := by omega
  have he : 4 + (s - 5) = s - 1 := by omega
  simpa only [hs, he] using boundFromFive (s - 5)

theorem leadingCoefficient (s d : Int) :
    -32*s*(2*s+d) - 16*s = -16*s*(4*s+2*d+1) := by
  grind

theorem modThreeDiagonal (s d : Int) (hd : d % 3 = 0) (hs : s % 3 = 0 ∨ s % 3 = 1) :
    (4*s+2*d+1) % 3 ≠ 0 := by
  omega

#print axioms linearBelowPower
#print axioms leadingCoefficient
#print axioms modThreeDiagonal

end EightMarkedFamilyArithmetic
