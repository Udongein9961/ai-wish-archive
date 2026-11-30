import Std

set_option warningAsError true

namespace SixSpineCrossLengthSevenArithmetic

theorem modThirteenUnits : ∀ x : Fin 13, x.val ≠ 0 → x.val ^ 12 % 13 = 1 := by
  decide

theorem modThirteenPeriod (x : Fin 13) (hx : x.val ≠ 0) (n : Nat) :
    x.val ^ (n + 12) % 13 = x.val ^ n % 13 := by
  rw [Nat.pow_add, Nat.mul_mod, modThirteenUnits x hx, Nat.mul_one, Nat.mod_mod]

theorem liftedParity (r a b : Int) :
    (r + 6 * (a + 2 * b)) % 12 = (r + 6 * a) % 12 := by omega

theorem lowWeightsFixed (h p : Nat) (hh : 6 ≤ h) (hp : 3 ≤ p) : 8 < h + p := by omega

theorem crossLengths (s : Nat) (hs : 7 ≤ s) (h : s / 2 + 1 ≤ 7) :
    s = 7 ∨ s = 8 ∨ s = 9 ∨ s = 10 ∨ s = 11 ∨ s = 12 ∨ s = 13 := by omega

#print axioms modThirteenUnits
#print axioms modThirteenPeriod
#print axioms liftedParity
#print axioms lowWeightsFixed
#print axioms crossLengths

end SixSpineCrossLengthSevenArithmetic
